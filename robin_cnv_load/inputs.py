"""Prepare linear or differential CNV cohorts from explicit manifests."""
import csv
import gzip
import hashlib
import json
import math
from pathlib import Path
import shutil

from .core import canonical, load_map, load_track, read_intervals
from .cohort import CHROMS, save_csv


def table(path, required):
    with path.open(newline='') as h:
        reader = csv.DictReader(h, delimiter='\t' if path.suffix.lower()=='.tsv' else ',')
        if not reader.fieldnames or not set(required).issubset(reader.fieldnames):
            raise ValueError(f'{path}: required columns: {", ".join(required)}')
        rows = list(reader)
    seen = set()
    for row in rows:
        sample = row['sample'].strip()
        if not sample or Path(sample).name != sample or sample in ('.','..') or '\\' in sample:
            raise ValueError(f'{path}: invalid sample ID: {sample!r}')
        if sample in seen:
            raise ValueError(f'{path}: duplicate sample ID: {sample}')
        row['sample'] = sample
        seen.add(sample)
    return rows


def file_path(value, relative_to):
    p = Path(value).expanduser()
    return (p if p.is_absolute() else relative_to / p).resolve()


def reference_lengths(path):
    """Accept a FASTA, FASTA index or two-column chromosome sizes file."""
    if path.suffix.lower() in ('.npy','.npz'):
        raise ValueError('Reference must be a genome FASTA, .fai or chromosome sizes file')
    opener = gzip.open if path.suffix=='.gz' else open
    with opener(path, 'rt') as h:
        first = next((line for line in h if line.strip()), '')
    if not first:
        raise ValueError('Reference file is empty')
    lengths = {}
    def add(chrom, length):
        c = canonical(chrom)
        if c in lengths or length<=0:
            raise ValueError(f'Reference contains duplicate or nonpositive chromosome: {c}')
        lengths[c] = length
    if first.startswith('>'):
        current, length = None, 0
        with opener(path, 'rt') as h:
            for line in h:
                if line.startswith('>'):
                    if current is not None:add(current, length)
                    current, length = line[1:].split()[0], 0
                elif line.strip():
                    if current is None:raise ValueError('Sequence before FASTA header')
                    length += len(''.join(line.split()))
        if current is not None:add(current, length)
    else:
        with opener(path, 'rt') as h:
            for line in h:
                if line.strip() and not line.startswith('#'):
                    c, n, *_ = line.split()
                    add(c, int(n))
    if not set(CHROMS).issubset(lengths):
        raise ValueError('Reference must contain autosomes 1–22 (chr prefixes optional)')
    return {c:lengths[c] for c in CHROMS}


def sha(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for chunk in iter(lambda:f.read(1024*1024), b''):h.update(chunk)
    return h.hexdigest()


def prepare(args):
    source = 'sample' if args.profile == 'CNV' else 'difference'
    filename = args.profile + '.npy'
    signal_transform = 'median_centred_difference' if source=='difference' else 'median_ratio_log2'
    if args.samples.is_dir():
        samples = [dict(sample=args.samples.name, cnv_path=str(args.samples/filename))]
    else:
        samples = table(args.samples, ['sample','cnv_path'])
    if not samples:raise ValueError('Samples manifest contains no samples')
    lengths = reference_lengths(args.reference)
    annotations = {}
    coverages = {}
    ids = {r['sample'] for r in samples}
    if args.classifications:
        annotations = {r['sample']:r for r in table(args.classifications,['sample','classification'])}
    if args.coverage:
        coverages = {r['sample']:r for r in table(args.coverage,['sample','coverage_x'])}
    unknown=(set(annotations)|set(coverages))-ids
    if unknown:raise ValueError('Annotation IDs absent from samples manifest: '+', '.join(sorted(unknown)))
    for row in coverages.values():
        if row['coverage_x'].strip():
            x=float(row['coverage_x'])
            if not math.isfinite(x) or x<0:raise ValueError(f"Invalid coverage_x: {row['sample']}")
    masks = read_intervals(args.mask_bed) if args.mask_bed else {}
    for chrom, spans in masks.items():
        if chrom in lengths and any(end>lengths[chrom] for _,end in spans):
            raise ValueError(f'Mask extends beyond reference chromosome: {chrom}')
    validated=[]
    for row in samples:
        path=file_path(row['cnv_path'],args.samples.parent)
        if path.is_dir():
            path=path/filename
        if path.name == 'CNV2.npy' or (path.name in ('CNV.npy','CNV3.npy') and path.name != filename):
            raise ValueError(f'{row["sample"]}: input filename does not match --profile {args.profile}')
        metadata_value=row.get('metadata_path','').strip()
        metadata=file_path(metadata_value,args.samples.parent) if metadata_value else path.parent/'CNV_dict.npy'
        width=row.get('bin_width','').strip()
        metadata_map=load_map(metadata) if metadata.is_file() else {}
        width=float(width) if width else metadata_map.get('bin_width')
        if width is None or not math.isfinite(float(width)) or int(width)!=float(width) or float(width)<=0:
            raise ValueError(f'{row["sample"]}: supply a positive integer bin_width or sibling CNV_dict.npy')
        track=load_track(path)
        for c, values in track.items():
            if len(values) and (len(values)-1)*int(width)>=lengths[c]:
                raise ValueError(f'{row["sample"]}/{c}: array exceeds reference by more than final-bin rounding')
        validated.append((row,path,metadata,int(width)))
    out=args.output_dir
    existing=out/'workflow_inputs.json'
    signature=dict(samples_sha256=sha(args.samples) if args.samples.is_file() else None, reference_sha256=sha(args.reference),
        mask_sha256=sha(args.mask_bed) if args.mask_bed else None,
        bin_inputs=[dict(sample=r['sample'],path=str(p),sha256=sha(p),bin_width=w) for r,p,m,w in validated],
        settings=dict(signal_transform=signal_transform,profile=args.profile,baseline=args.baseline,gain=args.gain_threshold,loss=args.loss_threshold,
                      penalty=args.penalty,whole_fraction=args.whole_fraction))
    if (out/'analysis_config.json').exists():
        if not existing.exists() or json.loads(existing.read_text())['analysis_signature']!=signature:
            raise ValueError('Output directory contains a different analysis. Choose a new --output-dir.')
    for folder in ('reference','inputs','calls'): (out/folder).mkdir(parents=True,exist_ok=True)
    sizes=out/'reference/chrom_sizes.fai'
    sizes.write_text(''.join(f'{c}\t{lengths[c]}\n' for c in CHROMS))
    mask=out/'reference/centromeres.bed'
    if args.mask_bed:shutil.copyfile(args.mask_bed,mask)
    else:mask.write_text('')
    manifest=[]
    for row,path,original_metadata,width in validated:
        sample=row['sample'];directory=out/'inputs'/sample;directory.mkdir(exist_ok=True)
        meta=directory/'metadata.json'
        meta.write_text(json.dumps(dict(bin_width=width,original_sample_array=str(path),
                        original_metadata=str(original_metadata),input_kind=source),indent=2)+'\n')
        classification=annotations.get(sample,{}).get('classification','').strip()
        if classification:
            classification_record=dict(classification=classification,method='explicit CSV override',
                source=str(args.classifications),sha256=sha(args.classifications))
        else:
            from .tracks import classify
            classification_record=classify(path.parent,sha)
            classification=classification_record['classification']
        (out/'calls'/sample).mkdir(exist_ok=True)
        (out/'calls'/sample/'classification_provenance.json').write_text(
            json.dumps(classification_record,indent=2)+'\n')
        coverage=coverages.get(sample,{}).get('coverage_x','').strip()
        manifest.append(dict(sample=sample,input=str(path),metadata=str(meta),source=source,
            bin_width=width,enabled='1',group_override=classification,
            nanopore_group=classification,nhs_panel_group='',row_order=row.get('row_order',''),
            coverage_x=coverage,coverage_source=str(args.coverage) if coverage else ''))
        # Read sequencing depth from this sample's ROBIN output, independently of CNV calls.
        if not coverage:
            from .tracks import coverage_for
            (out/'calls'/sample).mkdir(exist_ok=True)
            coverage_for(manifest[-1], out/'calls'/sample, lengths, sha, refresh=True)
    save_csv(out/'samples.csv',manifest)
    config=dict(schema_version=1,chrom_sizes=str(sizes),chrom_sizes_sha256=sha(sizes),
        centromere_bed=str(mask),mask_disabled=not bool(args.mask_bed),
        gain_threshold=args.gain_threshold,loss_threshold=args.loss_threshold,
        penalty=args.penalty,baseline=args.baseline,whole_fraction=args.whole_fraction,
        method='kernel',signal_transform=signal_transform,reference_build='user-supplied; input coordinate compatibility must be established',
        source_selection=f'explicit samples manifest, {filename}')
    if (out/'analysis_config.json').exists():
        previous=json.loads((out/'analysis_config.json').read_text())
        if previous!=config:raise ValueError('Analysis settings changed; choose a new output directory')
    (out/'analysis_config.json').write_text(json.dumps(config,indent=2)+'\n')
    existing.write_text(json.dumps(dict(analysis_signature=signature,classifications=str(args.classifications),
        classifications_sha256=sha(args.classifications) if args.classifications else None,
        coverage=str(args.coverage),coverage_sha256=sha(args.coverage) if args.coverage else None,
        reference=str(args.reference)),indent=2)+'\n')
    print(f'Prepared {len(manifest)} samples; {args.profile} input; mask '+('enabled' if args.mask_bed else 'disabled'),flush=True)
    return out
