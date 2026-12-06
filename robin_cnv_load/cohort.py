#!/usr/bin/env python3
"""Cache CNV calls and coordinate parallel sample analysis."""
import collections
import concurrent.futures
import csv
import hashlib
import json
import os
from pathlib import Path
import re
import tempfile

os.environ.setdefault('MPLCONFIGDIR', '/tmp/robin_cnv_cohort_mpl')
import numpy as np
from .core import analyse, canonical, load_map, load_track, resolve_masks, write_tsv

BASE = Path(__file__).resolve().parent
CHROMS = [f'chr{i}' for i in range(1, 23)]
VERSION = 1


def read_csv(path):
    with Path(path).open(newline='') as h:
        return list(csv.DictReader(h))


def save_csv(path, rows, fields=None):
    fields = fields or list(dict.fromkeys(k for r in rows for k in r))
    with Path(path).open('w', newline='') as h:
        w = csv.DictWriter(h, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def normalise(label):
    # Same explicit class harmonisation as the saved agreement collation.
    if ' - ' in label:
        parent, leaf = label.split(' - ')[-2:]
        if parent == 'MB G3G4':
            label = 'MB ' + leaf
        elif parent == 'LGG PA' and leaf.startswith('PA/GG'):
            label = 'LGG ' + leaf
        else:
            left, right = parent.split(), leaf.split()
            n = max((n for n in range(1, min(len(left), len(right)) + 1)
                     if left[-n:] == right[:n]), default=0)
            label = ' '.join(left + right[n:])
    label = re.sub(r'[,_\s]+', ' ', label.upper()).strip()
    return {'PITUI SCO GCT': 'PITUI', 'SBRCT (CIC)': 'EFT CIC'}.get(label, label)


def number(value, default=-1):
    try:
        x = float(value)
        return x if np.isfinite(x) else default
    except (ValueError, TypeError):
        return default


def votes(records):
    selected = {}
    for r in records:
        c = r['classifier']
        if c not in ('Sturgeon', 'NanoDX', 'PanNanoDX', 'Random forest', 'RCNS2'):
            continue
        rank = lambda x: (number(x['number_probes']), x['result_time_utc'],
                          x['source_file'], int(x['source_row']))
        if c not in selected or rank(r) > rank(selected[c]):
            selected[c] = r
    counts = collections.Counter(normalise(r['top_class']) for r in selected.values())
    top = max(counts.values(), default=0)
    winners = sorted(k for k, n in counts.items() if n == top)
    if not selected:
        group = 'Unclassified'
    elif len(selected) < 2:
        group = 'Single classifier: ' + winners[0]
    elif len(winners) == 1 and top > len(selected) / 2:
        group = winners[0]
    else:
        group = 'No majority'
    evidence = {c: dict(original=r['top_class'], canonical=normalise(r['top_class']),
                        score=r['score'], probes=r['number_probes'],
                        source_file=r['source_file'], source_row=r['source_row'])
                for c, r in sorted(selected.items())}
    return group, top, len(selected), json.dumps(evidence, sort_keys=True)


def load_lengths(path):
    lengths = {}
    for line in Path(path).read_text().splitlines():
        if line.strip() and not line.startswith('#'):
            c, n, *_ = line.split()
            if canonical(c) in CHROMS:
                lengths[canonical(c)] = int(n)
    if set(lengths) != set(CHROMS) or min(lengths.values()) <= 0:
        raise ValueError('Require positive reference lengths for all 22 autosomes')
    return lengths


def cache_one(row, out, config):
    sample = row['sample']
    if Path(sample).name != sample or sample in ('.', '..'):
        raise ValueError('Invalid sample ID')
    target = out / 'calls' / sample
    try:
        inp, meta = Path(row['input']), Path(row['metadata'])
        signature = dict(schema=VERSION, input_sha256=digest(inp), metadata_sha256=digest(meta),
                         source=row['source'], bin_width=int(row['bin_width']),
                         config=config, centromere_sha256=digest(config['centromere_bed']),
                         toolkit_sha256=digest(BASE / 'core.py'))
        key = hashlib.sha256(json.dumps(signature, sort_keys=True).encode()).hexdigest()
        if (target / 'complete.json').exists():
            done = json.loads((target / 'complete.json').read_text())
            if done['cache_key'] == key:
                return dict(sample=sample, status='cached', message='')
        if inp.suffix == '.npz':
            with np.load(inp, allow_pickle=False) as z:
                track = {c: np.asarray(z[c], dtype=float) for c in CHROMS if c in z}
        else:
            track = load_track(inp)
        if not track:
            raise ValueError('No autosomal arrays')
        lengths = load_lengths(config['chrom_sizes'])
        masks = {} if config.get('mask_disabled') else resolve_masks(config['centromere_bed'])[0]
        totals, chroms, segs = analyse(track, int(row['bin_width']),
            delta=row['source'] == 'difference', lengths=lengths, masks=masks,
            gain=config['gain_threshold'], loss=config['loss_threshold'], penalty=config['penalty'],
            baseline=config['baseline'], whole_fraction=config['whole_fraction'], method=config['method'])
        totals['settings'] = dict(signature=signature, sample=sample, input=row['input'])
        # Stage files and publish completion last; interrupted samples are safe to retry.
        target.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(dir=out / 'calls') as tmp:
            tmp = Path(tmp)
            np.savez_compressed(tmp / 'input_snapshot.npz', **track)
            write_tsv(tmp / 'segments.tsv', segs)
            write_tsv(tmp / 'chromosomes.tsv', chroms)
            (tmp / 'summary.json').write_text(json.dumps(totals, indent=2, allow_nan=False) + '\n')
            (tmp / 'complete.json').write_text(json.dumps(dict(cache_key=key, signature=signature), indent=2))
            for name in ('input_snapshot.npz', 'segments.tsv', 'chromosomes.tsv', 'summary.json', 'complete.json'):
                os.replace(tmp / name, target / name)
        return dict(sample=sample, status='complete', message='')
    except Exception as e:
        return dict(sample=sample, status='failed', message=f'{type(e).__name__}: {e}')


def enabled(row):
    return row.get('enabled', '1').lower() not in ('0', 'false', 'no')


def call_all(args):
    out = args.outdir
    config = json.loads((out / 'analysis_config.json').read_text())
    if digest(config['chrom_sizes']) != config['chrom_sizes_sha256']:
        raise ValueError('Reference length file changed since preparation')
    rows = [r for r in read_csv(out / 'samples.csv') if enabled(r)]
    (out / 'calls').mkdir(exist_ok=True)
    results = []
    with concurrent.futures.ProcessPoolExecutor(max_workers=args.workers) as pool:
        pending = [pool.submit(cache_one, r, out, config) for r in rows]
        for future in concurrent.futures.as_completed(pending):
            r = future.result()
            results.append(r)
            print(f"{len(results)}/{len(rows)} {r['sample']}: {r['status']} {r['message']}", flush=True)
            save_csv(out / 'analysis_status.csv', sorted(results, key=lambda r: r['sample']))
    return sum(r['status'] == 'failed' for r in results)
