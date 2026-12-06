"""Mean autosomal sequencing depth from same-run samtools coverage summaries."""
import csv
import json
from pathlib import Path
import numpy as np
from cnv_load import canonical


def calculate(path, lengths):
    observed = {}
    with Path(path).open(newline='') as h:
        for row in csv.DictReader(h):
            chrom = canonical(row['#rname'])
            if chrom not in lengths:
                continue
            start, end = int(row['startpos']), int(row['endpos'])
            depth = float(row['meandepth'])
            if chrom in observed or start != 1 or end != lengths[chrom]:
                raise ValueError(f'{chrom}: require one full reference chromosome coverage record')
            if not np.isfinite(depth) or depth < 0:
                raise ValueError(f'{chrom}: invalid mean depth')
            observed[chrom] = depth
    if set(observed) != set(lengths):
        raise ValueError('Coverage summary does not include every reference autosome')
    denominator = sum(lengths.values())
    return dict(coverage_x=sum(observed[c]*lengths[c] for c in lengths)/denominator,
                denominator_bp=denominator, chromosomes=len(observed),
                method='reference-length-weighted mean autosomal depth; includes zero-depth bases; no centromere exclusion')


def coverage_for(row, folder, lengths, digest, refresh=False):
    value = row.get('coverage_x', '').strip()
    if value:
        depth = float(value)
        if not np.isfinite(depth) or depth < 0:
            raise ValueError(f"Invalid coverage_x override: {row['sample']}")
        return dict(sample=row['sample'], status='override', coverage_x=depth,
                    source=row.get('coverage_source', 'metadata override'))
    cached = folder / 'coverage_provenance.json'
    if cached.exists() and not refresh:
        return json.loads(cached.read_text())
    source = Path(row['input']).parent / 'coverage_main.csv'
    try:
        record = dict(sample=row['sample'], status='available', source=str(source),
                      source_sha256=digest(source), **calculate(source, lengths))
    except (OSError, ValueError, KeyError) as e:
        record = dict(sample=row['sample'], status='unavailable', coverage_x=None,
                      source=str(source), reason=str(e))
    cached.write_text(json.dumps(record, indent=2, allow_nan=False) + '\n')
    return record
