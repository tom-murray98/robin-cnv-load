"""Classifier voting, sequencing depth and copy-number display tracks."""
import csv
import json
import math
from pathlib import Path
import numpy as np
from .core import canonical, load_track, subtract, compressed_positions
from .cohort import votes


FILES = {'nanodx_scores.csv': 'NanoDX', 'pannanodx_scores.csv': 'PanNanoDX',
         'sturgeon_scores.csv': 'Sturgeon', 'random_forest_scores.csv': 'Random forest'}
METADATA = {'timestamp', 'number_probes', 'time', 'index', 'sample', 'sample_id'}


def classify(directory, digest):
    records, sources, errors = [], [], []
    for path in sorted(directory.iterdir()):
        caller = FILES.get(path.name.lower())
        if caller is None or not path.is_file():
            continue
        if any(s['classifier'] == caller for s in sources):
            raise ValueError(f'Ambiguous duplicate classifier files for {caller}: {directory}')
        sources.append(dict(classifier=caller, path=str(path), sha256=digest(path)))
        with path.open(newline='') as handle:
            rows = list(csv.DictReader(handle))
        # Use the most complete/latest available prediction, not the historical peak score.
        def numeric(value):
            try:
                x = float(value)
                return x if math.isfinite(x) else -1
            except (ValueError, TypeError):
                return -1
        if not rows:
            errors.append(f'{path.name}: empty classifier output')
            continue
        idx, row = max(enumerate(rows, 2), key=lambda item: (
            numeric(item[1].get('number_probes')), numeric(item[1].get('timestamp')), item[0]))
        scores = []
        for label, value in row.items():
            if not label or label.lower() in METADATA or label.lower().startswith('unnamed:'):
                continue
            score = numeric(value)
            if score >= 0:
                scores.append((label, score))
        if not scores:
            errors.append(f'{path.name}: no valid class scores')
            continue
        best = max(score for _, score in scores)
        winners = [label for label, score in scores if score == best]
        if len(winners) != 1:
            errors.append(f'{path.name}: tied top scores; caller excluded')
            continue
        records.append(dict(classifier=caller, top_class=winners[0], score=best,
            number_probes=row.get('number_probes', ''), result_time_utc=row.get('timestamp', ''),
            source_file=str(path), source_row=str(idx)))
    group, agreeing, total, evidence = votes(records)
    return dict(classification=group, majority_votes=agreeing, classifiers_available=total,
                evidence=json.loads(evidence), sources=sources, errors=errors,
                method='highest score per caller at most probes/latest prediction; strict majority of valid callers')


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


def sample_track(row, folder, digest):
    """Freeze raw sample CN; never silently substitute a CNV3 difference."""
    cached = folder / 'sample_heatmap_snapshot.npz'
    provenance = folder / 'sample_heatmap_provenance.json'
    if cached.exists() and provenance.exists():
        with np.load(cached, allow_pickle=False) as z:
            return {k: z[k] for k in z}, json.loads(provenance.read_text())
    signature = json.loads((folder / 'complete.json').read_text())['signature']
    if row['source'] == 'sample':
        with np.load(folder / 'input_snapshot.npz', allow_pickle=False) as z:
            track = {k: z[k] for k in z}
        info = dict(kind='sample', source='cached analysis input',
                    source_sha256=signature['input_sha256'])
    else:
        original = Path(row['input'])
        meta = Path(row['metadata'])
        if digest(original) != signature['input_sha256'] or digest(meta) != signature['metadata_sha256']:
            raise ValueError('Original CNV3 or bin metadata changed; cannot match sample CN to cached calls')
        path = original.parent / 'CNV.npy'
        track = load_track(path)
        info = dict(kind='sample', source=str(path), source_sha256=digest(path),
                    metadata_sha256=digest(meta), comparison='raw sample estimates versus reference-corrected calls')
    np.savez_compressed(cached, **track)
    provenance.write_text(json.dumps(info, indent=2) + '\n')
    return track, info


def rasterise(track, width, lengths, masks, chroms, step=1_000_000, compress=True):
    """Bp-weighted mean per display cell; masks and invalid values carry no weight."""
    starts, ends, values, boundaries = [], [], [], [0]
    offset = 0
    for chrom in chroms:
        span = lengths[chrom]
        source = np.asarray(track.get(chrom, []), dtype=float)
        for a, b in subtract(0, min(span, len(source) * width), masks.get(chrom, [])):
            indices = np.arange(a // width, (b + width - 1) // width, dtype=int)
            left = np.maximum(indices * width, a)
            right = np.minimum((indices + 1) * width, b)
            good = np.isfinite(source[indices]) & (source[indices] >= 0) & (right > left)
            left, right, indices = left[good], right[good], indices[good]
            if compress:
                left = compressed_positions(left, span, masks.get(chrom, []))
                right = compressed_positions(right, span, masks.get(chrom, []))
            starts.extend(offset + left)
            ends.extend(offset + right)
            values.extend(source[indices])
        offset += int(compressed_positions(span, span, masks.get(chrom, []))) if compress else span
        boundaries.append(offset)
    # Include chromosome boundaries so display cells never mix chromosomes.
    edges = np.unique(np.r_[np.arange(0, offset, step), boundaries, offset]).astype(float)
    starts, ends, values = map(np.asarray, (starts, ends, values))
    if not len(values):
        return edges, np.full(len(edges)-1, np.nan), np.zeros(len(edges)-1)
    def integral(weights):
        prefix = np.r_[0., np.cumsum((ends-starts)*weights)]
        idx = np.searchsorted(ends, edges, side='right')
        safe = np.minimum(idx, len(ends)-1)
        partial = np.clip(edges-starts[safe], 0, ends[safe]-starts[safe])*weights[safe]
        return prefix[idx] + np.where(idx < len(ends), partial, 0)
    bp = np.diff(integral(np.ones(len(values))))
    sums = np.diff(integral(values))
    result = np.divide(sums, bp, out=np.full_like(sums, np.nan), where=bp > 0)
    return edges, result, bp
