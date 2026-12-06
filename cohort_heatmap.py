"""Copy-number comparison tracks; display aggregation never changes CNV calls."""
import json
from pathlib import Path
import numpy as np
from cnv_load import load_track, subtract, compressed_positions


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
