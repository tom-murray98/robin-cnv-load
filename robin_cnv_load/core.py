#!/usr/bin/env python3
"""Length-weighted autosomal CNV burden from trusted ROBIN numpy dictionaries."""
import argparse
import csv
import json
import math
from pathlib import Path

import numpy as np


def load_map(path):
    value = np.load(path, allow_pickle=True).item()
    if not isinstance(value, dict):
        raise ValueError(f'{path}: expected a chromosome dictionary')
    return value


def canonical(chrom):
    name = str(chrom).removeprefix('chr')
    return 'chr' + name


def load_track(path):
    out = {}
    for key, value in load_map(path).items():
        chrom = canonical(key)
        if chrom not in {f'chr{i}' for i in range(1, 23)}:
            continue
        if chrom in out:
            raise ValueError(f'Duplicate chromosome alias: {chrom}')
        array = np.asarray(value, dtype=float)
        if array.ndim != 1:
            raise ValueError(f'{chrom}: expected a one-dimensional array')
        out[chrom] = array
    if not out:
        raise ValueError('No autosomes found')
    return out


def read_intervals(path):
    regions = {}
    if path:
        for line in Path(path).read_text().splitlines():
            if not line.strip() or line.startswith(('#', 'track', 'browser')):
                continue
            chrom, start, end, *_ = line.split()
            start, end = int(start), int(end)
            if start < 0 or end <= start:
                raise ValueError(f'Invalid BED interval: {line}')
            regions.setdefault(canonical(chrom), []).append((start, end))
    return regions


def resolve_masks(centromere_path=None, exclude_path=None, disabled=False):
    path = None if disabled else centromere_path
    masks = read_intervals(path)
    if path and not masks:
        raise ValueError(f'Empty centromere mask: {path}')
    for chrom, intervals in read_intervals(exclude_path).items():
        masks.setdefault(chrom, []).extend(intervals)
    return masks, path


def subtract(start, end, masks):
    cursor = start
    for left, right in sorted(masks):
        if right <= cursor:
            continue
        if left >= end:
            break
        if left > cursor:
            yield cursor, min(left, end)
        cursor = max(cursor, right)
        if cursor >= end:
            return
    if cursor < end:
        yield cursor, end


def finite_runs(values):
    valid = np.isfinite(values)
    edges = np.diff(np.r_[False, valid, False].astype(int))
    return zip(np.flatnonzero(edges == 1), np.flatnonzero(edges == -1))


def analyse(track, width, *, delta=False, baseline=None, method='kernel', penalty=10.,
            gain=None, loss=None, lengths=None, masks=None, whole_fraction=.9):
    """Segment finite unmasked runs; retain exact source-bin coordinates and bp weights."""
    if not np.isfinite(whole_fraction) or not .5 < whole_fraction <= 1:
        raise ValueError("Whole-chromosome fraction must be greater than 0.5 and at most 1")
    lengths, masks = lengths or {}, masks or {}
    gain = (.5 if delta else .3) if gain is None else gain
    loss = (-.5 if delta else -.3) if loss is None else loss
    if not np.isfinite(gain) or not np.isfinite(loss) or not loss < 0 < gain:
        raise ValueError('Require finite loss < 0 < gain thresholds')
    copies_by_chrom = {c: np.asarray(v, dtype=float)
                       for c, v in track.items() if c in {f'chr{i}' for i in range(1, 23)}}
    if not copies_by_chrom:
        raise ValueError('No autosomal arrays')
    track = copies_by_chrom
    baseline_method = 'autosomal_median' if baseline is None else 'fixed'
    if baseline is None:
        valid_values = np.concatenate([v[np.isfinite(v) & ((v >= 0) | delta)] for v in track.values()])
        if not len(valid_values):
            raise ValueError('No valid autosomal bins for median baseline')
        baseline = float(np.median(valid_values))
    if not np.isfinite(baseline) or (not delta and baseline <= 0):
        raise ValueError('Autosomal baseline must be finite, and positive for linear profiles')
    segments, per_chrom = [], []
    for chrom in sorted(track, key=lambda k: int(k[3:])):
        values = track[chrom]
        valid = np.isfinite(values) & ((values >= 0) | delta)
        transformed = np.full(len(values), np.nan)
        if delta:
            transformed[valid] = values[valid] - baseline
        else:
            transformed[valid] = np.log2(np.maximum(values[valid], baseline * 1e-6) / baseline)
        span = len(values) * width
        if lengths:
            if chrom not in lengths:
                raise ValueError(f'Missing chromosome length: {chrom}')
            span = min(span, lengths[chrom])
        counts = dict(gain_bp=0, loss_bp=0, neutral_bp=0)
        for region_start, region_end in subtract(0, span, masks.get(chrom, [])):
            lo, hi = region_start // width, math.ceil(region_end / width)
            for first, last in finite_runs(transformed[lo:hi]):
                a, b = lo + int(first), lo + int(last)
                signal = transformed[a:b]
                if method == 'bins':
                    ends = range(1, len(signal) + 1)
                elif len(signal) < 4:
                    # KernelCPD needs two segments of at least two bins.
                    # Shorter runs have no admissible change point.
                    ends = [len(signal)]
                else:
                    import ruptures as rpt
                    ends = rpt.KernelCPD(kernel='linear').fit(signal).predict(pen=penalty)
                previous = 0
                for stop in ends:
                    stop = int(stop)
                    median = float(np.median(signal[previous:stop]))
                    state = 'gain' if median > gain else 'loss' if median < loss else 'neutral'
                    start = max(region_start, (a + previous) * width)
                    end = min(region_end, (a + stop) * width)
                    counts[state + '_bp'] += end - start
                    row = dict(chrom=chrom, start=start, end=end, state=state,
                               median_signal=median, signal_units='difference' if delta else 'log2')
                    row['median_difference' if delta else 'median_log2'] = median
                    segments.append(row)
                    previous = stop
        callable_bp = sum(counts.values())
        eligible_bp = sum(e - s for s, e in subtract(0, span, masks.get(chrom, [])))
        per_chrom.append(dict(chrom=chrom, represented_bp=span, masked_bp=span-eligible_bp,
                              unknown_bp=eligible_bp-callable_bp, callable_bp=callable_bp, **counts))
    totals = {k: sum(row[k] for row in per_chrom) for k in per_chrom[0] if k != 'chrom'}
    # Classify existing disjoint calls; never add chromosome spans a second time.
    for row in per_chrom:
        chrom = row['chrom']
        eligible = row['represented_bp'] - row['masked_bp']
        reference_eligible = (sum(e - s for s, e in subtract(
            0, lengths[chrom], masks.get(chrom, []))) if lengths else None)
        coverage = row['callable_bp'] / eligible if eligible else 0.
        reference_coverage = (row['callable_bp'] / reference_eligible
                              if reference_eligible else None)
        candidate = 'none'
        if coverage >= whole_fraction and row['callable_bp']:
            for state in ('gain', 'loss'):
                if row[state + '_bp'] / row['callable_bp'] >= whole_fraction:
                    candidate = state
        row['whole_chromosome_candidate'] = candidate
        row['whole_chromosome_state'] = (
            candidate if reference_coverage is not None and
            reference_coverage >= whole_fraction else 'unassessed')
        row['callable_represented_fraction'] = coverage
        row['callable_reference_fraction'] = reference_coverage
    for state in ('gain', 'loss'):
        called = [r for r in per_chrom if r['whole_chromosome_state'] == state]
        totals['whole_chromosome_' + state + '_count'] = len(called)
        totals['whole_chromosome_' + state + '_bp'] = sum(r[state + '_bp'] for r in called)
        totals['whole_chromosome_' + state + '_candidate_count'] = sum(
            r['whole_chromosome_candidate'] == state for r in per_chrom)

    if not totals['callable_bp']:
        raise ValueError('No callable autosomal bases')
    totals.update(baseline=float(baseline), baseline_method=baseline_method,
                  differential_offset=0., signal_units='difference' if delta else 'log2',
                  gain_threshold=float(gain), loss_threshold=float(loss))
    totals['altered_bp'] = totals['gain_bp'] + totals['loss_bp']
    for state in ('gain', 'loss', 'neutral', 'altered'):
        totals[state + '_fraction'] = totals[state + '_bp'] / totals['callable_bp']
        totals[state + '_percent'] = 100 * totals[state + '_fraction']
    if lengths:
        totals['reference_autosomal_bp'] = sum(lengths.get(f'chr{i}', 0) for i in range(1, 23))
        totals['unrepresented_reference_bp'] = totals['reference_autosomal_bp'] - totals['represented_bp']
    return totals, per_chrom, segments


def write_tsv(path, rows):
    with path.open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter='\t')
        writer.writeheader()
        writer.writerows(rows)


def compressed_positions(positions, span, masks):
    """Map reference positions to cumulative unmasked bp (overlaps unioned)."""
    positions = np.asarray(positions, dtype=float)
    result = np.zeros_like(positions)
    for start, end in subtract(0, span, masks):
        result += np.clip(positions - start, 0, end - start)
    return result


def plot_burden(track, summary, chromosomes, segments, outdir, masks=None):
    """Write a PNG and vector PDF with signal, disjoint calls and burden."""
    import os
    os.environ.setdefault('MPLCONFIGDIR', '/tmp/robin_cnv_load_matplotlib')
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.collections import LineCollection
    from matplotlib.patches import Patch

    from matplotlib import font_manager
    requested_font = summary['settings'].get('plot_font', 'Helvetica')
    candidates = [requested_font]
    if requested_font.lower() == 'helvetica':
        candidates.extend(['Nimbus Sans', 'Arial', 'Liberation Sans'])
    resolved_font = None
    for candidate in candidates:
        try:
            font_path = font_manager.findfont(candidate, fallback_to_default=False)
            resolved_font = font_manager.FontProperties(fname=font_path).get_name()
            break
        except ValueError:
            continue
    if resolved_font is None:
        raise ValueError(f'Plot font is not installed: {requested_font}')
    summary['settings']['plot_font_requested'] = requested_font
    summary['settings']['plot_font_resolved'] = resolved_font
    if resolved_font.lower() != requested_font.lower():
        print(f'Font {requested_font} unavailable; using {resolved_font}')
    with plt.rc_context({'font.family': 'sans-serif', 'font.sans-serif': [resolved_font],
                         'font.size': 8, 'axes.labelsize': 8, 'xtick.labelsize': 7,
                         'ytick.labelsize': 7, 'legend.fontsize': 8,
                         'axes.linewidth': .6, 'xtick.major.width': .6,
                         'ytick.major.width': .6, 'pdf.fonttype': 42,
                         'ps.fonttype': 42, 'svg.fonttype': 'none'}):
        settings = summary['settings']
        width, baseline = settings['bin_width'], settings['baseline']
        colors = {'gain': '#D55E00', 'loss': '#0072B2', 'neutral': '#B8BEC4'}
        fig = plt.figure(figsize=(10, 5.4), layout='constrained')
        grid = fig.add_gridspec(3, 1, height_ratios=[4.32, 1.1, .72])
        profile = grid[0].subgridspec(2, 1, height_ratios=[4, .32], hspace=0)
        ax = fig.add_subplot(profile[0])
        calls = fig.add_subplot(profile[1], sharex=ax)
        bar = fig.add_subplot(grid[1])
        notes = fig.add_subplot(grid[2])
        notes.set_axis_off()
        compress = settings.get('remove_masked_regions', True)
        plot_masks = masks or {}
        spans = {r['chrom']: r['represented_bp'] for r in chromosomes}
        display_spans = {chrom: (int(compressed_positions(span, span, plot_masks.get(chrom, [])))
                                if compress else span) for chrom, span in spans.items()}
        def display_positions(chrom, positions):
            return (compressed_positions(positions, spans[chrom], plot_masks.get(chrom, []))
                    if compress else np.asarray(positions))
        offsets, ticks, labels = {}, [], []
        cursor = 0
        boundaries = [0]
        for i, row in enumerate(chromosomes):
            chrom, span = row['chrom'], row['represented_bp']
            offsets[chrom] = cursor
            display_span = display_spans[chrom]
            ticks.append((cursor + display_span / 2) / 1e6)
            labels.append(chrom[3:])
            if i % 2 == 0:
                for axis in (ax, calls):
                    axis.axvspan(cursor / 1e6, (cursor + display_span) / 1e6, color='#F3F4F5', zorder=0)
            values = track[chrom]
            differential = settings['source'] in ('difference', 'paired')
            good = np.isfinite(values) & ((values >= 0) | differential)
            signal = np.full(len(values), np.nan)
            if differential:
                signal[good] = values[good] - baseline
            else:
                signal[good] = np.log2(np.maximum(values[good], baseline * 1e-6) / baseline)
            # Display decimation affects only scatter, never segmentation or bp counts.
            stride = max(1, math.ceil(len(values) / 2500))
            indices = np.arange(0, len(values), stride)
            indices = indices[indices * width < span]
            positions = np.minimum((indices + .5) * width, span)
            if compress:
                keep = np.ones(len(positions), dtype=bool)
                for start, end in plot_masks.get(chrom, []):
                    keep &= ~((positions >= start) & (positions < end))
                indices, positions = indices[keep], positions[keep]
            x = (cursor + display_positions(chrom, positions)) / 1e6
            ax.scatter(x, np.clip(signal[indices], -2, 2), s=1.0, color='#526273', alpha=.3, linewidths=0, rasterized=True)
            cursor += display_span
            boundaries.append(cursor / 1e6)
        lines, line_colors = [], []
        for segment in segments:
            offset = offsets[segment['chrom']]
            start, end = (offset + display_positions(segment['chrom'],
                                                       [segment['start'], segment['end']])) / 1e6
            color = colors[segment['state']]
            y = np.clip(segment['median_signal'], -2, 2)
            lines.append([(start, y), (end, y)])
            line_colors.append(color)
            calls.broken_barh([(start, end-start)], (.2, .6), facecolors=color, linewidth=0)
        ax.add_collection(LineCollection(lines, colors=line_colors, linewidths=1.2))
        for threshold in (settings['gain_threshold'], settings['loss_threshold']):
            ax.axhline(threshold, color='#667585', ls='--', lw=.8)
        ax.axhline(0, color='#667585', lw=.65)
        for boundary in boundaries:
            for axis in (ax, calls):
                axis.axvline(boundary, color='white', lw=.8, zorder=3)
        plot_masks = masks or {}
        if settings.get('hide_masked_regions') and not compress:
            for row in chromosomes:
                chrom, span = row['chrom'], row['represented_bp']
                for start, end in plot_masks.get(chrom, []):
                    start, end = max(0, start), min(span, end)
                    if end > start:
                        for axis in (ax, calls):
                            axis.axvspan((offsets[chrom] + start) / 1e6,
                                         (offsets[chrom] + end) / 1e6,
                                         facecolor='white', edgecolor='none', zorder=4)
        ax.set(xlim=(0, cursor / 1e6), ylim=(-2.15, 2.15), ylabel='Median-centred difference' if summary['signal_units']=='difference' else 'Log2 copy-number signal')
        ax.tick_params(axis='x', labelbottom=False, bottom=False)
        ax.spines['bottom'].set_visible(False)
        ax.set_title(f"{Path(settings['input']).parent.name} - CNV Load", loc='left', fontsize=11, weight='normal', pad=10)
        ax.legend(handles=[Patch(color=colors[k], label=k.title()) for k in colors], loc='upper right', frameon=False, ncol=3)
        calls.set(yticks=[], ylim=(0, 1), xticks=ticks, xticklabels=labels, xlabel='Chromosome (masked intervals removed)' if compress else 'Chromosome')
        left = 0
        for state in ('gain', 'loss', 'neutral'):
            percent = summary[state + '_percent']
            bar.barh(0, percent, left=left, color=colors[state], height=.45)
            if percent >= 5:
                bar.text(left+percent/2, 0, f'{state.title()} {percent:.2f}%', ha='center', va='center', fontsize=8, color='white' if state != 'neutral' else '#263442')
            left += percent
        bar.set(xlim=(0, 100), ylim=(-.5, .8), yticks=[], xlabel='Callable autosomal genome (%)')
        bar.set_title(f"Gain {summary['gain_percent']:.2f}%    Loss {summary['loss_percent']:.2f}%    Total altered {summary['altered_percent']:.2f}%", loc='left', fontsize=9, pad=8)
        for i, state in enumerate(('gain', 'loss')):
            selected = [r['chrom'][3:] for r in chromosomes
                        if r.get('whole_chromosome_state') == state]
            label = ', '.join(selected) if selected else 'None'
            notes.text(0, .98 - i * .32, f"Whole-chromosome {'gains' if state == 'gain' else 'losses'}: {label}",
                       transform=notes.transAxes, va='top', fontsize=8,
                       color=colors[state])
        unassessed = [r['chrom'][3:] for r in chromosomes
                      if r.get('whole_chromosome_state', 'unassessed') == 'unassessed']
        footnote = (f"Callable {summary['callable_bp']/1e9:.3f} Gb; "
                    f"masked {summary['masked_bp']/1e6:.2f} Mb; "
                    f"unknown {summary['unknown_bp']/1e6:.2f} Mb. "
                    "Call-strip gaps: excluded/uncalled. Signal clipped at ±2.")
        if settings.get('hide_masked_regions') and not compress:
            footnote += ' Masked regions blanked in profile.'
        if compress:
            footnote += ' Axis excludes masked intervals.'
        if unassessed:
            footnote += " Whole-chromosome assessment incomplete."
        if width >= 1_000_000:
            footnote += f" Coarse bins: {width / 1e6:.1f} Mb."
        import textwrap
        notes.text(0, .27, textwrap.fill(footnote, 130), transform=notes.transAxes,
                   va='top', fontsize=6.5, color='#4D4D4D')
        for axis in (ax, calls, bar):
            axis.spines[['top', 'right', 'left']].set_visible(False)
        # Continue chromosome shading across the layout gap between the axes.
        fig.canvas.draw()
        from matplotlib.patches import Rectangle
        top_box, call_box = ax.get_position(), calls.get_position()
        genome_span = cursor / 1e6
        for i, row in enumerate(chromosomes):
            if i % 2 == 0:
                left = top_box.x0 + offsets[row['chrom']] / 1e6 / genome_span * top_box.width
                band_width = display_spans[row['chrom']] / 1e6 / genome_span * top_box.width
                fig.add_artist(Rectangle((left, call_box.y1), band_width,
                                         max(0, top_box.y0 - call_box.y1),
                                         transform=fig.transFigure, facecolor='#F3F4F5',
                                         edgecolor='none', zorder=-1))
        fig.set_layout_engine('none')
        fig.savefig(outdir / 'cnv_burden.png', dpi=600, facecolor='white')
        fig.savefig(outdir / 'cnv_burden.pdf', facecolor='white')
        fig.savefig(outdir / 'cnv_burden.svg', facecolor='white')
        plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input', type=Path, help='ROBIN sample directory or CNV/CNV3.npy')
    parser.add_argument('--source', choices=['auto', 'sample', 'difference', 'paired'], default='auto')
    parser.add_argument('--reference', type=Path, help='CNV2.npy for paired mode')
    parser.add_argument('--metadata', type=Path, help='Defaults to sibling CNV_dict.npy')
    parser.add_argument('--bin-width', type=int, help='Required if metadata has no bin_width')
    parser.add_argument('--method', choices=['kernel', 'bins'], default='kernel')
    parser.add_argument('--penalty', type=float, help='Defaults to saved ROBIN penalty, otherwise 10')
    parser.add_argument('--baseline', type=float, default=None, help='Fixed baseline override; default is autosomal median')
    parser.add_argument('--gain-threshold', type=float, default=.3, help='Log2 gain threshold')
    parser.add_argument('--loss-threshold', type=float, default=-.3, help='Log2 loss threshold')
    parser.add_argument('--difference-gain-threshold', type=float, default=.5, help='Gain threshold in median-centred difference units')
    parser.add_argument('--difference-loss-threshold', type=float, default=-.5, help='Loss threshold in median-centred difference units')
    centromeres = parser.add_mutually_exclusive_group()
    centromeres.add_argument('--centromere-bed', type=Path, help='Build-compatible centromere BED; no mask if omitted')
    centromeres.add_argument('--no-centromere-mask', action='store_true', help='Disable default ROBIN centromere masking')
    parser.add_argument('--exclude-bed', type=Path, help='0-based half-open exclusion BED')
    parser.add_argument('--chrom-sizes', type=Path, help='Reference .fai or chrom sizes (first two columns)')
    parser.add_argument('--whole-chromosome-fraction', type=float, default=.9,
                        help='Minimum callable coverage and same-state fraction for whole-chromosome calls (default 0.9; requires --chrom-sizes)')
    plot_masks = parser.add_mutually_exclusive_group()
    plot_masks.add_argument('--remove-masked-regions', dest='plot_mask_mode',
                            action='store_const', const='remove',
                            help='Remove masked intervals from the plot axis (default)')
    plot_masks.add_argument('--hide-masked-regions', dest='plot_mask_mode',
                            action='store_const', const='hide',
                            help='Blank masked regions while preserving genomic positions')
    plot_masks.add_argument('--keep-masked-regions', dest='plot_mask_mode',
                            action='store_const', const='keep',
                            help='Keep masked intervals and raw signal in the profile')
    parser.set_defaults(plot_mask_mode='remove')
    parser.add_argument('--font', default='Helvetica', help='Plot font (default Helvetica; falls back to Nimbus Sans, Arial or Liberation Sans)')
    parser.add_argument('--plot', action='store_true', help='Save genome profile and burden PNG/PDF/SVG')
    parser.add_argument('--outdir', type=Path, required=True)
    args = parser.parse_args()
    try:
        directory = args.input if args.input.is_dir() else args.input.parent
        source = args.source
        if args.input.is_dir():
            if source == 'auto':
                source = 'difference' if (directory / 'CNV3.npy').exists() else 'paired' if (directory / 'CNV2.npy').exists() else 'sample'
            path = directory / ('CNV3.npy' if source == 'difference' else 'CNV.npy')
        else:
            path = args.input
            if path.name == 'CNV2.npy':
                raise ValueError('CNV2.npy is a reference, not a tumour profile; supply CNV.npy with --source paired --reference CNV2.npy')
            if source == 'auto':
                if path.name not in ('CNV.npy', 'CNV3.npy'):
                    raise ValueError('For a renamed input specify --source sample or difference')
                source = 'difference' if path.name == 'CNV3.npy' else 'sample'
        metadata_path = args.metadata or directory / 'CNV_dict.npy'
        metadata = load_map(metadata_path) if metadata_path.exists() else {}
        width = args.bin_width if args.bin_width is not None else metadata.get('bin_width')
        if width is None or int(width) != width or width <= 0:
            raise ValueError('A positive integer bin width is required in metadata or --bin-width')
        differential = source in ('difference', 'paired')
        if differential:
            args.gain_threshold, args.loss_threshold = args.difference_gain_threshold, args.difference_loss_threshold
        penalty = args.penalty if args.penalty is not None else float(metadata.get('penalty_value', 10))
        if not all(np.isfinite(v) for v in (penalty, args.gain_threshold, args.loss_threshold)) or penalty <= 0 or (args.baseline is not None and (not np.isfinite(args.baseline) or (not differential and args.baseline <= 0))) or not args.loss_threshold < 0 < args.gain_threshold:
            raise ValueError('Require positive finite baseline/penalty and loss < 0 < gain thresholds')
        track = load_track(path)
        reference_path = None
        if source == 'paired':
            from scipy.ndimage import uniform_filter1d
            reference_path = args.reference or directory / 'CNV2.npy'
            reference = load_track(reference_path)
            if track.keys() != reference.keys() or any(len(track[k]) != len(reference[k]) for k in track):
                raise ValueError('Paired arrays must have identical autosomes and lengths; padding would create artificial CNVs')
            track = {k: uniform_filter1d(v, size=3, mode='nearest') - uniform_filter1d(reference[k], size=3, mode='nearest') for k, v in track.items()}
        elif args.reference:
            raise ValueError('--reference requires --source paired')
        lengths = None
        if args.chrom_sizes:
            lengths = {}
            for line in args.chrom_sizes.read_text().splitlines():
                if not line.strip() or line.startswith('#'):
                    continue
                chrom, length, *_ = line.split()
                chrom = canonical(chrom)
                if chrom in lengths or int(length) <= 0:
                    raise ValueError('Chromosome lengths must be unique and positive')
                lengths[chrom] = int(length)
        masks, centromere_path = resolve_masks(args.centromere_bed, args.exclude_bed, args.no_centromere_mask)
        summary, chromosomes, segments = analyse(track, int(width), delta=source in ('difference', 'paired'), baseline=args.baseline, method=args.method, penalty=penalty, gain=args.gain_threshold, loss=args.loss_threshold, lengths=lengths, masks=masks, whole_fraction=args.whole_chromosome_fraction)
        summary['settings'] = dict(input=str(path.resolve()), source=source, reference=str(reference_path.resolve()) if reference_path else None, bin_width=int(width), method=args.method, kernel='linear' if args.method == 'kernel' else None, penalty=penalty, baseline=summary['baseline'], gain_threshold=args.gain_threshold, loss_threshold=args.loss_threshold, exclude_bed=str(args.exclude_bed) if args.exclude_bed else None, chrom_sizes=str(args.chrom_sizes) if args.chrom_sizes else None, denominator='finite unmasked represented autosomal bases; nonnegative required for linear profiles', numpy_version=np.__version__)
        summary['settings']['whole_chromosome_fraction'] = args.whole_chromosome_fraction
        summary['settings']['whole_chromosome_bp'] = 'supporting altered bp, already included in gain/loss totals'
        import hashlib
        summary['settings']['centromere_mask'] = str(centromere_path.resolve()) if centromere_path else None
        summary['settings']['centromere_mask_sha256'] = hashlib.sha256(centromere_path.read_bytes()).hexdigest() if centromere_path else None
        summary['settings']['plot_font'] = args.font
        summary['settings']['hide_masked_regions'] = args.plot_mask_mode == 'hide'
        summary['settings']['remove_masked_regions'] = args.plot_mask_mode == 'remove'
        args.outdir.mkdir(parents=True, exist_ok=True)
        if args.plot:
            plot_burden(track, summary, chromosomes, segments, args.outdir, masks=masks)
        (args.outdir / 'summary.json').write_text(json.dumps(summary, indent=2, allow_nan=False) + '\n')
        write_tsv(args.outdir / 'summary.tsv', [{k: v for k, v in summary.items() if k != 'settings'}])
        write_tsv(args.outdir / 'chromosomes.tsv', chromosomes)
        write_tsv(args.outdir / 'segments.tsv', segments)
        print(f"Gain {summary['gain_percent']:.3f}% | loss {summary['loss_percent']:.3f}% | altered {summary['altered_percent']:.3f}% of {summary['callable_bp']:,} callable autosomal bases")
        print(f"Whole-chromosome gains: {summary['whole_chromosome_gain_count']} | losses: {summary['whole_chromosome_loss_count']} (see chromosomes.tsv; unassessed without reference lengths)")
    except (ValueError, OSError, ImportError, TypeError) as error:
        parser.exit(2, f'Error: {error}\n')


if __name__ == '__main__':
    main()
