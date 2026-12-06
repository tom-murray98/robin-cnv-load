#!/usr/bin/env python3
"""Cache toolkit CNV calls once; render editable diagnosis-grouped genome strips."""
import argparse
import collections
import concurrent.futures
import csv
import hashlib
import json
import os
from pathlib import Path
import re
import sys
import tempfile

os.environ.setdefault('MPLCONFIGDIR', '/tmp/robin_cnv_cohort_mpl')
import numpy as np
from cnv_load import analyse, canonical, compressed_positions, load_map, load_track, resolve_masks, subtract, write_tsv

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
                         toolkit_sha256=digest(BASE / 'cnv_load.py'))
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


def group_for(row, mode):
    override = row.get('group_override', '').strip()
    if override:
        return override
    majority = row.get('nanopore_group', 'Unclassified')
    clinical = row.get('nhs_panel_group', '')
    if mode == 'auto':
        return clinical or majority
    if mode == 'nhs':
        return clinical or 'No NHS/panel diagnosis'
    return majority


def render_groups(args):
    from types import SimpleNamespace
    export = args.figure_dir or args.outdir / 'classification_pngs'
    export.mkdir(parents=True, exist_ok=True)
    metadata_dir = export / 'metadata'
    metadata_dir.mkdir(exist_ok=True)
    grouped = collections.defaultdict(list)
    for row in read_csv(args.metadata or args.outdir / 'samples.csv'):
        if enabled(row):
            grouped[group_for(row, args.group_by)].append(row)
    manifest, used = [], set()
    for index, (label, records) in enumerate(sorted(grouped.items(), key=lambda x: x[0].casefold()), 1):
        slug = re.sub(r'[^A-Za-z0-9]+', '_', label).strip('_') or 'Unclassified'
        name = f'{index:02d}_{slug}'
        if name in used:
            raise ValueError(f'Duplicate classification filename: {name}')
        used.add(name)
        metadata = metadata_dir / f'{name}.csv'
        save_csv(metadata, records)
        options = dict(vars(args))
        options.update(metadata=metadata, name=name, figure_dir=export,
                       formats=['png'], hide_footer=True, split_groups=False,
                       title=args.title or 'CNV Load')
        render(SimpleNamespace(**options))
        manifest.append(dict(classification=label, samples=len(records), png=f'{name}.png', metadata=str(metadata)))
    save_csv(export / 'classifications.csv', manifest)
    print(f'Exported {len(manifest)} classification PNGs to {export}', flush=True)


def render(args):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib import font_manager
    from matplotlib.collections import LineCollection
    from matplotlib.lines import Line2D
    out = args.outdir
    export = getattr(args, 'figure_dir', None) or out
    export.mkdir(parents=True, exist_ok=True)
    config = json.loads((out / 'analysis_config.json').read_text())
    lengths_path = out / 'reference/chrom_sizes.fai'
    mask_path = out / 'reference/centromeres.bed'
    lengths_path = lengths_path if lengths_path.exists() else Path(config['chrom_sizes'])
    mask_path = mask_path if mask_path.exists() else Path(config['centromere_bed'])
    if digest(lengths_path) != config['chrom_sizes_sha256']:
        raise ValueError('Plot reference lengths differ from the analysis reference')
    lengths = load_lengths(lengths_path)
    masks = {} if config.get('mask_disabled') else resolve_masks(mask_path)[0]
    mask_sha = digest(mask_path)
    heatmap = getattr(args, 'copy_number_heatmap', False)
    show_coverage = getattr(args, 'show_coverage', False)
    coverage_records = []
    heat_rows, heat_provenance, heat_edges = [], [], None
    rows, excluded = [], []
    failed = {r['sample'] for r in read_csv(out / 'analysis_status.csv')
              if r['status'] == 'failed'} if (out / 'analysis_status.csv').exists() else set()
    for r in read_csv(args.metadata or out / 'samples.csv'):
        if not enabled(r):
            continue
        folder = out / 'calls' / r['sample']
        if r['sample'] in failed or not (folder / 'complete.json').exists():
            excluded.append(dict(sample=r['sample'], reason='No completed call cache'))
            continue
        completion = json.loads((folder / 'complete.json').read_text())
        if completion['signature']['centromere_sha256'] != mask_sha:
            raise ValueError(f"Plot mask differs from the call mask for {r['sample']}")
        r['plot_group'] = group_for(r, args.group_by)
        r['summary'] = json.loads((folder / 'summary.json').read_text())
        r['segments'] = read_csv_tsv(folder / 'segments.tsv')
        if show_coverage:
            from cohort_coverage import coverage_for
            r['coverage'] = coverage_for(r, folder, lengths, digest,
                                          refresh=getattr(args, 'refresh_coverage', False))
            coverage_records.append(r['coverage'])
        if heatmap:
            from cohort_heatmap import sample_track, rasterise
            try:
                track, info = sample_track(r, folder, digest)
                edges, values, coverage = rasterise(track, int(r['bin_width']), lengths, masks,
                    CHROMS, step=args.heatmap_bin_bp, compress=not args.keep_centromeres)
                r['heat_values'], r['heat_bp'], r['heat_edges'] = values, coverage, edges
                r['heat_provenance'] = dict(sample=r['sample'], status='available', **info)
            except (OSError, ValueError, KeyError) as error:
                r['heat_provenance'] = dict(sample=r['sample'], status='unavailable', reason=str(error))
                print(f"Heatmap unavailable for {r['sample']}: {error}", flush=True)
        rows.append(r)
    if not rows:
        raise ValueError('No completed samples to render')
    rows.sort(key=lambda r: (r['plot_group'].casefold(), number(r.get('row_order'), float('inf')), r['sample']))
    font = args.font
    try:
        font_manager.findfont(font, fallback_to_default=False)
    except ValueError:
        if font.lower() != 'helvetica':
            raise
        font = 'Nimbus Sans'
        font_manager.findfont(font, fallback_to_default=False)
    spans = {c: int(compressed_positions(lengths[c], lengths[c], masks.get(c, [])))
             if not args.keep_centromeres else lengths[c] for c in CHROMS}
    offsets, position = {}, 0
    for c in CHROMS:
        offsets[c] = position
        position += spans[c]
    def x(c, v):
        v = np.asarray(v)
        return (offsets[c] + (v if args.keep_centromeres else
                compressed_positions(v, lengths[c], masks.get(c, [])))) / 1e6
    y, previous, groups, lines, linecolors, audit = 0, None, [], [], [], []
    for r in rows:
        if r['plot_group'] != previous:
            import textwrap
            label_lines = len(textwrap.wrap(r['plot_group'], 100))
            y += .85 + .6 * (label_lines - 1)
            groups.append((y - .35, r['plot_group']))
            previous = r['plot_group']
        r['y'] = y
        for segment in r['segments']:
            c = segment['chrom']
            start, end = x(c, [int(segment['start']), int(segment['end'])])
            if end <= start:
                continue
            state = segment['state']
            lines.append([(start, y), (end, y)])
            linecolors.append({'gain': args.gain_color, 'loss': args.loss_color, 'neutral': '#BFC3C7'}[state])
        s = r['summary']
        audit.append(dict(sample=r['sample'], group=r['plot_group'], source=r['source'],
                          input=r['input'], bin_width=r['bin_width'],
                          gain_percent=s['gain_percent'], loss_percent=s['loss_percent'],
                          altered_percent=s['altered_percent'], callable_bp=s['callable_bp']))
        if show_coverage:
            audit[-1]['coverage_x'] = r['coverage']['coverage_x']
            audit[-1]['coverage_status'] = r['coverage']['status']
            audit[-1]['coverage_source'] = r['coverage']['source']
        y += 1.5 if heatmap else 1
    figure_height = max(5., y * args.row_height + 1.6)
    with plt.rc_context({'font.family': font, 'font.size': 7, 'axes.linewidth': .5,
                         'pdf.fonttype': 42, 'svg.fonttype': 'none'}):
        fig, ax = plt.subplots(figsize=(args.width, figure_height))
        fig.subplots_adjust(left=.27, right=.82 if show_coverage else .88, top=1 - .65 / figure_height,
                            bottom=(1.1 if heatmap else .65) / figure_height)
        for i, c in enumerate(CHROMS):
            if i % 2 == 0:
                ax.axvspan(offsets[c]/1e6, (offsets[c]+spans[c])/1e6,
                           facecolor='#F2F3F4', zorder=0)
            ax.axvline(offsets[c]/1e6, color='white', lw=.6)
        ax.add_collection(LineCollection(lines, colors=linecolors, linewidths=args.line_width, capstyle='butt'))
        if heatmap:
            from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
            from matplotlib.cm import ScalarMappable
            cmap = LinearSegmentedColormap.from_list('copy_number', [args.loss_color, '#FFFFFF', args.gain_color])
            cmap.set_bad('#E0E0E0')
            norm = TwoSlopeNorm(vmin=0, vcenter=2, vmax=args.heatmap_max_cn)
            # All rows share an identical mask and reference coordinate axis.
            heat_edges = next((r['heat_edges'] for r in rows if 'heat_edges' in r), None)
            if heat_edges is None:
                raise ValueError('No matching sample copy-number arrays available')
            for r in rows:
                values = r.get('heat_values', np.full(len(heat_edges)-1, np.nan))
                if 'heat_edges' in r and not np.array_equal(r['heat_edges'], heat_edges):
                    raise ValueError('Heatmap coordinate grids differ')
                ax.pcolormesh(heat_edges/1e6, [r['y']+.28, r['y']+.65],
                              np.ma.masked_invalid(values[np.newaxis,:]), cmap=cmap, norm=norm,
                              shading='flat', rasterized=True, edgecolors='none', zorder=2)
                heat_rows.append(values)
                heat_provenance.append(r['heat_provenance'])
            cax = fig.add_axes([.35, .55/figure_height, .25, .09/figure_height])
            cb = fig.colorbar(ScalarMappable(norm=norm, cmap=cmap), cax=cax,
                              orientation='horizontal', extend='max', ticks=[0,1,2,3,args.heatmap_max_cn])
            cb.ax.tick_params(labelsize=6, length=2)
            cb.set_label('Estimated sample copy number (bp-weighted display mean)', fontsize=6)
        for r in rows:
            label = r['sample']
            if int(r['bin_width']) >= 1_000_000:
                label += ' *'
            ax.text(-.012, r['y'], label, transform=ax.get_yaxis_transform(),
                    ha='right', va='center', fontsize=6.5)
            ax.text(1.01, r['y'], f"{r['summary']['altered_percent']:.1f}%", transform=ax.get_yaxis_transform(),
                    ha='left', va='center', fontsize=6.5)
            if show_coverage:
                depth = r['coverage']['coverage_x']
                depth_label = f'{depth:.2f}×' if depth is not None else 'N/A'
                ax.text(1.115, r['y'], depth_label, transform=ax.get_yaxis_transform(),
                        ha='left', va='center', fontsize=6.5)
        for gy, label in groups:
            import textwrap
            ax.text(0, gy, textwrap.fill(label, 100), va='bottom', ha='left', fontsize=7,
                    weight='bold', bbox=dict(facecolor='white', edgecolor='none', pad=.5))
        ax.set(xlim=(0, position/1e6), ylim=(y-.3, -.8), yticks=[],
               xticks=[(offsets[c]+spans[c]/2)/1e6 for c in CHROMS],
               xticklabels=[c[3:] for c in CHROMS],
               xlabel='Chromosome' + ('' if args.keep_centromeres else ' (masked intervals removed)'))
        ax.tick_params(axis='x', labelsize=7, length=2)
        ax.spines[['left', 'right', 'top']].set_visible(False)
        ax.set_title(args.title or 'Cohort CNV Load', loc='left', fontsize=11, pad=20)
        ax.text(1.01, -.6, 'CNV load', transform=ax.get_yaxis_transform(), fontsize=7)
        if show_coverage:
            ax.text(1.115, -.6, 'Depth (×)', transform=ax.get_yaxis_transform(), fontsize=7)
        ax.legend(handles=[Line2D([0],[0],color=args.gain_color,lw=2,label='Gain'),
                           Line2D([0],[0],color=args.loss_color,lw=2,label='Loss'),
                           Line2D([0],[0],color='#BFC3C7',lw=2,label='Neutral')],
                  loc='lower right', bbox_to_anchor=(1, 1.002), frameon=False, ncol=3, fontsize=7)
        if not getattr(args, 'hide_footer', False):
            fig.text(.27, .12 / figure_height,
                     f'{len(rows)} samples; autosomes only. Gaps: unknown/unrepresented. * bins ≥1 Mb. ' +
                     ('Upper: calls; lower: sample CN. Grey heatmap: unavailable. ' if heatmap else '') +
                     'Nanopore labels are predictions; unverified clinical links are flagged.', fontsize=6)
        stem = args.name
        if Path(stem).name != stem:
            raise ValueError('--name must be a filename stem')
        import shutil
        with tempfile.TemporaryDirectory(prefix='cnv-figure-') as temporary:
            for ext in getattr(args, 'formats', ['png', 'pdf', 'svg']):
                local = Path(temporary) / f'{stem}.{ext}'
                fig.savefig(local, dpi=args.dpi, facecolor='white')
                shutil.copyfile(local, export / local.name)
        plt.close(fig)
    if heatmap:
        np.savez_compressed(export / f'{args.name}_heatmap.npz',
                            samples=np.array([r['sample'] for r in rows]), edges_bp=heat_edges,
                            copy_number=np.vstack(heat_rows))
        save_csv(export / f'{args.name}_heatmap_sources.csv', heat_provenance)
    if show_coverage:
        save_csv(export / f'{args.name}_coverage_sources.csv', coverage_records)
    save_csv(export / f'{args.name}_rows.csv', audit)
    save_csv(export / f'{args.name}_excluded.csv', excluded, ['sample', 'reason'])
    plot_settings = {k: str(v) if isinstance(v, Path) else v for k, v in vars(args).items()}
    plot_settings.update(resolved_font=font, mask_sha256=mask_sha,
                         reference_lengths_sha256=digest(lengths_path),
                         gain_color=args.gain_color, loss_color=args.loss_color)
    (export / f'{args.name}_plot_settings.json').write_text(json.dumps(plot_settings, indent=2))
    print(f'Rendered {len(rows)} samples in {len(groups)} groups: {export / args.name}', flush=True)


def read_csv_tsv(path):
    with Path(path).open(newline='') as h:
        return list(csv.DictReader(h, delimiter='\t'))
