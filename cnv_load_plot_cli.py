#!/usr/bin/env python3
"""Plot cached cohort CNV calls, sample copy-number heatmaps and sequencing depth."""
import argparse
import os
from pathlib import Path

os.environ.setdefault('MPLCONFIGDIR', '/tmp/cnv-load-plot-mpl')


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.ArgumentDefaultsHelpFormatter,
        epilog='Uses cached calls; never recalculates CNVs or opens BAMs. Use cnv-load for analysis.')
    parser.add_argument('--cohort', type=Path, required=True,
        help='Cohort directory containing samples.csv, analysis_config.json and calls/')
    parser.add_argument('--output-dir', '--figure-dir', dest='figure_dir', type=Path,
        help='Figure and plot-audit directory; defaults to COHORT/plots')
    parser.add_argument('--metadata', type=Path, help='Edited sample CSV for grouping, ordering or exclusions')
    parser.add_argument('--group-by', choices=['nanopore','auto','nhs'], default='nanopore',
        help='Nanopore majority, NHS/panel-first with fallback (auto), or NHS/panel only')
    parser.add_argument('--split-groups', action='store_true', help='One PNG per classification, without explanatory footer')
    parser.add_argument('--name', default='cnv_load', help='Filename stem for a combined figure')
    parser.add_argument('--title', default='CNV Load')
    parser.add_argument('--formats', nargs='+', choices=['png','pdf','svg'], default=['png','pdf','svg'])
    parser.add_argument('--heatmap', dest='copy_number_heatmap', action=argparse.BooleanOptionalAction, default=True,
        help='Include estimated sample copy-number heatmap below each call bar')
    parser.add_argument('--coverage', dest='show_coverage', action=argparse.BooleanOptionalAction, default=True,
        help='Include mean autosomal sequencing depth')
    parser.add_argument('--refresh-coverage', action='store_true')
    parser.add_argument('--hide-footer', action='store_true')
    parser.add_argument('--keep-centromeres', action='store_true', help='Preserve masked spans on the display axis')
    parser.add_argument('--font', default='Helvetica')
    parser.add_argument('--gain-color', default='#0072B2')
    parser.add_argument('--loss-color', default='#D62728')
    parser.add_argument('--line-width', type=float, default=2.2)
    parser.add_argument('--width', type=float, default=15.)
    parser.add_argument('--row-height', type=float, default=.18)
    parser.add_argument('--dpi', type=int, default=300)
    parser.add_argument('--heatmap-bin-bp', type=int, default=1_000_000)
    parser.add_argument('--heatmap-max-cn', type=float, default=4.)
    args = parser.parse_args()
    import math
    if any(not math.isfinite(x) or x <= 0 for x in
           (args.line_width,args.width,args.row_height,args.dpi,args.heatmap_bin_bp)):
        parser.error('Plot dimensions, DPI and heatmap bin width must be positive and finite')
    if not math.isfinite(args.heatmap_max_cn) or args.heatmap_max_cn <= 2:
        parser.error('--heatmap-max-cn must be finite and greater than 2')
    args.outdir = args.cohort.expanduser().resolve()
    for required in ('analysis_config.json','calls'):
        if not (args.outdir / required).exists():
            parser.error(f'Missing cohort input: {args.outdir / required}')
    args.metadata = (args.metadata.expanduser().resolve() if args.metadata else args.outdir/'samples.csv')
    if not args.metadata.is_file():
        parser.error(f'Missing sample metadata: {args.metadata}')
    args.figure_dir = (args.figure_dir.expanduser().resolve() if args.figure_dir else args.outdir/'plots')
    try:
        from cohort import render, render_groups
        if args.split_groups:
            render_groups(args)
        else:
            render(args)
    except (OSError,ValueError,KeyError,ImportError) as error:
        parser.exit(2, f'Error: {error}\n')


if __name__ == '__main__':
    main()
