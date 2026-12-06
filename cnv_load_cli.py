#!/usr/bin/env python3
"""Calculate and plot a sample-profile CNV cohort from explicit input files."""
import argparse
import math
import os
from pathlib import Path
os.environ.setdefault('MPLCONFIGDIR','/tmp/cnv-load-manifest-mpl')


def main():
    p=argparse.ArgumentParser(description=__doc__,formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    p.add_argument('--samples',type=Path,required=True,help='Sample directory containing CNV.npy and CNV_dict.npy, or CSV/TSV: sample,cnv_path (file or directory); optional bin_width,metadata_path')
    p.add_argument('--reference',type=Path,required=True,help='Matching reference FASTA, .fai or chromosome sizes file')
    p.add_argument('--output-dir',type=Path,required=True,help='Analysis cache and plot destination')
    p.add_argument('--classifications',type=Path,help='Optional CSV/TSV classification overrides: sample,classification; otherwise majority of ROBIN classifier top calls')
    p.add_argument('--coverage',type=Path,help='Optional CSV/TSV depth overrides: sample,coverage_x; otherwise calculate from sibling coverage_main.csv')
    p.add_argument('--mask-bed',type=Path,help='Build-compatible centromere/exclusion BED; no mask if omitted')
    p.add_argument('--workers',type=int,default=3)
    p.add_argument('--baseline',type=float,default=2.)
    p.add_argument('--gain-threshold',type=float,default=.3)
    p.add_argument('--loss-threshold',type=float,default=-.3)
    p.add_argument('--penalty',type=float,default=10.)
    p.add_argument('--whole-fraction',type=float,default=.9)
    p.add_argument('--name',default='cnv_load')
    p.add_argument('--title',default='CNV Load')
    p.add_argument('--split-groups',action='store_true')
    p.add_argument('--hide-footer',action='store_true')
    p.add_argument('--formats',nargs='+',choices=['png','pdf','svg'],default=['png','pdf','svg'])
    p.add_argument('--font',default='Helvetica')
    p.add_argument('--heatmap',dest='copy_number_heatmap',action=argparse.BooleanOptionalAction,default=True)
    p.add_argument('--heatmap-bin-bp',type=int,default=1_000_000)
    p.add_argument('--heatmap-max-cn',type=float,default=4.)
    p.add_argument('--dpi',type=int,default=300)
    p.add_argument('--width',type=float,default=15.)
    p.add_argument('--row-height',type=float,default=.18)
    p.add_argument('--line-width',type=float,default=2.2)
    p.add_argument('--gain-color',default='#0072B2')
    p.add_argument('--loss-color',default='#D62728')
    p.add_argument('--keep-centromeres',action='store_true')
    a=p.parse_args()
    for name in ('samples','reference','output_dir','classifications','coverage','mask_bed'):
        value=getattr(a,name)
        if value is not None:setattr(a,name,value.expanduser().resolve())
    positive=(a.workers,a.baseline,a.penalty,a.heatmap_bin_bp,a.dpi,a.width,a.row_height,a.line_width)
    if not all(math.isfinite(v) and v>0 for v in positive):p.error('Dimensions and analysis parameters must be positive and finite')
    if not math.isfinite(a.gain_threshold) or not math.isfinite(a.loss_threshold) or not a.loss_threshold<0<a.gain_threshold:p.error('Require loss threshold <0< gain threshold')
    if not math.isfinite(a.whole_fraction) or not .5<a.whole_fraction<=1:p.error('Whole fraction must be in (0.5, 1]')
    if not math.isfinite(a.heatmap_max_cn) or a.heatmap_max_cn<=2:p.error('Heatmap maximum must be >2')
    try:
        from manifest_workflow import prepare
        from cohort import call_all,render,render_groups
        a.outdir=prepare(a)
        failures=call_all(a)
        if failures:p.exit(1,f'{failures} sample(s) failed; inspect analysis_status.csv and rerun to resume.\n')
        a.metadata=None;a.figure_dir=a.outdir/'plots';a.group_by='nanopore'
        a.show_coverage=True;a.refresh_coverage=False
        if a.split_groups:render_groups(a)
        else:render(a)
    except (OSError,ValueError,KeyError,ImportError) as error:
        p.exit(2,f'Error: {error}\n')


if __name__=='__main__':main()
