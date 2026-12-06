# ROBIN CNV Load

Calculate autosomal copy-number variation (CNV) load from ROBIN sample profiles
and render stacked whole-genome call tracks. Gains are blue and losses red.
Optional paired copy-number heatmaps help compare calls with the input signal.
Analysis is cached so plots, labels and grouping can be changed independently.

## Install

Requires Python 3.10 or newer. From this repository:

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install .
cnv-load --help
cnv-load-plot --help
```

For development use `python -m pip install -e .`. The executable wrappers in the
repository also work directly when the dependencies are installed. Helvetica
is requested by default; an available sans-serif font is used as a fallback.
Use `--font 'DejaVu Sans'` to choose an explicitly available font.

## Analyse a sample

```bash
cnv-load --samples /path/to/robin/sample_output \
  --reference /path/to/matching/reference.fa.fai \
  --output-dir /path/to/results
```

The sample directory must contain `CNV.npy` and `CNV_dict.npy` with `bin_width`.
The directory name becomes the sample ID. Input dictionaries are loaded using
NumPy pickle support, so use trusted ROBIN files only. Reference inputs may be
FASTA (also gzip), a FASTA index, or a two-column chromosome sizes file containing
autosomes 1–22. It supplies chromosome lengths, not a CNV2 control profile.
The genome build and bin coordinates must match the arrays.

## Analyse a cohort

Supply a CSV/TSV with `sample,cnv_path`:

```csv
sample,cnv_path
sample_A,/path/to/sample_A
sample_B,/path/to/sample_B/CNV.npy
```

```bash
cnv-load --samples samples.csv --reference reference.fa.fai --output-dir results
```

Paths may name sample directories or array files. Relative paths are resolved
against the manifest directory. Optional `bin_width` overrides the sibling
`CNV_dict.npy`; optional `metadata_path` selects another metadata dictionary.
Sample IDs must be unique and safe as directory names. The reference and output
directory are mandatory. CNV2.npy and CNV3.npy are rejected by this workflow.
No samples are discovered recursively.

For a matching centromere/exclusion BED use `--mask-bed centromeres.bed`.
Masking is disabled when omitted; no build-specific resource is assumed or
bundled. BED intervals are zero-based, half-open. Masked spans are removed from
the display axis by default; `--keep-centromeres` preserves their display space.

### Classification

Default classification uses classifier CSVs beside CNV.npy (case insensitive):
`NanoDX_scores.csv`, `PanNanoDX_scores.csv`, `sturgeon_scores.csv`, and
`random_forest_scores.csv`. Each caller contributes its highest-scoring class
from the prediction with most probes, then latest timestamp/row. Existing class
name harmonisation handles underscores, commas and hierarchical labels.
A strict majority (>50% of valid callers) assigns the class. A tie or plurality
without a majority is `No majority`. One valid caller is labelled
`Single classifier: CLASS`; none is `Unclassified`. Tied top scores exclude a
caller and are recorded. Scores are not compared across callers.

To override selected samples, use `--classifications classifications.csv`:

```csv
sample,classification
sample_A,GBM RTK II
```

Missing/blank overrides fall back to automatic classification. NHS/panel labels
can also be supplied here. Unknown sample IDs and duplicates are rejected.
`calls/SAMPLE/classification_provenance.json` records labels, votes, scores,
source hashes and issues.

### Sequencing coverage

By default `coverage_main.csv` beside CNV.npy supplies length-weighted mean
sequencing depth across chromosomes 1–22:
`sum(meandepth * chromosome_length) / sum(chromosome_length)`.
Zero-depth bases and centromeres are included. Every autosome must have one
full-length record matching the reference; absent or invalid summaries show
N/A. This is depth in ×, separate from normalised copy number.

Use `--coverage coverage.csv` to override selected samples:

```csv
sample,coverage_x
sample_A,10.4
```

Blank or absent values fall back to coverage_main.csv; zero is valid.
Coverage source and calculation details are recorded per sample. Templates for
both overrides and the manifest are in `examples/manifest_inputs/`.

## Calls and outputs

The caller uses autosomes 1–22, nonnegative finite copy-number estimates and a
baseline of 2. It segments log2(copy number / baseline) with a linear kernel
(default penalty 10). Segment median >0.3 calls a gain and <-0.3 a loss.
CNV Load is 100 × (gained bp + lost bp) / callable bp, with exact base-pair
weights after exclusions. Whole-chromosome labels require at least 90% reference
coverage and 90% same-state callable sequence. Those bases are already included
in total load and are not counted twice. Thresholds and baseline are configurable.
The raw profiles are normalised estimates, without purity/ploidy correction.

Outputs include `samples.csv`, `analysis_config.json`, `workflow_inputs.json`,
`analysis_status.csv`, per-sample calls/provenance/input snapshots under `calls/`,
and figures plus audit tables under `plots/`. PDF, PNG and SVG are the default
formats. Analysis input or threshold changes require a new output directory;
annotation updates reuse matching calls. Source arrays remain necessary when
rerunning analysis; cached plotting uses frozen snapshots.

## Replot without calling again

```bash
cnv-load-plot --cohort results --output-dir revised_plots --hide-footer
cnv-load-plot --cohort results --split-groups --output-dir classification_pngs
cnv-load-plot --cohort results --metadata edited_samples.csv --font 'DejaVu Sans'
```

`--split-groups` makes a PNG per classification without footer text. Edit a copy
of results/samples.csv to change `group_override`, `row_order` or `enabled`, then
pass it as `--metadata`. `--no-heatmap` and `--no-coverage` hide those tracks.
Full options are available through `--help`.

## SLURM

Activate the installed environment before submission. Set your cluster partition
with `--partition` if required; the template has no local queue or Python paths.

```bash
sbatch --partition YOUR_PARTITION examples/cnv-load.slurm \
  --samples samples.csv --reference reference.fa.fai --output-dir results
```

## Tests and repository scope

```bash
python -m unittest discover -v
```

Tests generate synthetic inputs in temporary directories. No patient profiles,
clinical metadata, reference genomes, generated figures or cohort caches are
included. `cnv_load.py` retains the lower-level single-sample API; the public
cohort commands above use sample CNV.npy profiles only. No licence has yet been
selected; see LICENSE_STATUS.md before distributing for reuse.
