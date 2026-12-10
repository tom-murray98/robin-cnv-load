e# ROBIN CNV Load

Calculate autosomal CNV Load and plot stacked genome tracks grouped by methylation
classification. Gains are blue, losses red, with optional copy-number heatmap comparison. Uses ROBIN output dir an input.

## Install

Requires Python 3.10 or newer. From the repository:

```bash
python -m pip install
```

## Run

```bash
cnv-load --samples /path/to/robin/sample_output \
  --reference /path/to/matching/reference.fa.fai \
  --output-dir results
```

The sample directory supplies `CNV.npy`, `CNV_dict.npy` (forbin width), classifier
score CSVs and `coverage_main.csv`. The reference must match the arrays' genome
build; FASTA, `.fai` and chromosome sizes files are accepted. Use trusted NumPy
inputs only, as ROBIN dictionaries require pickle loading.

For several samples, pass `--samples samples.csv`:

```csv
sample,cnv_path
sample_A,/path/to/sample_A
sample_B,/path/to/sample_B
```

Paths can also point directly to array files. Relative paths are resolved against
the CSV directory. Optional `bin_width` or `metadata_path` columns override the
sibling metadata. For differential profiles add `--profile CNV3`; the default is
`--profile CNV` (linear). Directory inputs select the corresponding `.npy` file;
explicit array paths must agree with the selected profile.

## Classification and coverage

Classification defaults to a majority vote across the highest-scoring class from
each available crossNN, PanNanoDX, Sturgeon and random forest caller, using its
most complete/latest prediction. Class names are harmonised. More than half of
valid callers must agree; otherwise the label is `No majority`. A lone caller is
labelled `Single classifier`; absent results are `Unclassified`.

Coverage is the chromosome-length-weighted mean autosomal depth from
`coverage_main.csv`; missing/invalid summaries show N/A. Optional overrides:

- `--classifications labels.csv`: columns `sample,classification`.
- `--coverage depths.csv`: columns `sample,coverage_x` (depth in ×).

Missing/blank overrides use the automatic values. Templates are in `examples/`.

<details>
<summary>Calculation and outputs</summary>

The baseline is each sample's median across chromosomes 1–22, before masking.
CNV uses finite, nonnegative bins and requires a positive median. CNV3 uses all
finite differences, including negatives; its median may be zero or negative.
Use `--baseline NUMBER` only to override the median explicitly.

CNV calling segments `log2(copy number / sample median)`; default gain/loss
thresholds are +0.3/−0.3 in log2 units (`--gain-threshold`, `--loss-threshold`).
CNV3 calling segments `difference − sample median`, with no offset or logarithm.
Its separate thresholds default to +0.5/−0.5 in differential units
(`--difference-gain-threshold`, `--difference-loss-threshold`). These are starting
settings requiring dataset-specific calibration, not equivalents of log2 cutoffs.
Both modes use segmentation penalty 10; this also needs calibration to signal scale. CNV Load is the
percentage of callable autosomal bases gained or lost. Whole-chromosome labels
require ≥90% reference coverage and ≥90% same-state calls, without double counting.
Median centring measures relative changes and cannot establish absolute ploidy.

Use `--mask-bed centromeres.bed` for a matching exclusion mask; none is assumed.
Figures and audit tables are in `results/plots/`; calls, resolved baselines and
provenance are in `results/calls/`. Heatmaps show the raw linear CNV.npy profile,
including when calls use CNV3. New profiles or analysis settings require a new
output directory. Run `cnv-load --help` for all options.

</details>
