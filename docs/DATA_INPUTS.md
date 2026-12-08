# Data inputs and what is included

This is a source-code submission. It includes aggregate inputs needed for the
self-contained biological figure renderer and selected descriptive plotting
tables. It does not include patient-level raw/processed tables, donor-level
predictions, fitted forests, or the large archive of fit checkpoints.

The original project retains those files. A README or manifest that names an
input is not the input itself. An independent reviewer needs access to the
appropriate inputs to repeat model fitting or annotation reconstruction.

## Original copy-number analysis

| Relative input | Meaning | Required fields / contract |
|---|---|---|
| `data/raw/pcawg_ecdna_master.csv` | Frozen PCAWG-derived predictor/outcome master | The exact original snapshot; `src/data.R` validates its schema and the configured cohort counts |
| `data/raw/survival_donor.tsv` | Original survival annotations used for consistency checks | The corresponding frozen donor-survival export |
| `data/raw/pcawg_donor_clinical.tsv` | Original clinical annotations used for consistency checks | The corresponding frozen clinical export |

`Rscript src/run_analysis.R --mode prepare` reads these files and writes derived
cohorts, a data dictionary, and QC tables. It does not replace raw files. The
expected raw cohort is 658 donors; the primary analysis contains 656 patients,
414 deaths, and 242 censored observations. The endpoint sensitivity cohort has
646 patients. These are validation targets for this particular frozen study,
not generic requirements for a new dataset.

The modeled columns are `id`, `time`, `event`, `age`, `sex`, `histology`, `raw_cn`,
and `log_cn`; IDs and raw annotations are not predictors. The dictionaries and
`src/data.R` explain the additional audit fields. Survival time retains its
source-reported units; no unverified unit conversion is applied.

For exact replay of a saved **original-study** forest, reconstruct transformed
predictors from the raw master using the frozen preprocessing code. The original
runner fits the freshly transformed in-memory cohort. A CSV round trip can round
`log_cn` by a few units in the last decimal places; a value exactly on a tree's
split threshold can then take a different branch. The independent validator
reconstructs those predictors without writing files. The extension instead fits
its frozen processed CSV tables directly, so its numerical rerun uses those exact
tables. See the audit report for the observed precision check.

## Biological extension

All paths in this section are relative to `extensions/biological_features_v1/`.

| Input group | Contents / purpose |
|---|---|
| `data/raw/base/` | Inherited cohort and master snapshots, including `analysis_cohort.csv` |
| `data/raw/gene/` | Frozen aggregate ecDNA records, gene annotations, and COSMIC v104 GRCh37 Cancer Gene Census |
| `data/raw/enhancer_inputs/` | FANTOM5 enhancer reference, feature manifest, and ecDNA BED snapshots |
| `data/processed/gene_features/` | Donor-level gene features and their dictionary |
| `data/processed/enhancer_donor_features.csv` | Donor-level enhancer counts, union lengths, and densities |
| `data/processed/analysis_cohort.csv` | Frozen 656-patient model-ready extension cohort |
| `data/processed/endpoint_sensitivity_cohort.csv` | Frozen 646-patient endpoint-exclusion cohort |
| `data/manifest.csv` | Relative paths and MD5 checksums for frozen data, configuration, protocol, and selected source files |

Genomic intervals use 0-based, half-open BED coordinates. An overlap requires at
least one shared base. Enhancer density divides the number of distinct overlapping
reference enhancers by donor-level ecDNA interval-union length in megabases.
Missing annotation is distinct from a measured zero. Details and the exact input
contracts are in the extension README, protocol, and script guide.

## Two different reproduction levels

1. **Raw-feature reconstruction:** requires all gene/enhancer snapshots and BED
   files. Rebuild annotations, assemble cohorts, validate them, then freeze a
   fresh manifest before fitting. This checks the path from genomic inputs to
   model-ready features.
2. **Numerical rerun from frozen cohorts:** requires the two processed extension
   cohorts and its raw/base `analysis_cohort.csv`. The helper
   `src/prepare_processed_only_audit.py` creates a separate root with an honest
   reduced manifest. This checks models, splits, selection, predictions and
   summaries from those frozen feature values; it does not reconstruct the
   missing genomic annotations.

These levels must not be described as interchangeable. The audit record specifies
which checks were completed and which original inputs were unavailable locally.

## Plotting inputs

`FIGURE_INPUTS.csv` lists the plotting dependency paths and whether each input is
included. The combined biological Figure 5 can be drawn from the packaged
aggregate tables. The original cohort/distribution panels require the original
patient-level cohort, which is intentionally not duplicated in this package.

## Local iCloud files

A filename and apparent size in Finder do not guarantee that its contents are
downloaded. The workspace-copy and validation helpers detect macOS iCloud
placeholders before attempting lengthy reads. Use Finder's download/keep-downloaded
control for the needed inputs and then retry. Do not replace a missing input with
an empty file or substitute a similar-looking dataset.

## Access and provenance

Use the original approved/local snapshots for this course project. Original
source terms, including any COSMIC access conditions, remain applicable. The
code package does not grant redistribution rights to the datasets. Do not treat
the historical absolute paths in provenance/audit scripts as new model inputs.
