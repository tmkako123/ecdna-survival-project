# Project source code for submission

**Project:** Random survival forests, hyperparameter effects, and ecDNA-associated survival prediction  
**Student:** Yike Chen  
**Course:** CMPB 5002 — Data Structures and Algorithms  
**Source review and packaging:** December 7–8, 2026

This folder contains the code used for the original copy-number study, the later
oncogene/enhancer extension, and the final report's scientific figures. It also
contains tests, configuration, reproducibility instructions,
and the audit record. The original project files and completed analyses remain in
the parent project; this is a separately organized submission copy.

The two scientific analyses are distinct. The original study compares clinical
predictors with clinical predictors plus maximum ecDNA copy number and includes
controlled simulations. The extension compares five feature sets, adding oncogene
count and enhancer density. Their model comparisons are paired within each study.
They use different tree counts and should not be treated as one pooled experiment.

## Start here

- [Audit report](docs/AUDIT_REPORT.md): checks performed, fixes made, and limits of verification.
- [Running instructions](docs/REPRODUCING.md): complete commands and safe working-directory setup.
- [Software dependencies](docs/DEPENDENCIES.md): R/Python requirements and tested versions.
- [Data input contract](docs/DATA_INPUTS.md): required files, missing-data conventions, and what is not distributed.
- [Core script and function guide](docs/CORE_SCRIPT_GUIDE.md): detailed original-study APIs and workflow.
- [Extension script guide](extensions/biological_features_v1/docs/SCRIPT_GUIDE.md): annotation construction, model runs, and validation.
- [Figure plotting guide](docs/FIGURE_PLOTTING_GUIDE.md): final versus earlier figure versions and build order.

**The source package is not a dataset release.** It includes selected aggregate
plotting tables, but no patient-level cohorts, predictions, large model archives,
or raw genomic reference datasets. Model fitting requires the existing project
inputs. The biological report figure can be recreated directly from the aggregate
tables included here. Other figure dependencies are listed in
[FIGURE_INPUTS.csv](docs/FIGURE_INPUTS.csv).

## Folder map

```text
project_src_for_submit/
├── README.md                         This guide and complete script inventory
├── PACKAGE_MANIFEST.csv              SHA-256 inventory of the delivered files
├── SOURCE_PROVENANCE.csv             Original/corrected/new source classification
├── RSF_ecDNA.Rproj                    RStudio project settings
├── config/                           Original study's numerical configuration
├── src/                              Original study's analysis modules
│   └── postprocessing/               Completed-run summaries and figure renderers
├── tests/                            Original data/metric/model/simulation tests
├── validation/                       Additional independent audit checks
├── scripts/                          Package setup and source/environment checks
├── extensions/biological_features_v1/
│   ├── config/                       Five-model and annotation specifications
│   ├── src/                          Feature builders, validators, and model workflow
│   ├── docs/                         Protocol, interpretation, and script documentation
│   ├── references/                   Citations and historical cohort-preparation context
│   └── provenance/                   Original version of the corrected manifest script
├── figure_plotting/latex/figure_code/  Latest report figure code and aggregate inputs
├── results/                          Selected aggregate plotting inputs only
├── docs/                             Data/software/run/audit documentation
├── audit/                            Concise check outputs and environment records
├── provenance/                       Historical input hashes and original postprocessor
└── requirements-visuals.txt           Python figure-export validation dependencies
```

There is no duplicate historical model archive in this package. The original
project retains its raw data, processed cohorts, checkpoints, source snapshots,
final report PDF, and Overleaf sources. Report plotting code is organized under
`figure_plotting/latex/figure_code/`; this package does not need the report's LaTeX
text to execute the analysis code. The optional slide-deck source folder has been
removed from this submission package.

## What the analyses do

### Original copy-number study

The input master has 658 patients. The preprocessing rules produce 656 primary
patients (414 deaths and 242 censored observations) and a separate 646-patient
endpoint-exclusion cohort. The model predicts survival using age, sex, and cancer
histology, with or without `log2(1 + maximum ecDNA copy number)`.

The parameter grid has 18 settings per feature set: terminal-node size 5/20/60,
candidate predictors per split 1/2/all, and candidate split points 1/10. Five
outer folds estimate performance; three inner folds select parameters. Training
partitions alone define censoring weights, evaluation horizons, and tuning
decisions. Both feature sets use the same patient partitions. The independent
tree-count pilot selected 100 trees for this study.

The simulation component retains observed covariates and generates new outcomes
under null, smooth, and context-specific copy-number mechanisms. There are 20
outcome realizations per mechanism. It records known-curve error, concordance,
integrated Brier score, and fit time. The full scientific run contains 1,690 fits;
the endpoint sensitivity adds 550. Pilot and engineering-test fits are separate.

### Biological extension

The extension constructs outcome-blind annotations, then fits these five models:

| Model | Predictors |
|---|---|
| M1 | Age, sex, histology |
| M2 | M1 + log copy number |
| M3 | M2 + log distinct COSMIC oncogene count |
| M4 | M2 + log FANTOM5 enhancer density |
| M5 | M2 + both biological features |

Each added feature uses `log2(1 + value)`. Enhancer density is the number of unique
reference enhancers overlapping donor-level ecDNA union intervals, divided by
union length in megabases. Missing annotation and an observed zero are treated
differently. ecDNA-negative patients retain the study's structural-zero convention.

The extension uses 500 trees, the same 18-setting form of parameter grid, five
outer and three inner folds, three primary repeats, and one endpoint-exclusion
run. Each production run fits 1,375 forests; all four fit 5,500. The repeated runs
reuse patients and describe partition/randomness sensitivity. They are not four
independent external cohorts.

### Reading the reported metrics

C-index evaluates survival ranking; higher is better. Integrated Brier score
(IBS) evaluates survival-probability error; lower is better. Both use the explicitly
documented censoring/horizon conventions. The apparent-training minus test C-index
gap is an optimism diagnostic. Simulation error is evaluated against known
generating survival curves. Raw risk scores from independently fitted folds are
not concatenated into a pooled C-index.

## Quick checks without the datasets

From this folder:

```bash
python3 scripts/check_sources.py --verify-manifest
Rscript scripts/check_environment.R
Rscript validation/run_algorithm_unit_tests.R
python3 validation/test_package_helpers.py
python3 validation/test_manifest_checker.py
python3 extensions/biological_features_v1/src/test_enhancer_features.py
python3 extensions/biological_features_v1/src/test_freeze_manifest.py
python3 extensions/biological_features_v1/src/test_gene_sum_reproducibility.py
Rscript figure_plotting/latex/figure_code/render_biological_figures.R figure_plotting/latex
```

The first command checks syntax and the delivered file checksums. The interval
tests check actual overlap edge cases; the manifest tests check protection against
refreezing started runs. These checks do not replace model tests with real inputs.
Figure rendering creates new outputs, so run the checksum verification before
editing or regenerating packaged files.

For the full model commands, use [REPRODUCING.md](docs/REPRODUCING.md). It describes
both a full-input workspace and a smaller numerical rerun from frozen processed
cohorts. It also explains why a newly generated manifest is required for a new run
using the corrected manifest-protection script.

## Complete script inventory

Paths below are relative to this submission folder. A **module** is sourced by a
runner; executing a module alone does not perform the full analysis. A
**historical/provenance** script documents how an input originated and is not
automatically part of the current modeling workflow.

### Original study: configuration and analysis

| Script | What it does | Main inputs and outputs |
|---|---|---|
| `config/analysis_config.R` | Defines the frozen study settings: data paths, expected counts, model features, grid, CV, censoring limits, pilot and simulation settings. | Returns `project_config()`; no analysis is run by sourcing it. |
| `src/run_analysis.R` | Main command-line/RStudio entry point. Prepares data, runs tests, and dispatches prepare/test/smoke/pilot/real/simulate/full/sensitivity modes. | Raw inputs + configuration → isolated `results/<run_id>/`, figures, QC and environment records. |
| `src/core.R` | Implements deterministic folds, parameter grids, forest fitting/prediction, checkpoints and run signatures. Restricts prediction inputs to declared predictors. | Training/test tables and parameters → fitted forest bundles, predictions, provenance. |
| `src/data.R` | Validates source fields, builds the primary and sensitivity cohorts, cross-checks source annotations and records exclusions. | Three raw clinical/master files → processed cohorts, dictionary, `results/data_qc/`. |
| `src/metrics.R` | Implements training-derived censoring survival, supported horizons, Uno-style concordance, IPCW Brier score, integration and known-curve oracle error. | Outcomes/predictions or known survival curves → metrics and support diagnostics. |
| `src/simulation.R` | Defines synthetic risk mechanisms, calibrated censoring, reproducible outcome generation and known survival curves. | Observed covariates + prespecified coefficients/seeds → simulation specification and synthetic outcomes. |
| `src/workflows.R` | Coordinates paired nested validation, within-histology evaluation, the full simulation grid and the tree-count pilot. Selects parameters using only inner folds and saves predictions/checkpoints. | Cohorts, configuration and modules → per-fit scores, splits, selected models, simulation and pilot results. |
| `src/summarize.R` | Aggregates scores, computes paired simulation contrasts/Holm adjustment, produces standard figures and the empirical accuracy/runtime frontier. | Completed workflow tables → summaries, contrast tables, plots and plot-source tables. |
| `src/record_imports.R` | Historical, explicitly invoked import audit comparing the copied raw files with their original source locations. | Original author-machine paths + imported copies → source manifest. Not needed for routine reruns. |
| `src/postprocessing/summarize_completed_runs.R` | Checks completed original runs, summarizes feature addition, endpoint sensitivity, common-horizon comparisons and simulation contrasts; reconstructs synthetic endpoints from exact raw-derived predictors. | `full_v1`, `sensitivity_v1`, raw master and frozen preprocessing/simulation source → `results/combined_review/`, associated figures and supplemental endpoints. |

For arguments, important function contracts, exact output names and validation
conventions, see [CORE_SCRIPT_GUIDE.md](docs/CORE_SCRIPT_GUIDE.md).

### Original study: tests and independent validation

| Script | What it checks |
|---|---|
| `tests/test_data.R` | Cohort sizes, exclusions, source consistency, transformation and input-error cases. |
| `tests/test_metrics.R` | Hand-checkable concordance/Brier cases, censoring, time support and metric edge cases. |
| `tests/test_simulation.R` | Synthetic-outcome reproducibility, calibrated censoring, mechanism definitions and random-number behavior. |
| `tests/test_core.R` | Fold design, parameter grid, small forest integration, survival predictions and independence from held-out IDs/outcomes. |
| `tests/test_summarize.R` | Correct aggregation, planned simulation contrasts, incomplete-run handling and summary behavior. |
| `validation/validate_saved_core_results.R` | Additional read-only audit of saved forests and simulation records, including independently calculated metrics and prediction-isolation checks. Fails early when required files are cloud-only. |
| `validation/run_algorithm_unit_tests.R` | Runs the existing metric, simulation and summary unit-test suites with synthetic fixtures, without patient datasets or production fits. |
| `validation/test_endpoint_reconstruction.R` | Regression-checks that supplemental synthetic endpoint exports use exact raw-derived covariates and are unaffected by rounding/perturbation of a temporary processed predictor. Requires the corresponding completed core run. |
| `provenance/original_postprocessing/summarize_completed_runs.R` | Unmodified historical postprocessor retained for comparison. The active script fixes endpoint-export precision; use the active version for new postprocessing. |

Run the original test suites through `Rscript src/run_analysis.R --mode test` in
a workspace with the three raw files. See the validator's header and the core
guide for saved-run options.

### Biological extension: configuration and annotation

| Script | What it does | Main inputs and outputs |
|---|---|---|
| `extensions/biological_features_v1/config/analysis_config.R` | Preserves the underlying evaluation/grid settings used by the extension. | Returns base configuration. |
| `extensions/biological_features_v1/config/extension_config.R` | Defines M1–M5, three repeat seeds, 500 trees, comparison pairs and model labels. | Base configuration → extension specification. |
| `extensions/biological_features_v1/src/build_gene_features.py` | Parses ecDNA gene annotations; separates missing from empty lists; counts distinct exact-symbol COSMIC oncogenes; records audit features. | Frozen gene/cohort/CGC snapshots → donor gene features, feature dictionary and provenance. |
| `extensions/biological_features_v1/src/build_enhancer_features.py` | Unions ecDNA BED intervals, intersects FANTOM5 reference enhancers, and calculates distinct counts, lengths and densities. | Snapshot BED/reference/feature manifests → donor features, overlap/union tables and QC. |
| `extensions/biological_features_v1/src/assemble_cohort.R` | Joins the outcome-blind annotations to the inherited cohort, checks completeness and transforms predictors. | Base cohort + gene/enhancer tables → primary/sensitivity model-ready cohorts. |
| `extensions/biological_features_v1/src/validate_gene_features.R` | Independently reconstructs gene-count expectations and checks modeled transformations and completeness. | Gene raw/derived inputs → pass/fail checks and validation records. |
| `extensions/biological_features_v1/src/validate_enhancer_features.R` | Independently verifies interval unions/overlaps and feature values with R/data.table. | BED/reference/derived inputs → annotation comparison and validation records. |
| `extensions/biological_features_v1/src/test_enhancer_features.py` | Tests half-open overlap boundaries, touching/overlapping intervals, unioning and duplicate-enhancer behavior with small examples. | In-memory/small temporary fixtures → unit-test results; no patient data. |
| `extensions/biological_features_v1/src/freeze_manifest.R` | Records checksums for actual raw/derived/configuration/protocol/source files and refuses refreezing after any run starts. | New extension root → `data/manifest.csv`. The safety guard was corrected during this audit. |
| `extensions/biological_features_v1/src/test_freeze_manifest.py` | Regression-tests the freezer's behavior before runs and after smoke/primary/sensitivity runs start. | Temporary fixtures → protection-test results. |
| `extensions/biological_features_v1/src/test_gene_sum_reproducibility.py` | Verifies that auxiliary gene copy-number sums are stable across Python hash seeds after sorting gene identifiers and using accurate summation. | Synthetic fixture → reproducibility checks; no patient data. |

`config/enhancer_feature_definitions.json` is a specification file rather than
executable code. It documents coordinate, overlap, denominator, zero and missing
value conventions. The extension [script guide](extensions/biological_features_v1/docs/SCRIPT_GUIDE.md)
describes command arguments and exact file schemas.

### Biological extension: fitting, checking and summarizing

| Script | What it does | Main inputs and outputs |
|---|---|---|
| `extensions/biological_features_v1/src/run_expansion.R` | Runs a specified primary/sensitivity/smoke repeat, checks the manifest and run identity, and records model-family selection. | Frozen processed cohort/configuration → mode/repeat-specific fits, folds, scores and completion marker. |
| `extensions/biological_features_v1/src/vendor/core.R` | Frozen copy of shared forest/fold/checkpoint functions used for this extension. | Same function role as core study; retained separately for exact source identity. |
| `extensions/biological_features_v1/src/vendor/metrics.R` | Frozen shared survival-metric implementation. | Training/test outcomes and predictions → evaluation metrics. |
| `extensions/biological_features_v1/src/vendor/workflows.R` | Frozen shared nested-validation workflow. | Extension feature sets and cohort → inner/outer model results. |
| `extensions/biological_features_v1/src/validate_expansion.R` | Checks manifests, feature sets, cohort transforms and fold separation; `--results` also reloads selected forests and tests prediction/metric reproduction. | Complete extension inputs/results → optional validation CSV. Does not fit new forests. |
| `extensions/biological_features_v1/src/validate_result_integrity.R` | Independently checks all production fit records, selected scores, common-horizon evaluations and final summary arithmetic. | Four complete production runs + summaries → detailed consistency report. |
| `extensions/biological_features_v1/src/summarize_expansion.R` | Requires all production completion markers; computes repeat/model summaries, paired changes, tuning/family frequencies and within-cancer performance. | Completed primary repeats 1–3 and sensitivity repeat 1 → `results/summary/`. |
| `extensions/biological_features_v1/src/describe_annotation_relationships.R` | Describes annotation prevalence and relationships without using survival outcomes for feature selection. | Frozen annotations/cohort → descriptive tables. |
| `extensions/biological_features_v1/src/render_expansion_figures.R` | Produces the original extension figure set from finalized summaries. | Summary/descriptive tables → extension PDF/PNG figures and plotted source data. |
| `extensions/biological_features_v1/src/validate_figure_exports.py` | Checks exported extension PDFs/PNGs and source-table arithmetic. | Exported plots/source tables → validation results. |
| `extensions/biological_features_v1/src/prepare_processed_only_audit.py` | Builds a new honest numerical-rerun root from three frozen cohort tables and the packaged modeling code; checks copied values/checksums and freezes actual files. | Existing extension + new destination → separate audit root. Does not reconstruct genomic features. |

### Extension: exploratory audits and historical provenance

| Script | Scope |
|---|---|
| `extensions/biological_features_v1/src/audit_next_feature_resources.py` | Inventories locally available candidate resources and clinical coverage for possible later work. Its author-machine source paths are historical; it does not add those variables to M1–M5. |
| `extensions/biological_features_v1/src/audit_gene_symbol_renames.py` | Checks selected symbol-renaming evidence against available gene annotation. This is an annotation audit, not automatic synonym replacement in the frozen features. |
| `extensions/biological_features_v1/references/cohort_provenance/course_data_preparation.R` | Historical context for the inherited course/PCAWG cohort. Not called by current runners. |
| `extensions/biological_features_v1/references/cohort_provenance/filter_by_10_percent.R` | Historical prevalence-based histology-selection step. Retained to explain source cohort selection. |
| `extensions/biological_features_v1/provenance/frozen_source/freeze_manifest.R` | Unmodified historical freezer, preserved to explain old run hashes. Use only when examining the original frozen provenance; the active packaged freezer has the safety correction. |
| `extensions/biological_features_v1/provenance/frozen_source/build_gene_features.py` | Historical gene builder retained to explain original hashes and auxiliary sum rounding. The active builder makes those audit-only sums deterministic; modeled oncogene counts are unchanged. |

These scripts can contain historical absolute paths. Their presence does not mean
that the analysis fetches or uses those resources at runtime. Main model runners
and the report biological renderer use project-relative inputs.

### Report figures and earlier figure sets

| Script | Figure role / output |
|---|---|
| `src/postprocessing/render_publication_figures.R` | Original publication-style Figures 1–4 and S1–S3. Reads completed original-study tables/cohorts; validates plot-source values. |
| `src/postprocessing/render_presentation_figures.R` | Earlier 12-figure landscape result collection. Kept for reproduction of the original scientific figures. |
| `src/postprocessing/validate_figure_exports.py` | Checks that the preceding landscape figure exports have correct dimensions, resolution, file counts and numeric consistency. |
| `figure_plotting/latex/figure_code/style_publication.R` | Shared colors, fonts, panel tags, light axes and plotting helpers for report biological figures. |
| `figure_plotting/latex/figure_code/render_biological_figures.R` | Self-contained driver: reads packaged aggregate tables, validates them, sources component plots and exports combined Figure 5 plus separate reference Figures 5/6. |
| `figure_plotting/latex/figure_code/redesign_figure5.R` | Defines paired overall C-index/IBS comparisons, three repeat rows and shaded mean rows. Sourced by the driver. |
| `figure_plotting/latex/figure_code/redesign_figure6.R` | Defines within-cancer comparisons, medulloblastoma runs and the endpoint-exclusion table. Sourced by the driver. |
| `figure_plotting/latex/figure_code/redesign_figure5_combined.R` | Combines the preceding component plots into the latest report's Figure 5. This is the December 7 report layout. |
| `figure_plotting/latex/figure_code/render_supplementary_figure.R` | Combines the original tree-count, sensitivity-tuning and within-cancer panels into the latest supplementary Figure S1. Requires full-project plotting inputs. |
| `figure_plotting/latex/figure_code/validate_exports.py` | Checks all current biological report exports, including the combined figure, and refreshes export-validation metadata. |

The final report uses Figures 1–4 from the publication renderer, combined Figure 5,
and combined supplementary Figure S1. Separate biological Figures 5 and 6 remain
reference outputs; they are not extra final-report figure numbers.

### Packaging and reproducibility helpers

| Script | Purpose |
|---|---|
| `scripts/check_environment.R` | Read-only R dependency/version check; never installs packages. |
| `scripts/check_sources.py` | Parses every R/Python file without executing analyses; optionally verifies the distribution manifest. |
| `scripts/prepare_workspace.py` | Copies the code plus locally available original inputs into a NEW external workspace; refuses overwrite and detects cloud-only inputs. |
| `validation/test_package_helpers.py` | Tests dry-run behavior, refusal to overwrite/use the original project, missing inputs, and source-preserving copies with temporary fixtures. |
| `validation/test_manifest_checker.py` | Tests valid, empty, incomplete, duplicated, changed and unsafe-path package manifests, plus virtual-environment exclusion. |

Additional package-helper tests, when present under `validation/`, use temporary
fixtures and never access patient data. The final file manifest is the complete
inventory of the delivered version, including audit records and documentation.

## Outputs, randomness and resuming

Each original-study run stores its resolved configuration, package versions,
input/code hashes, actual source snapshot, fold assignments, checkpoints and
completion state. The extension stores equivalent metadata within each
mode/repeat directory. Keep these together when transferring a completed run.

The fixed seeds define the reported folds and forest randomness. Exact results
also depend on the saved software environment and inputs. Different seeds, model
versions or input definitions constitute a different run. Do not overwrite the
historical outputs or alter their signatures to force reuse.

Unit tests, smoke runs, full scientific runs and raw-feature reconstruction answer
different questions. The audit report lists them separately. Passing tests provide
evidence for the checked behavior; they cannot prove the absence of every possible
software or scientific error.

## Documentation and assistance

The original protocol, result notes, interpretation guide, references, and AI-tool
records are preserved in `docs/` and the extension documentation. Historical
README/status files describe the runs at the time they were written. This README,
the audit report and `SOURCE_PROVENANCE.csv` describe the packaged version and its
changes. The analysis/report figures and code have received ChatGPT/Codex and
Claude assistance as documented in those records.

This package supplies code availability and implementation documentation alongside
the separate final report. It does not replace the report or the oral presentation.
