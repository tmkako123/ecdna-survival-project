# Original copy-number study: script and function guide

This guide covers the original clinical-versus-copy-number analysis, its simulations, and the automated tests. The biological-feature extension has its own code and protocol under `extensions/biological_features_v1/`. The two studies use different tree counts and must not be mixed when reporting results.

## Entry point and execution order

`src/run_analysis.R` is the command-line entry point. Run it from a fresh external analysis workspace created using the main submission README, after restoring the raw inputs. Do not fit models directly inside the submission package: its small aggregate result snapshots are for figure reproduction and are not resumable fitted runs. The workspace-preparation helper omits pre-existing result directories by default, allowing the canonical run IDs below to be used safely. The runner derives the project root from its own path; `--root PATH` overrides that location. Paths with spaces must be quoted.

```sh
Rscript src/run_analysis.R --mode prepare
Rscript src/run_analysis.R --mode test
Rscript src/run_analysis.R --mode smoke --run-id smoke_new
Rscript src/run_analysis.R --mode pilot --run-id pilot_verified
Rscript src/run_analysis.R --mode full --run-id full_v1 --pilot-run-id pilot_verified
Rscript src/run_analysis.R --mode sensitivity --run-id sensitivity_v1 --pilot-run-id pilot_verified
```

These commands write processed data, QC tables, logs, figures and run-specific outputs inside that project copy. They never edit raw source data. `test` also regenerates the deterministic processed cohort and performs a small forest fit; it is not a read-only command. Merely sourcing `src/run_analysis.R` executes its `main()` function, which defaults to preparation if no command-line arguments are supplied. To inspect functions without running preparation, source the individual modules instead.

| Mode | Work performed | Required prior output |
|---|---|---|
| `prepare` | Validate the three raw snapshots, compare provenance, create the primary/sensitivity cohorts and QC tables. | Raw snapshots only. |
| `test` | Preparation, then all five test suites. | Raw snapshots and R packages. |
| `smoke` | Tests plus reduced nested CV and simulations: 30 trees, two outer/two inner folds, two settings, one realization per mechanism. There are 29 workflow fits. | No pilot needed. These results are engineering checks. |
| `pilot` | Tests plus nine synthetic-outcome fits: three tree counts by three seeds. Select the smallest tree count meeting the survival-curve RMSE tolerance. | No previous pilot needed. |
| `real` | Tests and the primary five-by-three nested CV; 550 forest fits. | A compatible pilot. |
| `simulate` | Tests and all 1,140 simulation fits. | A compatible pilot. |
| `full` | Tests, primary nested CV and all simulations; 1,690 forest fits. | A compatible pilot. |
| `sensitivity` | Tests and 550 nested-CV fits after removing the ten endpoint-discordant patients. | A compatible pilot. |

The original production IDs were `pilot_verified`, `full_v1` and `sensitivity_v1`. Use those IDs only in a fresh workspace with no previous runs, or resume an exactly matching existing run. If changing code/settings inside a workspace with previous outputs, use new IDs; the original postprocessing scripts expect the canonical names, so a separate fresh workspace is simpler for full reproduction. A run signature contains configuration, cohort IDs, raw-data hashes, all core/config/test hashes and package/R versions. Reusing an ID with changed material raises an error. Do not delete or edit the signature to bypass that check.

## Configuration

`config/analysis_config.R` defines `project_config()`. It specifies the relative raw-data paths, expected cohort counts, seed, predictors, hyperparameter grid, evaluation-horizon rule, simulation design, pilot settings and whether outer models are retained.

The initial `forest$ntree = 500` is the configuration default used before pilot selection. Production modes replace it with the compatible pilot recommendation. The original pilot selected **100 trees**; the later biological extension explicitly fixes **500 trees**. The original grid varies nodesize 5/20/60, mtry 1/2/all predictors, and nsplit 1/10. Both feature sets therefore have 18 settings, although “all” is three predictors for the clinical model and four for the copy-number model.

## Modules and important functions

### `src/data.R`: deterministic cohort preparation

Input: `data/raw/pcawg_ecdna_master.csv`, `survival_donor.tsv`, and `pcawg_donor_clinical.tsv`. Output: `data/processed/analysis_cohort.csv`, `endpoint_sensitivity_cohort.csv`, `data_dictionary.csv`, and `results/data_qc/` tables.

- `.data_required_columns()`, `.data_valid_ids()`, `.data_numeric()` validate fields, unique nonempty IDs and numeric conversion. Malformed values raise errors instead of being silently repaired.
- `.data_same_numeric()` and `.data_same_character()` compare source fields while handling missing values explicitly; `.data_map_event()` maps alive/deceased to 0/1.
- `.data_transform_master()` records exclusions and endpoint disagreements, builds factors and `log2(1 + CN)`, and creates both cohorts. The frozen master has 658 donors. Excluding one missing age and one zero-time death leaves 656 patients, including 414 deaths. Removing ten conflicting endpoint annotations gives the 646-patient sensitivity cohort with 404 deaths.
- `.data_compare_provenance()` matches donor IDs to the original clinical/survival snapshots and checks shared fields.
- `prepare_cohort()` combines these checks, verifies the prespecified cohort counts, then writes derived data and QC records. No input is imputed; IDs, raw CN and QC flags are not model predictors.

The raw master is a pre-existing selected cohort. Preparation verifies consistency with that input; it does not independently establish the correctness of all upstream ecDNA calls. Time is retained in source-reported units because the original time-unit dictionary was not independently verified.

The original modeling runner uses this raw-derived cohort in memory. The processed CSV is a convenient table, not a lossless binary checkpoint: ordinary CSV output rounds some derived `log_cn` values at the final decimal places. Exact saved-forest replay must rebuild `log_cn` from the original raw master using the frozen preparation code. Very small differences at a tree's split threshold can change routing; rounding the replay tolerance is not a substitute for restoring the correct input. The added saved-result validator and corrected synthetic-endpoint exporter follow this rule.

### `src/core.R`: infrastructure, splits and RSF fitting

- `write_csv()` creates the destination directory and writes a table.
- `check_environment()` requires `randomForestSRC`, `survival`, `jsonlite` and `ggplot2` and returns their versions with the R version. It does not install packages.
- `make_folds()` creates reproducible balanced folds stratified by histology and event status. It verifies events exist in each training/test partition.
- `simulation_split()` creates the fixed 70/30 split using histology and CN positivity only; survival outcomes do not choose the split.
- `parameter_grid()` constructs the full 18-setting grid or the two-setting smoke grid.
- `fit_rsf()` passes only the declared predictors and survival outcomes to `randomForestSRC::rfsrc()`. It specifies tree count, mtry, nodesize, nsplit, log-rank splitting, 0.632 sampling without replacement and the seed. It checks that the fitted model retained every training row. The returned object contains the forest, predictor names, elapsed fitting seconds and seed.
- `step_survival()` evaluates the forest's stepwise survival curves on the requested time grid, with survival one before the first forest event time.
- `predict_rsf()` supplies predictor columns only, aligns survival curves, and checks finite risk scores and valid nonincreasing probabilities. Patient IDs and held-out outcomes are never passed to prediction.
- `measure_fit()` combines prediction and the metric functions.
- `checkpoint()` saves a completed result through a temporary file and reuses an existing checkpoint. Run-level signatures, rather than this low-level helper, protect against incompatible reuse.
- `analysis_source_files()` lists the core R modules, test modules and configuration included in run hashing. `initialize_run()` validates the run ID, checks the signature, saves source snapshots and writes environment/provenance records.

### `src/metrics.R`: censoring-aware evaluation

- `validate_survival_outcomes()` checks positive finite follow-up and binary event indicators.
- `censoring_km()` estimates the censoring survival function from training patients only. `eval_censoring()` evaluates its right-continuous value or left limit.
- `make_eval_grid()` starts from the training-event 80th percentile and shortens the horizon if training censoring survival would fall below 0.10. Fifty evenly spaced points cover zero through that horizon.
- `validate_prediction_grid()` checks dimensions, probabilities and nonincreasing survival. `trapezoid_integral()` performs the numerical integration.
- `brier_curve_ipcw()` calculates squared survival errors with training-derived inverse-censoring weights. Patients censored before the evaluation time contribute zero to the numerator, while the denominator remains the full test-set size.
- `evaluate_predictions()` returns truncated Uno-style C-index, normalized integrated Brier score, comparable-pair counts, weighted-pair denominator, support details and a status. Earlier observed deaths are compared only with strictly later observations. Risk differences within `1e-8` get half credit; tied observed times are excluded. Event weights use `1/G(T-)^2` for concordance and `1/G(T-)` for Brier error. Subjects observed past time t use `1/G(t)` for Brier error.
- `oracle_survival_error()` integrates the squared difference between predicted and known synthetic survival curves, normalized by the evaluation interval.

Undefined concordance is returned as `NA` with a reason, not filled with a favorable score. The metric's tie conventions are explicitly part of the analysis and need not exactly match every external library. Pooled marginal censoring weights assume adequate independent/noninformative censoring; nested CV does not validate that assumption.

### `src/simulation.R`: controlled synthetic outcomes

- `.sim_with_seed()` temporarily sets the RNG seed and restores the previous RNG state.
- `.sim_covariates()` validates the fixed covariate population; `.sim_linear_predictor()` defines the assumed clinical, smooth-CN or histology-specific-CN log-hazard.
- `.sim_weibull_time()` inverts the specified Weibull survival function to generate event times.
- `build_simulation_spec()` freezes covariate scaling, artificial coefficients and three independently calibrated exponential-censoring rates. Actual patient survival outcomes never choose these quantities. Calibration uses a separate Monte Carlo sample and a target censoring rate of 37%.
- `true_survival()` evaluates the known conditional survival curves.
- `simulate_survival()` uses paired latent uniform draws across the three mechanisms for a given replicate, combines event/censoring times into observed outcomes, and retains truth columns for auditing. Those truth columns are excluded from forest predictors.

There are three mechanisms and twenty independent outcome realizations per mechanism. The null mechanism omits a direct CN term; correlated CN can still help a finite forest approximate clinical risk. Synthetic effects are assumptions for an algorithm experiment, not estimated clinical hazard ratios.

### `src/workflows.R`: the analysis loops

- `run_nested_cv()` uses the same outer and inner partitions for the clinical and clinical-plus-CN models. Each setting is assessed on three inner folds. Mean inner C selects the setting; exact ties favor larger nodes, then smaller mtry and nsplit. Each selected model is fitted on outer-training patients and evaluated on outer-test patients. It saves all tuning scores, selected parameters, outer metrics, models and predictions.
- The same function also records apparent training C minus test C as an optimism diagnostic, histology-specific metrics, and a secondary common-horizon comparison. The common horizon is the minimum supported overall/histology training horizon within that fold. No subgroup forest is refitted. Raw mortality scores from different fitted forests are not pooled into a global C-index.
- `run_simulation_grid()` fits all 18 full-model settings plus one prespecified clinical reference per mechanism/realization. Its comparison reference is fixed, not chosen from test performance. It saves metrics, fit time, oracle error, the simulation specification and realized outcome diagnostics.
- `run_tree_pilot()` compares 100/500/1,000 trees over three seeds under one synthetic mechanism. Mean prediction RMSE relative to the 1,000-tree forest selects the smallest acceptable tree count. Its runtime budget is an extrapolation of forest-fitting time only.

### `src/summarize.R`: summaries and original diagnostic plots

- `.summary_group()` records descriptive means/ranges plus the number of valid values.
- `.summary_pareto()` identifies observed nondominated runtime/error settings.
- `.summary_simulation_contrasts()` requires the full 18-setting grid for every available mechanism/realization. It averages over other settings within each realization to form five prespecified contrasts per mechanism, then calculates unadjusted Monte Carlo t intervals and a 15-test Holm adjustment. Smoke/incomplete grids are explicitly skipped. Fewer than three usable realizations or zero variance do not produce a t-test p-value.
- `summarize_run()` joins clinical/CN outer results by fold identity, checks equal paired horizons, writes descriptive added-value tables and produces three diagnostic figures. It does not perform ordinary significance tests on overlapping CV folds.

The main runner calls summarization after completing the requested workflow. For standalone use, restore complete result tables first. Run IDs separate scientific production results from smoke outputs.

### `src/postprocessing/summarize_completed_runs.R`: production comparison tables

`summarize_completed_runs()` requires completed `full_v1` and `sensitivity_v1` runs. It checks result-grid completeness, checkpoint counts, prediction IDs/outcomes and common horizons; the original integrity inventory contains 153 checks. It writes `results/combined_review/` and four figures under `figures/combined_review/`.

The script calculates paired model differences, descriptive held-out performance, within-cancer versus pooled concordance, selected-setting frequencies, fitting-time totals and matched synthetic-model changes. `review_groups()` supplies grouped summaries; `review_mc()` supplies descriptive Monte Carlo intervals for independent outcome realizations. These intervals do not represent patient-population uncertainty.

It also reconstructs all sixty synthetic endpoint realizations using the saved raw-derived covariates, generator, specification and seeds and writes `data/simulated/full_v1/simulated_endpoints_long.csv.gz`. The submission version corrects the historical exporter, which read covariates back from the rounded processed CSV. That difference did not change fitted model results or event indicators in this audit, but prevented bit-exact in-memory reconstruction. The corrected exporter needs the raw master, saved run signature and frozen preparation script as well as the archived outputs. It never refits a model or overwrites original forest checkpoints. It does refresh its own combined-review tables, plots and endpoint export, whose final decimal CSV representation still has normal export rounding.

This postprocessor expects the canonical `full_v1` and `sensitivity_v1` directory names. For end-to-end regeneration, use those names inside a new empty analysis copy. The original plotting pipeline also expects `pilot_verified`. If a source package supplies only aggregate tables under those names, use a separate fresh fitting root: an aggregate-only directory is not a resumable fitted run, and the run-signature guard correctly rejects fitting into it.

### `src/record_imports.R`: historical import audit

`record_imports()` compares the three copied raw snapshots and two reference scripts with the author's original local files and writes `data/provenance/source_manifest.csv`. Its absolute path is intentional historical provenance, not a portable pipeline dependency. This function is not called by `run_analysis.R` and should not be rerun on another computer without supplying the original source files and adjusting the provenance path. Existing manifests describe the original import.

## Test modules

| Module | What it checks |
|---|---|
| `tests/test_data.R` | Frozen counts, exclusions, source agreement, factor/transform correctness, duplicate IDs and malformed inputs. |
| `tests/test_metrics.R` | Hand-calculated concordance and IPCW Brier cases, censoring KM against `survival::survfit`, left limits/ties, integration, support failures and empty/no-pair cases. |
| `tests/test_simulation.R` | Known mechanism behavior, valid survival curves, seed repeatability, RNG restoration, censoring calibration and invariance to actual observed outcomes. |
| `tests/test_core.R` | Balanced reproducible folds, complete parameter grids, survival-step alignment, a small forest fit and prediction invariance after corrupting/removing held-out IDs/outcomes. |
| `tests/test_summarize.R` | Pareto cases, complete/incomplete simulation grids, independently calculated contrasts/t intervals/Holm adjustment, fold-key joins, unequal-horizon and duplicate-row failures. |

## Added read-only result validator

For a quick check directly in the submission package, without clinical data:

```sh
Rscript validation/run_algorithm_unit_tests.R
```

This added entry point runs the existing three metric, simulation and summary suites using their synthetic fixtures. It requires R packages `survival` and `ggplot2`, fits no forest, and creates no project outputs by default. It uses temporary files for summary tests and removes them afterwards. `--report PATH` optionally writes a three-row pass/fail CSV. This is a useful code check, not a replacement for the dataset-dependent cohort/forest suites or production reruns.

`validation/validate_saved_core_results.R` independently checks completed production runs. It reloads all twenty selected outer forests, confirms their training rows/predictors, recreates predictions, perturbs held-out outcomes/IDs, and recomputes C-index and IBS using a separate direct implementation with `survival::survfit`. It also checks all 1,140 saved simulation checkpoint rows and reconstructs sixty outcome realizations.

```sh
Rscript validation/validate_saved_core_results.R \
  --root "/path/to/complete/project" \
  --report "/path/to/core_validation.csv"
```

For new run IDs, additionally supply `--full-run-id ID --sensitivity-run-id ID`. The only output is the requested audit CSV; the project inputs and results are read-only. On macOS, it detects iCloud-only result placeholders and stops before trying to read them. Download the full run folders first. A failed or interrupted audit is not a passing audit: inspect the CSV and process exit status.

`validation/test_endpoint_reconstruction.R` is the integration regression test for the endpoint-export correction:

```sh
Rscript validation/test_endpoint_reconstruction.R "/path/to/complete/project"
```

It requires canonical completed `full_v1` and `sensitivity_v1` runs, raw/processed inputs, and permission to create temporary directory symlinks (tested on macOS). It runs the corrected postprocessor in a temporary fixture, checks the exported CSV text against direct reconstruction from the frozen raw generator, and deliberately changes only the fixture's processed `log_cn` column. The generated endpoints must stay identical because their source is the raw master. It also requires all 153 postprocessing integrity checks to pass. Temporary tables and plots are deleted; original inputs, checkpoints and figures are unchanged.

## Reproducibility boundaries

The source package is sufficient to inspect the implementation. Fresh fitting additionally requires the original raw snapshots; verification of historical forecasts requires the saved model checkpoints and source snapshots. See the submission README for the exact data-restoration procedure. The code does not fetch clinical data or install software automatically. Use the recorded package versions for close numerical reproduction; different package versions or thread/runtime behavior can change stochastic fit results even when seeds are supplied.

The audit documents tests and observed agreement. It cannot prove that every possible input is bug-free, establish the validity of all upstream biological annotations, or replace independent clinical validation.
