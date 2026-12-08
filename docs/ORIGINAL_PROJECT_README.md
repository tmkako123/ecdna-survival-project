# Historical original-project README

This preserved document describes the full original analysis directory, not the
source-only submission folder. Its relative links and commands assume the
original project root. For the current package use ../README.md and REPRODUCING.md.
Historical completion statements below are records of that analysis, not claims
that its datasets/checkpoints are distributed here.

# Random survival forests for ecDNA prognostic signal detection

This project tests how random survival forest settings affect survival prediction and recovery of ecDNA-associated prognostic information. It combines a frozen PCAWG cohort, nested cross-validation, controlled survival simulations, and accuracy–runtime comparisons. The clinical and ecDNA models use the same algorithm and validation splits.

This is an analysis repository, not the course's final written report. The full primary analysis, simulations and endpoint sensitivity analysis were completed on November 3, 2026: **2,240 forest fits**. Start with [Results notes](docs/RESULTS_NOTES.md), the [combined result tables](results/combined_review/) and the [redesigned presentation figures](figures/presentation_v2/README.md). The [12-page figure PDF](figures/presentation_v2/RSF_figures_presentation_v2.pdf) includes paired dumbbells, cohort context, tuning and simulation results. Earlier figure exports are preserved. Engineering smoke tests and the tree-count pilot remain separate from the scientific results.

The main finding is that maximum ecDNA copy number supplied essentially no additional held-out predictive value beyond age, sex and cancer histology in the primary cohort. Excluding endpoint-discordant records did not reveal a benefit. Controlled simulations recovered a broad synthetic CN effect but showed limited overall benefit for the tested context-specific mechanism at the prespecified matched setting. Hyperparameter effects depended on combinations of settings and the generating mechanism.

## Project layout

```text
Project_2_2026/
├── README.md
├── RSF_ecDNA.Rproj
├── config/
│   └── analysis_config.R         # All editable analysis settings; relative paths
├── src/                         # Preparation, metrics, forests, simulations, figures
│   └── run_analysis.R           # Main entry point
├── tests/                       # Numerical, data, leakage and integration checks
├── data/
│   ├── raw/                     # Exact copies; never changed by the pipeline
│   ├── processed/               # Primary/sensitivity cohorts and data dictionary
│   └── provenance/              # Original locations, checksums, historical code
├── results/
│   ├── data_qc/                 # Exclusions, endpoint audit, source comparisons
│   └── <run_id>/                # Tables, splits, checkpoints, code/config snapshots
├── figures/<run_id>/            # Generated figures, separated by run
├── logs/                        # Environment and test status
└── docs/                        # Protocol notes, file guide and AI assistance record
```

The existing assignment PDF and proposal documents are preserved. Historical ecDNA scripts are retained under `data/provenance/reference_code/` for traceability; they are not executed by this pipeline.

## Getting started

Open `RSF_ecDNA.Rproj` in RStudio, or set your working directory to this folder. No original ecDNA-folder path is needed to run the analysis. Required R packages are `randomForestSRC`, `survival`, `jsonlite` and `ggplot2`. The pipeline checks them but does not install or update anything automatically.

Run these commands in a terminal from the project folder:

```bash
Rscript src/run_analysis.R --mode prepare
Rscript src/run_analysis.R --mode test
Rscript src/run_analysis.R --mode smoke --run-id smoke_new
Rscript src/run_analysis.R --mode pilot --run-id pilot_new
Rscript src/run_analysis.R --mode full --run-id full_v1 --pilot-run-id pilot_new
Rscript src/run_analysis.R --mode sensitivity --run-id sensitivity_v1 --pilot-run-id pilot_new
```

In the RStudio **R console**, use R rather than terminal syntax:

```r
source("src/run_analysis.R")  # Prepare and validate the cohort only
main(c("--mode", "test"))
main(c("--mode", "smoke", "--run-id", "smoke_new"))
main(c("--mode", "pilot", "--run-id", "pilot_new"))
main(c("--mode", "full", "--run-id", "full_v1", "--pilot-run-id", "pilot_new"))
```

`full` runs primary nested CV and the simulations. `real` runs only primary nested CV; `simulate` runs only simulations. `sensitivity` repeats nested CV after excluding the ten endpoint-discordant patients. All modes other than preparation first run the automated tests. Preparation always rebuilds derived data from immutable snapshots.

Use a **new run ID after changing code, configuration, inputs, R or package versions**. Reusing the same ID with unchanged files resumes completed fit checkpoints. Existing results with a different signature are not overwritten or silently mixed. Production modes require a compatible pilot and freeze its tree-count recommendation. Source code, tests, resolved settings, package versions and checksums are saved with every new run.

## Dataset and preprocessing

The copied master contains 658 unique PCAWG donor records. One record lacks age and one has a zero-time death. Excluding them produces **656 patients: 414 deaths and 242 right-censored observations** across six histologies. The four predictors are age at diagnosis, reported sex, cancer histology and maximum ecDNA copy number transformed as `log2(1 + CN)`.

The analysis deliberately does not use the master file's many other genomic/enhancer columns. `id`, raw CN, outcome annotations and QC flags are not predictors. Factor categories remain categorical; there is no global imputation, outcome-guided feature selection or learned scaling in the real-data models.

The primary endpoint is `donor_survival_time` with `death_event` (1 = death, 0 = censored). Source comparisons check original survival annotations and clinical records. Ten deceased patients have a conflicting `_TIME_TO_EVENT` annotation; those differences are inherited from the source and are not repaired by guessing. The separate sensitivity cohort contains **646 patients, 404 deaths and 242 censored observations**. Time is labeled in source-reported units because the original time-unit dictionary has not been independently verified.

See `results/data_qc/exclusions.csv`, `endpoint_discrepancies.csv`, `source_provenance_checks.csv` and `cohort_by_histology.csv`. Exact donor-level data remain local. Check data-sharing permissions before making any raw data, processed cohorts, donor-level predictions or QC tables public.

## Models and validation

| Model | Predictors | Purpose |
| --- | --- | --- |
| Clinical | Age, sex, histology | Baseline prognosis captured by clinical context |
| Clinical plus ecDNA | Clinical variables plus log2(1 + maximum ecDNA CN) | Incremental predictive information from ecDNA burden |

The main grid varies `nodesize` = 5, 20, 60; `mtry` = 1, 2, all predictors; and `nsplit` = 1, 10: **18 configurations per feature set**. The log-rank split rule, 0.632 sampling fraction without replacement and two CPU threads are explicit. Tree count is chosen using a synthetic-outcome pilot, not real held-out outcomes.

Five outer folds estimate held-out performance. Within each outer training set, three inner folds select the configuration with the highest mean Uno-style IPCW C-index. Clinical and ecDNA models share all splits. Exact tuning ties favor larger nodes, then smaller `mtry` and `nsplit`. Final models are fitted on outer training data and evaluated once on the corresponding test fold.

The reported overfitting gap is **apparent training C minus outer-test C**; it is not an OOB estimate. Nested selection and outer evaluation remain separate. Forest mortality scores are never concatenated across independently fitted folds to calculate a pooled C-index. Outer-fold means and paired differences are descriptive; folds are not independent cohorts and no naive fold-wise significance test is applied.

## Censoring-aware evaluation

The metrics module estimates the censoring survival function from training data only. It implements a truncated Uno-style concordance statistic using `1/G(T-)^2` event weights, half credit for tied risks, and strict unequal observed-time comparisons. The integrated Brier score uses standard IPCW squared survival-probability errors and trapezoidal integration. These explicit tie conventions need not exactly match another package's defaults.

The prespecified horizon rule is the training-event 80th percentile, shortened if necessary to keep estimated censoring survival at least 0.10. Fifty equally spaced points span zero to that horizon. Both model variants use the same horizon within each comparison. **Horizon values can differ between folds and histologies**; each is saved, and averages are not presented as a common fixed-time estimand. Additional common-horizon tables use the minimum supported horizon across the outer training cohort and its histology subsets to support a fairer pooled-versus-within-histology comparison.

Overall metrics use pooled training censoring weights. Within-histology metrics use that histology's training weights. IPCW still requires appropriate independent/noninformative censoring; pooled weights can be inadequate when censoring differs by clinical context. This remains a limitation, not something that nested CV fixes. Undefined metrics are flagged, not imputed.

## Semi-synthetic experiments

Observed covariates are retained, but real outcomes do not determine the simulation coefficients. Event times follow a Weibull proportional-hazards model:

$$S(t\mid x)=\exp\{- (t/\lambda)^k\exp[\eta(x)]\}.$$

Age, sex and fixed histology offsets contribute to the synthetic clinical risk. The three mechanisms add either no CN effect, a smooth log-CN effect, or an effect confined to Skin-Melanoma. Age is standardized using the fixed empirical covariate population; log-CN is divided by its SD without centering so CN = 0 retains zero added effect. These are design assumptions, not estimates of biological hazard ratios.

Skin-Melanoma was specified as an adequately represented context (90 eligible patients; 28 with positive maximum CN), not selected by a survival association. `simulation_spec.rds` records the exact coefficients, scaling and censoring rates. Independent exponential censoring is calibrated using a separate Monte Carlo sample, then held fixed across analysis replicates. The target censoring proportion is 37%, not an exact forced proportion in every realization.

Twenty independently generated outcome realizations per mechanism use the same covariate-only 70/30 train/test partition and paired random draws across mechanisms. All 18 full-model settings are assessed. An additional clinical model with nodesize 20, all clinical predictors eligible and nsplit 10 is a **fixed reference**, not a tuned clinical winner. Comparing the best test-performing full configuration to this reference would conflate tuning and feature addition; it is not used to establish ecDNA added value.

Known survival curves permit normalized integrated survival-curve squared error (`oracle_ise`), alongside C-index, IBS and runtime. Five parameter contrasts per mechanism average over the other settings within each realization: nodesize 5 vs 60 and 20 vs 60; mtry 1 vs 4 and 2 vs 4; nsplit 10 vs 1. Paired simulation contrasts produce unadjusted 95% t intervals and Holm-adjusted p-values across the 15-test family. These quantify Monte Carlo variability conditional on the fixed covariates and synthetic assumptions, not uncertainty in a real ecDNA mechanism. Incomplete smoke grids skip these tests.

Even under the conditional-null mechanism, log-CN can help a finite forest approximate clinical risk because it is correlated with clinical predictors. A small predictive gain is therefore not automatically a false mechanistic discovery. Parameter contrasts are evaluated within each mechanism and average over realization-specific training-derived horizons; raw IBS differences between mechanisms are not a controlled effect comparison.

## Tree count, runtime and outputs

The pilot compares 100, 500 and 1,000 trees across three seeds under one smooth synthetic mechanism and a reference parameter setting. It selects the smallest tree count whose mean predicted-survival RMSE relative to the largest forest is at most 0.015. This is a limited stability diagnostic, not proof of convergence for every setting. Runtime tables extrapolate measured per-fit time and explicitly exclude overhead and parameter-specific cost differences.

The full primary design contains 550 nested-CV fits and 1,140 simulation fits, **1,690 fits total**, excluding tests/pilot. The optional endpoint sensitivity adds 550 fits. The extra fixed clinical simulation reference accounts for the modest increase above the proposal's approximate 1,600-fit budget.

Main figures cover inner-validation parameter effects, recovery of known simulated survival curves, and the empirical accuracy–runtime frontier. Figure-source tables accompany every figure. The frontier is descriptive on this machine and workload; it is not a universal ranking of RSF settings. See `docs/OUTPUT_GUIDE.md` and `docs/IMPLEMENTATION_STATUS.md` for file locations and completed stages.

Completed production runs are `results/full_v1/` and `results/sensitivity_v1/`. Supplemental comparisons are under `results/combined_review/`, with four figures in `figures/combined_review/`. All 60 synthetic endpoint realizations are preserved in `data/simulated/full_v1/simulated_endpoints_long.csv.gz`; join their donor IDs to the frozen primary cohort for covariates. Reproduce the supplemental tables and figures with `Rscript src/postprocessing/summarize_completed_runs.R .` from this folder. This script does not refit forests or change the original run outputs.

The presentation redesign is reproduced with `Rscript src/postprocessing/render_presentation_figures.R .`. It reads the completed results without refitting models, writes vector PDFs and 300-dpi PNGs to `figures/presentation_v2/`, and stores plot data, checksums and validation checks in `results/figure_redesign_v2/`.

The run signature RDS and saved source/configuration files preserve exact numerical settings. `resolved_config.json` is a readable convenience export and may round displayed decimal values.

## Scope and references

RSF is a supervised **survival-prediction** method, not ordinary binary classification. It belongs to the tree-based algorithm family, but course approval for this survival application should be confirmed. This analysis evaluates predictive information in a selected existing cohort; it cannot establish that ecDNA causes mortality. It does not provide external validation, eliminate cohort selection bias or turn synthetic recovery into biological confirmation.

- Herrmann et al. (2021), [large-scale survival prediction benchmark](https://doi.org/10.1093/bib/bbaa167).
- Bender et al. (2005), [simulation of survival times under proportional hazards](https://doi.org/10.1002/sim.2059).
- Uno et al. (2011), [censoring-adjusted concordance](https://doi.org/10.1002/sim.4154).
- [randomForestSRC fitting documentation](https://www.randomforestsrc.org/reference/rfsrc.html) and [prediction documentation](https://www.randomforestsrc.org/reference/predict.rfsrc.html).

AI assistance and verification responsibilities are recorded in `docs/AI_ASSISTANCE.md`. The final course report must be written independently in accordance with the assignment instructions.
