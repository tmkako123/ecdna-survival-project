# Implementation status

## Completed on November 3 2026

- Created a self-contained R project with separate code, configuration, raw data, processed data, provenance, tests, results and figures.
- Copied the original ecDNA master, survival annotations and clinical annotations. All three copies match their original files by MD5 checksum. Two historical RSF scripts are preserved as nonexecuted references.
- Verified the 658-record input, the 656-patient primary cohort (414 deaths, 242 censored observations) and the 646-patient endpoint sensitivity cohort (404 deaths, 242 censored observations).
- Verified original-source agreement and documented all ten alternative-time discrepancies without changing source annotations.
- Passed data, metric, simulation, forest integration and summary tests. Tests include held-out outcome/ID corruption checks to confirm prediction depends only on the declared predictors.
- Completed `results/smoke_verified/`: 30-tree forests, two outer/two inner folds, two parameter combinations per feature set, and one realization of each simulation mechanism. All 29 workflow fits completed. Shared-horizon reporting and expected output dimensions were checked. These are engineering outputs, not final scientific estimates.
- Completed `results/pilot_verified/`: nine fits across 100, 500 and 1,000 trees and three seeds, using synthetic outcomes. The prespecified mean survival-curve RMSE threshold of 0.015 selected **100 trees**. Mean RMSE relative to 1,000 trees was approximately 0.0122 for 100 trees and 0.00638 for 500 trees. The 1,000-tree reference is not known truth; this limited pilot does not establish convergence under every grid setting.
- Generated and visually inspected the smoke figures and tree-count diagnostic. Formal simulation significance tests were correctly skipped for the incomplete smoke grid.

## Full analysis completed on November 3 2026

- `results/full_v1/`: primary five-by-three nested cross-validation, 550 forest fits, plus the complete 18-setting simulation grid, three mechanisms and 20 realizations each with fixed clinical references, 1,140 fits.
- `results/sensitivity_v1/`: endpoint sensitivity reanalysis, 550 additional fits.
- Total: **2,240 completed forest fits**, excluding earlier pilot and engineering tests. Both production status files report completion.
- `results/combined_review/`: 153/153 integrity checks passed. Patient IDs and outcomes, all configuration grids, checkpoint counts and shared evaluation horizons were verified. Original data snapshots and proposal/assignment documents remain checksum-identical.
- Re-evaluating the saved first-fold forests independently reproduced recorded C-index and IBS values for both feature sets in both cohorts to a tolerance of 1e-12.
- All 60 synthetic realizations were reconstructed from frozen code, specification and recorded seeds. All event/censoring counts matched. The 39,360 endpoint rows are saved under `data/simulated/full_v1/`.
- Eight production/review PNG figures were generated and visually inspected: three primary-run figures, one sensitivity-run figure and four combined comparisons. Figure-source tables, model checkpoints, code/configuration snapshots and environment metadata are saved in the project.
- Recorded fitting times sum to 369.774 seconds (6.163 minutes). This is the sum of forest-fitting elapsed times, not end-to-end runtime; prediction, evaluation, preparation, I/O and review are excluded.

To resume or verify the existing full run without repeating completed fit checkpoints:

```bash
Rscript src/run_analysis.R --mode full --run-id full_v1 --pilot-run-id pilot_verified
```

The corresponding command for the completed sensitivity run is:

```bash
Rscript src/run_analysis.R --mode sensitivity --run-id sensitivity_v1 --pilot-run-id pilot_verified
```

These commands resume their own checkpoints if interrupted and rerun with unchanged code/settings. If any analysis code, tests, input data or R/package version changes, use a new pilot and new run IDs. Updating narrative documentation alone does not change the analysis signature.

For the findings and their interpretation, see [Results notes](RESULTS_NOTES.md). No final course report was authored as part of this execution.

## Interpretation limits to retain

The data are an existing selected six-histology cohort, not an external validation set. EcDNA association is not causation. Overall IPCW uses a pooled censoring model, and censoring assumptions need review. Ordinary within-histology horizons differ; the separate common-horizon tables address time-window comparability but do not remove small-sample uncertainty or clinical confounding. Simulation inference is conditional on the fixed covariates and assumed mechanisms. Final course-algorithm approval and independent report writing remain the student's responsibilities.
