# Output guide

The completed production runs are `full_v1` (primary and simulations) and `sensitivity_v1` (endpoint exclusions). Use [Results notes](RESULTS_NOTES.md) for an interpretation, or start with `results/combined_review/heldout_performance_summary.csv` for the principal numerical comparison.

The earlier 12-figure landscape collection is documented in the [figure source guide](FIGURE_PLOTTING_GUIDE.md). Its complete figure PDF remains at `figures/presentation_v2/RSF_figures_presentation_v2.pdf` in the original project; generated PDFs are not distributed in this source package. These figures include paired dumbbells for C-index and IBS, cancer-specific comparisons, cohort context, tuning heatmaps and simulation diagnostics. Reproduce them with `Rscript src/postprocessing/render_presentation_figures.R .` in a data-populated workspace. The final report's combined figures have separate commands in the same guide. The slide-deck source folder is no longer included in this package.

| File or directory | Meaning |
| --- | --- |
| `data/provenance/source_manifest.csv` | Original file locations, copied locations, byte sizes and matching MD5 checksums |
| `data/processed/analysis_cohort.csv` | One eligible patient per row; the primary 656-patient cohort |
| `data/processed/endpoint_sensitivity_cohort.csv` | Primary cohort minus the ten discordant endpoint annotations |
| `data/processed/data_dictionary.csv` | Predictor, outcome and QC roles |
| `results/data_qc/` | Exclusion reasons, original-source comparisons and cohort counts |
| `<run>/run_status.json` | Completion/failure status and mode |
| `<run>/resolved_config.json` | Readable settings, including the fixed tree count; decimal values may be rounded in JSON |
| `<run>/run_signature.rds` | Exact configuration, data identifiers, checksums and package versions |
| `<run>/source_snapshot/` | Actual analysis/configuration/test code at execution time |
| `<run>/run_files_md5.csv` | Input and code integrity hashes |
| `<run>/package_versions.csv`, `sessionInfo.txt` | R environment information |
| `<run>/outer_fold_assignments.csv`, `splits/` | Auditable patient membership in outer and inner folds |
| `<run>/real_inner_scores.csv` | Every tuning configuration; not unbiased final performance |
| `<run>/selection/` | Inner scores and the deterministic selection ordering for each outer fit |
| `<run>/real_outer_metrics.csv` | Selected-model performance on untouched outer test folds |
| `<run>/real_outer_paired_differences.csv` | ecDNA minus clinical performance within the same test fold |
| `<run>/real_within_histology_metrics.csv` | Subgroup performance, support, event counts and subgroup-specific horizons |
| `<run>/real_outer_common_horizon_metrics.csv` | Pooled performance at a horizon supported by all training histologies |
| `<run>/real_within_histology_common_horizon_metrics.csv` | Within-histology performance at that same outer-fold horizon |
| `<run>/predictions/` | Donor-level held-out mortality scores, kept separate by model/fold |
| `<run>/checkpoints/outer_*.rds` | Held-out survival matrices/time grids and, for production modes, selected models |
| `<run>/simulation_spec.rds` | Fixed synthetic coefficients, covariate scaling and calibrated censoring rates |
| `<run>/simulation_split.csv` | The fixed covariate-only train/test partition |
| `<run>/simulation_censoring_calibration.csv` | Separate calibration-sample diagnostics |
| `<run>/simulation_outcome_diagnostics.csv` | Actual simulated event/censoring counts by realization |
| `<run>/simulation_metrics.csv` | Configuration-level prediction and oracle errors for every realization |
| `<run>/simulation_parameter_contrasts.csv` | Prespecified paired Monte Carlo contrasts, available only for complete grids |
| `<run>/simulation_parameter_contrast_status.csv` | Whether formal contrasts ran, and why they were skipped if not |
| `<run>/simulation_pareto_frontier.csv` | Empirical configurations not dominated on both runtime and oracle error |
| `<run>/figure*_source.csv` | Aggregated numeric data underlying the figures |
| `figures/<run_id>/` | Figures from that run only; smoke figures are explicitly labeled |
| `<pilot>/tree_pilot_summary.csv` | Three-seed tree-count comparison |
| `<pilot>/tree_count_recommendation.json` | The pilot's prespecified tree-selection result |
| `<pilot>/runtime_budget.csv` | Rough forest-fit runtime extrapolation, not total wall-clock time |

`<run>` means `results/<run_id>/`. Blank numeric entries represent unavailable values, not zero. Larger C-index is better; smaller IBS and oracle integrated squared error are better. Runtime is measured elapsed fitting time in seconds. Risk scores are arbitrary forest mortality scores, not probabilities or comparable clinical units across independently fitted models.

The endpoint sensitivity is a separate reanalysis with newly stratified folds after exclusions. It should not be interpreted as an exact paired effect of changing the time annotation, because both cohort membership and fitting splits change.

## Combined review outputs

| File under `results/combined_review/` | Meaning |
| --- | --- |
| `heldout_performance_summary.csv` | Mean outer-fold C-index, IBS, training performance and event counts by cohort/model |
| `paired_model_differences.csv`, `added_value_summary.csv` | ecDNA-minus-clinical changes within each cohort's matched folds |
| `common_horizon_summary.csv` | Pooled versus weighted within-histology concordance using shared fold-specific horizons |
| `histology_common_horizon_summary.csv` | Subgroup metrics and comparable-pair support |
| `selected_parameter_frequencies.csv`, `inner_grid_means.csv` | Tuning choices and complete inner-grid averages |
| `simulation_matched_model_summary.csv` | Prespecified full-versus-clinical comparisons and descriptive Monte Carlo intervals |
| `simulation_endpoint_reconstruction_checks.csv` | All 60 regenerated synthetic realizations checked against saved diagnostics |
| `simulation_endpoint_export_manifest.csv` | Location, checksum and dimensions of the compressed synthetic endpoint dataset |
| `integrity_audit.csv`, `review_status.json` | 153-check production-output audit and review completion status |
| `runtime_inventory.csv` | Fit counts and fitting elapsed-time sums by analysis stage |
| `source_manifest.csv`, `pipeline_recorded_input_code_hashes.csv` | Supplemental input/script provenance and original run hashes |

The four combined figures are `01_heldout_model_comparison.png`, `02_ecdna_added_value_by_fold.png`, `03_simulation_matched_added_value.png` and `04_common_horizon_pooled_vs_within.png`, all under `figures/combined_review/`. Their numbered source tables are in the combined-review results folder.

`data/simulated/full_v1/simulated_endpoints_long.csv.gz` contains 39,360 rows: 656 patients in each of 60 synthetic realizations. These are artificial endpoints, not alternative observed patient outcomes. It includes the latent event time, independent censoring time and recorded train/test partition. The generator is in the frozen primary-run source snapshot; the packaging code is `src/postprocessing/summarize_completed_runs.R`.
