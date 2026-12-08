# Audit of the original copy-number analysis

The audit began on December 7 and completed on December 8, 2026. Work was performed in a separate local analysis copy. The original project data, code, fitted models and reported scientific results were preserved.

## What was checked

The review covered `config/analysis_config.R`, all eight top-level `src/*.R` modules, all five original test modules, and `src/postprocessing/summarize_completed_runs.R`. It examined cohort exclusions and source matching, predictor selection, nested train/test separation, censoring weights, metric orientation and tie rules, the simulation generator, tuning/tie-breaking, checkpoint signatures, paired comparisons and simulation inference.

All fourteen frozen core/config/test files were byte-identical to the original production signature. All three raw input snapshots also matched that signature. The original local pilot snapshot uses the same fourteen code hashes. The core modeling, metric, simulation and test files were not modified for submission.

## Executed checks and fresh reruns

| Check | Result |
|---|---|
| Original data, metrics, simulation, core-forest and summary suites | All five suites passed. |
| New data-free reviewer entry point | All three synthetic-fixture suites passed; no patient data needed. |
| Fresh reduced smoke workflow | All 29 workflow fits completed. |
| Fresh synthetic tree-count pilot | All nine fits completed and selected 100 trees again. |
| Fresh primary nested CV and simulations | All 1,690 production fits completed. |
| Fresh endpoint-sensitivity nested CV | All 550 production fits completed. |
| Independent saved-result validator on fresh production runs | All 1,551 checks passed. |
| Production postprocessing replay | All 153 integrity checks passed, before and after the export correction below. |
| Endpoint-export regression test | Direct raw-generator CSV equality and invariance to a deliberately perturbed temporary processed predictor both passed. |

The fresh production reruns therefore rebuilt all **2,240 forests** in the original study, in addition to the separate smoke, pilot and small diagnostic/unit-test fits. Their IDs in the private audit workspace are `audit_pilot_20261207`, `audit_full_20261207`, `audit_sensitivity_20261207` and `audit_smoke_20261207`. These audit models are not included in the source submission.

The 1,551-check validator loaded every one of the twenty selected outer forests from the fresh runs. It checked exact raw-derived training predictors/outcomes, parameter choice using inner folds only, saved test predictions and evaluation horizons, and prediction invariance after changing/removing held-out IDs/outcomes. It independently recomputed held-out C-index and IBS using a separate direct implementation and `survival::survfit` for the censoring KM. The held-out scores, recorded apparent-training C-index and optimism gap all agreed. It also checked all 1,140 simulation checkpoint rows, reconstructed all sixty outcome realizations, and checked their training-derived horizons.

## Agreement with the previous reported results

The following accessible original tables were compared with the fresh reruns. **Every compared numerical value was identical**; forest-fitting time was excluded because it depends on machine load.

- All 540 primary inner-validation rows and all ten primary outer-result rows.
- All 540 sensitivity inner-validation rows and both sensitivity held-out summary rows.
- All three tree-count pilot summary rows.
- All 1,140 simulation result rows, all fifteen statistical-contrast rows and all sixty simulation-outcome diagnostic rows.

The original three locally cached selected forests also reproduced their recorded held-out predictions/metrics and passed the held-out ID/outcome-isolation check. The other original selected forests were not locally downloaded. A preflight detected **1,971 iCloud-only files** across the original full and sensitivity archives and intentionally stopped before attempting to read those missing contents. This is a limitation of direct archival replay, not a failed modeling check. Fresh complete reruns supplied a separate verification route and matched the accessible original scientific tables exactly.

## One submission-only reproducibility correction

**Changed file:** `src/postprocessing/summarize_completed_runs.R` in this submission package. Its original counterpart remains unchanged at `Project_2_2026/src/postprocessing/summarize_completed_runs.R`.

The historical postprocessor reconstructed synthetic endpoints from `data/processed/analysis_cohort.csv`. However, the original modeling runner used covariates computed directly from the raw master in memory. Ordinary CSV writing rounds a few final decimal digits of the derived `log_cn` values. The submission version now reads the frozen raw master, uses the run's frozen `data.R` preparation function and saved configuration, and reconstructs endpoints from the same in-memory covariates used during production. The source manifest records these additional inputs. Its export description now states that the final CSV representation still has normal decimal rounding.

The observed reconstruction differences were very small: using rounded predictors changed 1,373 observed synthetic times over sixty realizations, by at most `1.82e-12` source-time units. No event indicators changed. The historical endpoint export was not an input to fitting or evaluation; therefore this correction does not change any reported model metric, statistical test or biological conclusion.

The precision issue is more visible when trying to replay training predictions at tree thresholds. In one audited fold, 106 exported `log_cn` values differed by at most `5.33e-15`; these changed routing for thirteen of 524 training patients and changed recomputed apparent C from 0.6784664570 to 0.6784447557. Rebuilding the raw-derived covariates restored the saved score exactly. A fresh live forest and its immediately serialized/reloaded counterpart gave identical predictions, so serialization was not the cause. The new validator therefore restores the correct input values rather than loosening its tolerances. All twenty fresh saved forests then passed their apparent and held-out checks.

The regression test runs the actual corrected postprocessor in temporary copies. It compares the complete endpoint export with direct raw-based reconstruction as exact CSV text, then deliberately perturbs the temporary processed `log_cn` column and confirms that the output stays identical. The correction is confined to this supplementary export and the new verification utilities; the fourteen original analysis/config/test files retain their original hashes.

## Added documentation and utilities

- `docs/CORE_SCRIPT_GUIDE.md` explains every original core module and important function, each run mode, inputs/outputs, dependencies, statistical conventions and checkpoint behavior.
- `validation/run_algorithm_unit_tests.R` supplies a three-suite data-free reviewer check.
- `validation/validate_saved_core_results.R` supplies the independent production-output validator and an iCloud-placeholder preflight.
- `validation/test_endpoint_reconstruction.R` exercises the export correction in temporary fixtures.
- The main README and reproduction guide explain how to restore inputs into a fresh external workspace, avoiding accidental reuse of aggregate-only result folders as fitted runs.

Detailed evidence is under `audit/core/`: test/run logs, `core_saved_results_validation.csv`, `core_fresh_archived_comparison.csv`, `core_postprocessing_integrity.csv`, the precision diagnostics, the endpoint regression log and `core_summary.json`. The archived-file preflight intentionally records an unavailable-input condition; it should not be read as an unexplained algorithm failure.

## Scope limits

These checks support the correctness and reproducibility of the tested implementation and supplied study. They do not prove that every possible new dataset is handled correctly. Censoring assumptions, cohort selection, endpoint definitions and upstream biological measurements remain scientific limitations. A source-only package does not contain the clinical data or fitted forests needed for full execution; the data-free test entry point is explicitly a smaller check. See the separate extension and figure audits for those parts of the project.
