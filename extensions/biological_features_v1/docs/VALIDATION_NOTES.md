# Validation and interpretation limits

## Analysis status

This is an exploratory extension of an already examined cohort. Earlier survival results motivated the additional biological features. Freezing the present specification improves reproducibility but does not convert this dataset into an independent confirmatory validation set. New random seeds reuse the same patients.

## What is compared

Five independently tuned random survival forest specifications compare clinical predictors alone, addition of maximum ecDNA copy number, further addition of an externally defined COSMIC oncogene-count feature, further addition of an ecDNA-associated FANTOM enhancer-density feature, and both biological features together. The gene and enhancer definitions are fixed without reference to survival. Enhancer density is based on unique enhancer overlaps with the donor-level union of ecDNA intervals; it is not a direct measurement of enhancer activity, transcriptional output or chromosome tethering.

The primary cohort contains 656 patients. Three repeated 5-fold outer / 3-fold inner nested cross-validation runs use the same splits for every competing model in a repeat. All five models receive the same 18-setting tuning budget and 500 trees. A separately reported endpoint sensitivity analysis uses the 646-patient subset and one nested-CV repeat. It is not a fourth independent replication.

## Data integrity

Copy number and biological features must retain their documented definitions, transformations, genome build, coordinate convention and source provenance. An ecDNA-negative structural zero is distinct from an unavailable annotation. Complete annotations for ecDNA-positive patients must be demonstrated in the annotation audit; the model table's lack of `NA` values alone cannot prove this. No imputation is planned for the completed primary annotation table.

All competing models use identical patients and outcomes. An expanded-feature model must not be compared directly with a baseline fitted on a different complete-case subset. Predictor derivation may not use survival-associated gene selection or outcome-dependent thresholds outside the training folds.

## Model selection and evaluation

Hyperparameters are selected using only inner cross-validation. Outer test scores estimate held-out performance of each prespecified model family; they are not tuning inputs. If a combined procedure chooses the model family as well as its settings, that choice must also occur inside inner cross-validation. Naming the model with the highest outer mean as the winner does not provide an unbiased estimate for a newly selected winning procedure.

Training-only censoring estimates and supported evaluation horizons are used. Marginal Kaplan–Meier inverse-probability weights assume censoring is independent of prognostic covariates; this assumption is not established by the software checks. Histology-specific sensitivity summaries address a different patient-pair comparison and do not by themselves prove absence of confounding.

Primary contrasts are M2 minus M1 for copy number, M3 minus M2 for the gene feature and M4 minus M2 for the enhancer feature. M5 minus M2 is a joint-feature contrast. Report concordance changes together with integrated Brier scores, selected settings, per-repeat variation and model complexity. A small rank-prediction improvement is not a causal effect of ecDNA, and predictive utility is different from a biologically meaningful survival association.

## Uncertainty and reporting

Outer folds share training patients, and repeats reuse the cohort. They are not independent experimental replicates. Do not compute ordinary t tests, Wilcoxon tests or confidence intervals treating the 15 outer-fold values as independent samples. Per-repeat means and their range are descriptive split-stability summaries, not confidence intervals. Do not concatenate raw mortality scores from separately fitted forests and assume their risk scales are interchangeable for a pooled C-index.

All prespecified models and tuning results should remain available, whether or not they improve prediction. Additional iterations motivated by observed performance must be disclosed as further exploration. A nonsignificant or negligible improvement is a valid project result; continuing until a favorable result appears would invalidate an unqualified significance claim. Independent patients or a rigorously justified separate validation design would be needed for stronger generalization claims.

## Verification script

Run `Rscript src/validate_expansion.R --root .` for read-only checks of the manifest, cohort, predictor definitions, complete tuning grids and nested-fold isolation. Add `--results` after runs finish to verify saved folds, inner-only parameter selection, exact fitted predictors and training matrices, patient/tree counts, regenerated outer predictions and independently recalculated metrics. The prediction checks deliberately alter held-out outcomes and identifiers and also remove every non-predictor column. They reload saved forests and never fit a new model. Add `--report results/validation/qa_report.csv` to save a compact success record; this optional report does not modify model inputs or results.

The result checker expects `config.rds` in each repeat directory, the existing workflow's result/checkpoint schema, and the endpoint sensitivity table at `data/processed/endpoint_sensitivity_cohort.csv`. It examines all non-smoke repeat directories containing `real_outer_metrics.csv`; an incomplete repeat fails rather than silently being treated as complete. Passing software checks does not verify biological annotation completeness, identify hidden confounding, establish proportional hazards, or demonstrate external validity.

## Methodological reference

Model-family and hyperparameter selection can themselves overfit an evaluation criterion. See [Cawley and Talbot (2010), *On Over-fitting in Model Selection and Subsequent Selection Bias in Performance Evaluation*](https://www.jmlr.org/beta/papers/v11/cawley10a.html).
