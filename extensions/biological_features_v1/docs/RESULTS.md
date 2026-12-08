# Results of the biological-feature expansion

## Main conclusion

Adding ecDNA gene cargo and reference enhancer architecture produced small average improvements in survival discrimination, but the gains were inconsistent across resampling repeats. The joint model had the highest mean primary C-index, 0.6559, compared with 0.6544 for clinical variables plus maximum ecDNA CN and 0.6518 for clinical variables alone. This is an exploratory predictive signal, not a demonstrated clinically useful improvement or evidence that ecDNA causes worse survival. No formal significance claim is made.

The more specific biological lead is a medulloblastoma subgroup pattern. Adding COSMIC oncogene cargo improved within-cancer concordance over the CN model in each of the three repeats. That pattern comes from only 91 patients, 12 ecDNA-positive tumors and 16 deaths; only 7-8 deaths per repeat contributed to the common-horizon concordance calculation. It is a candidate for targeted replication, not a validated subgroup finding.

## What was added and what was kept fixed

The analysis retained the original 656 patients, including all 148 recorded ecDNA-positive patients. It reconstructed cancer-gene cargo from feature-level gene annotations and COSMIC v104, and recalculated enhancer overlaps directly from GRCh37 ecDNA intervals against the FANTOM5 reference. All 35 ecDNA-positive patients without the previous oncogene-window annotation were recovered: 33 had reference-enhancer overlaps and two had valid zero-overlap results. Missing positive annotations were not imputed as zero.

M1 contains age, sex and cancer type. M2 adds maximum ecDNA CN. M3 adds the number of distinct exact-symbol COSMIC oncogenes carried on ecDNA to M2. M4 instead adds direct reference-enhancer density to M2. M5 includes both additions. Each model had its own 18-setting hyperparameter search inside three-fold inner validation, with five-fold outer testing repeated three times. A separate complete run excluded the ten previously flagged endpoint-discordant patients. The production experiment fitted 5,500 forests.

## Primary predictive performance

These values average five outer-fold scores within each repeat and then average the three repeat estimates. Higher concordance and lower integrated Brier score are better. The repeat range is descriptive, not a confidence interval.

| Model | Mean C-index | Range across three repeat means | Mean IBS |
|---|---:|---:|---:|
| M1: clinical | 0.6518 | 0.6485-0.6539 | 0.16406 |
| M2: clinical + CN | 0.6544 | 0.6502-0.6572 | 0.16348 |
| M3: M2 + oncogene cargo | 0.6550 | 0.6546-0.6554 | 0.16323 |
| M4: M2 + enhancer density | 0.6551 | 0.6465-0.6609 | 0.16472 |
| M5: M2 + both annotations | 0.6559 | 0.6523-0.6623 | 0.16340 |
| Inner-selected model family | 0.6522 | 0.6482-0.6553 | 0.16429 |

The biological comparisons need to use M2 as their reference. Comparing M5 with M1 changes both CN and biological annotations and therefore does not isolate the benefit of the annotations.

| Comparison | Mean change in C | Repeats with higher C | Mean change in IBS |
|---|---:|---:|---:|
| M2 - M1 | +0.002590 | 2/3 | -0.000579 |
| M3 - M2 | +0.000599 | 1/3 | -0.000250 |
| M4 - M2 | +0.000694 | 2/3 | +0.001243 |
| M5 - M2 | +0.001439 | 2/3 | -0.000077 |

In ordinary language, the joint model improved weighted survival ordering by about **0.14 percentage points over CN alone**, or 0.40 points over the clinical baseline. Those are small changes in a prediction metric, not changes in patient survival. Its M5-versus-M2 C differences were -0.0042, +0.0021 and +0.0064 across repeats. The enhancer-only addition also worsened mean probability error in the primary analysis, despite a slightly higher average C-index. The evidence therefore does not support a broad claim that adding either annotation reliably improves prognosis.

## Why the apparent winning model is not a validated winner

M5 has the highest observed average outer C-index, but choosing it after reading those scores adds another selection step. The separately evaluated inner-selected strategy chooses both the feature family and its hyperparameters from training data only. It selected M1 in 9 of 15 outer-training partitions, M2 in three, M3 in one and M4 in two. It never selected M5. Its held-out C-index was 0.6522, close to the clinical baseline, and its IBS was slightly worse than that baseline.

This is an important algorithms result: a favorable average for one retrospectively ranked model does not imply that training data reliably identify that model as the best choice for unseen patients.

## Hyperparameter behavior

Across the 75 primary model-by-outer-fold choices, node size 60 was selected 63 times (84%), all predictors were considered at each split in 69 choices (92%), and 10 split candidates were selected in 62 choices (83%). The combination of node size 60, all predictors and 10 split candidates was the most frequent configuration for every model family: 8/15 selections for M1, 9/15 for M2, 9/15 for M3, 11/15 for M4 and 13/15 for M5.

The training searches generally preferred more regularized forests rather than very small terminal nodes. Considering all predictors also keeps the strong clinical variables available at each split. This supports a bias-variance interpretation for the course project, but these selection frequencies do not prove a universally optimal setting or independently establish biological relevance.

## Endpoint-exclusion sensitivity

The separate 646-patient run gave C-indices of 0.6406, 0.6435, 0.6453, 0.6521 and 0.6512 for M1 through M5. Relative to M2, enhancer density improved C by 0.00862 and reduced IBS by 0.00300; the joint model improved C by 0.00775 and reduced IBS by 0.00241. The gene-only model improved C by 0.00180 but worsened IBS by 0.00070.

This is a stronger enhancer-associated predictive pattern than in the primary analysis. However, it is one resampling run on an overlapping cohort, not independent replication. Removing patients changes both the cohort and its fold assignments. The stronger score cannot be attributed solely to resolving the endpoint discrepancy, and it does not override the inconsistent primary results.

## Within-cancer exploratory findings

These are predictions from the same pooled forests evaluated within each cancer, not separately trained cancer-specific models. Each fold uses a common supported time horizon and histology-specific training censoring weights. They are not directly comparable to the primary overall C-index as a decomposition of the same quantity.

| Histology | Patients / deaths / ecDNA-positive | M1 | M2 | M3 | M4 | M5 |
|---|---:|---:|---:|---:|---:|---:|
| Glioblastoma | 31 / 31 / 23 | 0.460 | 0.531 | 0.530 | 0.484 | 0.473 |
| Medulloblastoma | 91 / 16 / 12 | 0.314 | 0.598 | 0.658 | 0.604 | 0.691 |
| Esophageal adenocarcinoma | 99 / 46 / 27 | 0.523 | 0.493 | 0.487 | 0.500 | 0.475 |
| Ovarian adenocarcinoma | 105 / 97 / 30 | 0.446 | 0.422 | 0.460 | 0.422 | 0.454 |
| Pancreatic adenocarcinoma | 240 / 166 / 28 | 0.579 | 0.573 | 0.578 | 0.572 | 0.576 |
| Melanoma | 90 / 58 / 28 | 0.501 | 0.501 | 0.516 | 0.495 | 0.493 |

The most notable pattern is medulloblastoma. M3 minus M2 was approximately +0.0930, +0.0580 and +0.0269 in the three repeats. However, the same patients contribute repeatedly, there are only 16 deaths overall, and only 8, 7 and 8 held-out deaths contribute comparable pairs within the evaluation horizons. Two of the 15 fold/repeat cells have no comparable pairs, consistently across all five models. The analysis also does not adjust for medulloblastoma molecular subtype, harmonized staging or treatment. This pattern was noticed among several subgroup comparisons and must remain explicitly post-hoc.

The other cancers do not show a consistent joint-model gain. In particular, the glioblastoma joint model is worse than its CN-only comparator; this analysis does not establish that ecDNA-positive glioblastoma patients have poorer survival. Predictive concordance is also not a hazard ratio or a test of the direction of an ecDNA effect.

## What this supports and what should follow

The defensible study conclusion is that biologically richer ecDNA representations provide weak average incremental predictive gains in this selected pan-cancer cohort, with substantial context and resampling dependence. A targeted medulloblastoma cargo hypothesis and an enhancer-density sensitivity pattern merit further work, but neither currently supports a validated clinical claim.

The next analysis should address identified measurement and confounding gaps rather than search more settings for a favorable score. Resolve gene identifiers with stable IDs, evaluate a separately specified purity/ploidy/WGD-adjusted comparison, and check molecular subtype and stage before pursuing the medulloblastoma lead. Purity/ploidy/WGD fields are available for 640 of these patients; stage and treatment need careful harmonization and timing review. Independent patient data would be needed to test transportability. The located CCLE expression data and generic FANTOM5/Retain-seq resources cannot substitute for patient-matched tumor expression or enhancer activity.

## Verification and supporting files

The completed-run validator passed all four runs and all 281 frozen file hashes. A separate implementation reproduced 100 outer evaluations and 700 common-horizon evaluations and checked all 5,500 production checkpoints, selected settings, predictions and summary arithmetic. Gene and enhancer features also passed independent reconstructions. These checks support implementation correctness, not statistical significance or biological causality.

- [Model performance summary](../results/summary/model_performance_summary.csv)
- [Paired differences by repeat](../results/summary/paired_differences_by_repeat.csv)
- [Paired difference summary](../results/summary/paired_difference_summary.csv)
- [Hyperparameter selections](../results/summary/hyperparameter_selection_counts.csv)
- [Within-histology performance](../results/summary/within_histology_performance_by_repeat.csv)
- [Independent result review](INDEPENDENT_RESULT_REVIEW.md)
- [Figure book](../figures/RSF_biological_expansion_figure_book.pdf)

No ordinary fold-level significance test or confidence interval treating repeated folds as independent has been used. A small average difference is not a significant result, and a weak difference is not proof that the biological mechanism is absent.
