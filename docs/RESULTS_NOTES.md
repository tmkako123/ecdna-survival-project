# RSF analysis results

## Main conclusion

Maximum ecDNA copy number did not add a meaningful observed improvement in held-out survival prediction beyond age, sex and cancer type in this cohort. Removing ten patients with conflicting endpoint annotations did not reveal a benefit. The stronger finding for the algorithm project is that RSF settings interact: more detailed trees and more extensive split searches were not consistently more accurate.

The simulations provide an important qualification. The method can recover a strong copy-number effect that acts broadly across patients. At the prespecified matched parameter setting, a signal restricted to one cancer context did not produce a clear overall improvement. Thus, the real-data result is not simply evidence that the software cannot learn a CN signal, but it also does not rule out weaker or context-specific biology.

## What was run

| Analysis | Patients or realizations | Forest fits |
| --- | --- | ---: |
| Primary five-outer/three-inner nested CV | 656 patients, 414 deaths | 550 |
| Controlled simulations | Three mechanisms, 20 realizations each | 1,140 |
| Endpoint sensitivity nested CV | 646 patients, 404 deaths | 550 |
| Total | Excludes engineering tests and pilot | 2,240 |

Both model versions use the same RSF algorithm. The clinical model uses age, sex and histology. The extended model adds `log2(1 + maximum ecDNA copy number)`. Within each outer training set, the inner folds choose among 18 settings. Outer test patients do not take part in that selection. Forests contain 100 trees, fixed by the prior synthetic-outcome pilot. These analyses test the copy-number feature, not every aspect of ecDNA architecture.

## Patient prediction results

| Cohort | Model | Mean held-out C-index | Mean integrated Brier score |
| --- | --- | ---: | ---: |
| Primary | Clinical | 0.650637 | 0.162329 |
| Primary | Clinical plus ecDNA | 0.650860 | 0.162266 |
| Endpoint sensitivity | Clinical | 0.659841 | 0.163589 |
| Endpoint sensitivity | Clinical plus ecDNA | 0.651918 | 0.165192 |

The C-index asks whether the model correctly orders patients by risk for comparable survival pairs, with censoring adjustment. Higher is better; 0.5 is chance-level ranking. A value around 0.65 is not “65% of patients classified correctly.” The integrated Brier score assesses survival-probability error over the evaluation interval; lower is better, and it is not a percentage error.

In the primary analysis, adding CN changed C by **+0.000223** and IBS by **-0.000063**. Those are negligible observed changes. Three folds improved and two worsened on each measure. The model fitted the training observations somewhat better after CN was added, but that improvement did not carry over to new patients: the mean apparent-training C rose from 0.672953 to 0.681977 while held-out C stayed near 0.651.

The sensitivity analysis excludes ten deceased patients whose alternative time annotations conflict with the primary endpoint. C changed by **-0.007923** and IBS by **+0.001603** after adding CN; only two of five folds improved. One fold contributed about 80% of the net C decrease. This is not convincing evidence of a stable harmful modeling effect, and certainly not evidence that ecDNA is protective or harmful biologically. The useful conclusion is that removing the ambiguous records did not turn the primary near-zero gain into a benefit.

The sensitivity analysis regenerates folds after exclusions. Differences between the primary and sensitivity results therefore reflect changes in both patients and training/test partitions. Fold means are descriptive, not five independent studies, and no fold-wise significance test or equivalence claim is made.

Sources: [held-out performance](../results/combined_review/heldout_performance_summary.csv), [paired differences](../results/combined_review/paired_model_differences.csv), [added-value summary](../results/combined_review/added_value_summary.csv). Figures: [held-out comparison](../figures/combined_review/01_heldout_model_comparison.png) and [fold-specific changes](../figures/combined_review/02_ecdna_added_value_by_fold.png).

## Cancer type accounts for part of the apparent predictive performance

At the same supported time horizons, the primary clinical model had pooled C of **0.6340**, compared with weighted within-histology C of **0.5366**. With ecDNA added, the corresponding values were **0.6328** and **0.5244**. The sensitivity analysis showed the same broad pattern: pooled ranking was better than ranking patients with the same cancer type.

In ordinary language, the forest is better at recognizing that patients with different cancer types have different prognoses than at distinguishing risk among patients who already share a cancer type. This is consistent with cancer-type case mix contributing substantially to performance. It is not a mathematical decomposition of how much variance cancer type explains: the pooled and within-cancer measures use different patient pairs and censoring estimates. Within-cancer estimates are also unevenly supported and dominated by pancreatic-cancer pairs.

These common-horizon values are secondary results at earlier horizons, not replacements for the main C-index table. Source: [common-horizon comparisons](../results/combined_review/common_horizon_summary.csv). Figure: [pooled versus within-cancer ranking](../figures/combined_review/04_common_horizon_pooled_vs_within.png).

## What the simulations tell us

The simulations keep the observed covariates but generate artificial survival outcomes. We therefore know which variables genuinely affect survival and can compare predictions with the true survival curves. The comparison below was specified in advance: nodesize 20 and nsplit 10, with all predictors eligible at a split in each model (mtry 3 for clinical, 4 for clinical plus CN). It does not select the best test-performing full model after seeing the results.

| Assumed mechanism | Mean C change after adding CN | Mean oracle survival-curve error change | Realizations with lower oracle error |
| --- | ---: | ---: | ---: |
| No additional CN effect | +0.001150 | +0.000895 | 2/20 |
| Smooth CN effect across patients | +0.058444 | -0.012135 | 20/20 |
| CN effect restricted to Skin-Melanoma | +0.003660 | +0.000182 | 12/20 |

Positive C changes and negative error changes favor adding CN. Oracle error compares predicted and known true survival probabilities, rather than treating a noisy observed outcome as the truth.

When CN truly mattered broadly, the forest learned useful information. C rose from about 0.5972 to 0.6557. Mean oracle error fell from 0.019330 to 0.007195, approximately **63% lower**, and all 20 realizations improved on C, IBS and oracle error. When CN had no direct effect, adding it increased oracle error by about 14%, even though C changed very little. This shows why ranking and probability accuracy should both be inspected.

The context-specific mechanism was harder to detect using overall-population performance. Its Monte Carlo intervals crossed zero for all three matched-model changes; the oracle-error interval was **-0.000393 to +0.000758**. Only 28 of the 656 covariate records are both Skin-Melanoma and CN-positive, so the imposed extra effect is concentrated in a small subset. This does not prove that every parameter setting fails, that the effect is intrinsically undetectable, or that the real patients have this mechanism. It shows a limitation of this particular global evaluation and matched configuration.

These intervals describe variability across synthetic outcome realizations, conditional on the fixed covariates and assumed mechanisms. They are not confidence intervals for a biological effect in patients. Sources: [matched simulation differences](../results/combined_review/simulation_matched_model_differences.csv) and [Monte Carlo summary](../results/combined_review/simulation_matched_model_summary.csv). Figure: [known-mechanism comparison](../figures/combined_review/03_simulation_matched_added_value.png).

## Hyperparameter findings

`nodesize` controls how finely trees can divide patients. `mtry` controls how many predictors compete at a split. `nsplit` controls the number of candidate splits searched. Their effects depend on one another.

In the primary patient analysis, nodesize 60 was selected for nine of the ten final outer-fold models. However, the combination **60/all predictors/10 split candidates** had the best average inner-fold concordance, while **60/1/1** had the worst. Averaging over the other settings, nodesize 20 was slightly better than 60. Therefore, “larger nodes are always better” is not supported. The interaction is visible in [the parameter-effects figure](../figures/full_v1/01_inner_parameter_effects.png).

Across the simulations, **10 of 15 prespecified parameter contrasts passed Holm family-wise correction**. Nodesize 5 produced more true survival-curve error than nodesize 60 under all three mechanisms. Nodesize 20 outperformed 60 on average under the smooth and context-specific mechanisms. Mtry 2 outperformed 4 on average under all mechanisms. Searching ten rather than one split candidate worsened oracle error under the null; its average smooth/context effects were not significant after correction. These are algorithmic findings under synthetic assumptions, not significant ecDNA discoveries in real patients.

The most computationally expensive settings were not necessarily the most accurate. The [accuracy–runtime figure](../figures/full_v1/03_accuracy_runtime_tradeoff.png) shows several expensive, small-node configurations with worse error than cheaper alternatives. The displayed frontier is descriptive for this computer and workload, not a universal optimal-setting recommendation. Source: [prespecified simulation contrasts](../results/full_v1/simulation_parameter_contrasts.csv).

## Verification and scope

The combined audit passed **153/153 checks**. Every eligible patient appears exactly once in held-out predictions for each model. All expected fits and parameter grids are present. Reconstructed simulation endpoints reproduce saved event/censoring counts for all 60 realizations. Selected saved models reproduce their recorded scores, and original data and course documents remain unchanged.

The central biological claim is not strengthened by a positive survival-prediction result here: there is no reproducible added benefit demonstrated for this CN feature. The methodological result is more informative. Flexible forests can recover a broad known signal, but performance depends on the tuning combination, evaluation metric and concentration of the signal in a small subgroup. A near-zero overall predictive gain does not establish absence of biological action.

Important limits are the selected six-histology cohort, one five-fold outer split scheme, a limited 100-tree pilot decision, marginal censoring assumptions for pooled metrics, and the absence of external validation. These are results notes for understanding and reproducibility, not the course's final written report.
