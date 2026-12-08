# Biological feature expansion of the PCAWG survival-forest experiment

Protocol frozen on 2026-11-03 before evaluating the expanded models. This is a **post-hoc exploratory extension** of an already inspected dataset, not an independent validation study or a search for statistical significance.

## Question

Does ecDNA cargo or regulatory architecture improve held-out survival prediction beyond age, sex, cancer histology and maximum ecDNA copy number?

## Fixed model comparisons

| Model | Predictors | Biological question |
|---|---|---|
| M1 | Age, sex, histology | Clinical reference; stage and treatment are not included |
| M2 | M1 + log2(1 + maximum ecDNA CN) | Does the amount of amplification add information? |
| M3 | M2 + log2(1 + unique COSMIC oncogene count on ecDNA) | Does cancer-gene cargo add information beyond CN? |
| M4 | M2 + log2(1 + unique FANTOM5 enhancer overlaps per Mb of ecDNA interval union) | Does regulatory-region density add information beyond CN? |
| M5 | M2 + both added features | Do the two annotations jointly add information? |

The externally defined COSMIC v104 GRCh37 oncogene set uses Tier 1/2 genes with an oncogene role, exact symbols, and no unverified alias expansion. Union counts avoid counting a gene carried on multiple ecDNA features twice. The FANTOM5 reference and ecDNA intervals are GRCh37/hg19. Intervals are merged within donor/chromosome; each reference enhancer is counted once per donor. Density divides this count by the physical interval-union length in megabases. These are reference-annotated regions, **not patient-specific enhancer activity, H3K27ac, enhancer–gene contacts or proof of functional hitchhiking**.

Source oncogene counts, gene-level copy-number summaries, enhancer counts, total ecDNA span, feature number and overlap tables are retained as audited descriptive features, not screened for survival association or substituted into models after seeing their results. Additional feature models would require a new explicitly exploratory protocol/version.

## Cohort and limitations

The same 656 patients are compared in all five primary models (414 deaths; 148 ecDNA-positive under the existing CN>0 definition). The inherited six-histology restriction was based on ecDNA prevalence, not all-PCAWG representativeness. It excludes rare/low-prevalence histologies. No additional patient is dropped for gene/enhancer availability. Genuine no-cargo or no-overlap positives are zero; unavailable annotations must fail validation, not silently become zero. Recorded ecDNA-negative patients receive structural zero encodings, including density (which is mathematically undefined without ecDNA). CN remains in M2–M5 to help distinguish absence from low-density positive ecDNA.

Original negative-call provenance has a limitation: some CN-zero donors have no row in the aggregate classification output; most occur in the successful processing manifest, but processing success is not end-to-end confirmation of a negative call. This expansion preserves original status rather than relabeling these donors. Maximum CN, cargo and density are observational correlates, not causal exposures. Survival time is reported in source units; no unsupported day/year conversion is used.

## Training and evaluation

Three fixed repeated 5-fold outer / 3-fold inner nested-CV partitions; all models share each partition. Histology and event status balance folds. Each model independently searches 18 settings: terminal node size 5/20/60, mtry 1/2/all predictors, and nsplit 1/10. Forest size is fixed at 500 trees, using log-rank splitting and 63.2% sampling without replacement. The previous analysis used a different tree-count decision; historical C-index values are not paired comparisons with this extension. Primary comparisons are within the present run.

Inner-CV mean Uno C-index selects hyperparameters. Exact ties prefer larger nodes, then smaller mtry and nsplit. The separate adaptive strategy selects both model family and parameters using inner scores, with simpler model family as the exact-family tie rule. Outer scores never select that strategy. No preprocessing uses held-out outcomes. No feature identity is selected by survival associations.

Primary output: mean fold Uno C within each repeat and paired differences M2−M1, M3−M2, M4−M2 and M5−M2. Secondary: IPCW integrated Brier score (lower is better), training-to-test optimism, within-histology C, parameter selection stability and runtime. Censoring weights and supported evaluation horizon are estimated in training data; paired models use the same horizon. Marginal censoring KM assumes censoring independence from survival; conditional/histology censoring limitations remain. Raw forest risk values from different fitted forests are not pooled into one C-index.

Three repeat estimates describe split sensitivity; they are not independent cohorts. There will be no ordinary t test or confidence interval treating the 15 overlapping folds as independent. The three values/range are descriptive, not population uncertainty. The highest observed outer mean is descriptive, not an unbiased selected-winner estimate. More features and more tuning can worsen prediction; every fixed model is reported regardless of outcome.

## Sensitivity and reproducibility

Repeat the same five models and full tuning grid once after excluding the ten previously flagged endpoint-discordant patients (n=646). This is not directly paired to the 656-person analysis because patients and folds change. It tests whether the overall conclusion is qualitatively robust. Smoke testing uses 20 trees, two outer/two inner folds and two settings solely to verify the pipeline; smoke metrics are not scientific results.

Expected production fits: 4,125 primary + 1,375 endpoint sensitivity = 5,500. Every source file, derived table, model configuration, per-repeat partition, selected forest, prediction and evaluation is retained. MD5 provenance signatures reject stale checkpoints; input feature builders also record source SHA256 hashes. Original course-project runs remain unchanged.

## Biological and methodological references

- Ishwaran et al. (2008), random survival forests: https://doi.org/10.1214/08-AOAS169
- Andersson et al. (2014), FANTOM5 enhancer atlas: https://www.nature.com/articles/nature12787
- Hung et al. (2021), ecDNA hubs and cooperative oncogene regulation: https://www.nature.com/articles/s41586-021-04116-8
- Cis and trans regulatory mechanisms of extrachromosomal DNA segregation (2026): https://www.nature.com/articles/s41556-026-01982-0
- Cawley and Talbot (2010), model-selection bias: https://www.jmlr.org/beta/papers/v11/cawley10a.html

These references motivate annotation and validation choices; none validates predictive performance in this cohort.
