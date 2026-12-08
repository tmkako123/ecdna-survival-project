# Independent result review: biological-feature expansion

Reviewed 2026-11-03 after all four production runs completed. This is an independent computational and interpretive audit of the saved results, **not an independent patient-cohort validation**. No model, feature, tuning grid, input, or frozen protocol was changed during this review.

## Overall judgment

The expanded annotations produce small average increases in held-out concordance, but the primary comparisons are inconsistent across repeated partitions and are not consistently supported by integrated Brier score. These results provide **weak, hypothesis-generating evidence of incremental predictive information**, not a robust improvement, a validated clinical predictor, or evidence that cargo/enhancer biology has no effect. The stronger enhancer results after endpoint exclusions and the medulloblastoma pattern are exploratory leads requiring independent data, not grounds to select a new model or subgroup retrospectively.

## Verification outcome

Both `src/validate_expansion.R --results` and the supplemental `src/validate_result_integrity.R` passed. Records are in `results/validation/qa_report.csv` and `results/validation/result_integrity_report.csv`.

- All 281 frozen input/code/protocol hashes were unchanged. Run signatures and saved source snapshots matched the frozen specification.
- Exactly four completed production runs were verified: three primary repeats, each with 656 patients and 414 deaths, and one sensitivity repeat with 646 patients and 404 deaths. The sensitivity cohort exactly removes the ten flagged patients. Primary ecDNA positivity remains 148/656.
- All 5,400 inner-fit checkpoint records and 100 selected outer forests were present, with no unfinished checkpoints. The five models used the stated predictor sets, 500 trees, selected tuning settings, log-rank splitting, and 63.2% sampling without replacement.
- Saved splits, inner-only hyperparameter selection, adaptive-family selection, held-out predictions, apparent-to-test optimism, and primary metrics reproduced. Perturbing held-out outcomes/identifiers did not alter predictions.
- A separate calculation using `survival::survfit` for censoring KM and pair-matrix concordance reproduced all 100 outer evaluations and 700 common-horizon overall/subgroup evaluations. Its arithmetic was first checked on 25 synthetic tied-time/tied-risk test cases; these were metric tests, not fitted models or scientific results.
- Final model and paired-comparison summary arithmetic passed. Separate checks reproduced all 120 within-histology aggregate rows and the hyperparameter/adaptive-family count tables.

These checks establish computational consistency and the specified separation of training and evaluation; they do not validate biological measurement accuracy, clinical transportability, or all statistical assumptions.

## Primary prediction results

Values are averages of the five outer-fold scores within each repeat, then averages across the three repeats. Higher Uno C and lower IBS are better.

| Model | Mean Uno C | Mean IBS |
|---|---:|---:|
| M1: clinical | 0.651823 | 0.164056 |
| M2: clinical + ecDNA CN | 0.654413 | 0.163477 |
| M3: M2 + oncogene cargo | 0.655012 | 0.163227 |
| M4: M2 + enhancer density | 0.655107 | 0.164720 |
| M5: M2 + both annotations | 0.655852 | 0.163400 |
| Inner-selected family | 0.652201 | 0.164293 |

| Prespecified comparison | Mean delta C | Repeat delta-C range | Repeats with higher C | Mean delta IBS |
|---|---:|---:|---:|---:|
| M2 minus M1 | +0.002590 | -0.002941 to +0.008670 | 2/3 | -0.000579 |
| M3 minus M2 | +0.000599 | -0.002509 to +0.004864 | 1/3 | -0.000250 |
| M4 minus M2 | +0.000694 | -0.003677 to +0.004916 | 2/3 | +0.001243 |
| M5 minus M2 | +0.001439 | -0.004210 to +0.006398 | 2/3 | -0.000077 |

M5 has the highest observed mean C, but its improvement over M2 is only about 0.144 C-index percentage points, changes sign across repeats, and is accompanied by a very small average IBS reduction. M3 has the lowest mean IBS but improves both C and IBS in only one of three repeats. M4's slightly higher mean C is accompanied by worse mean IBS. No annotation model provides a consistent advantage across both metrics and all three repeats.

The inner-selected strategy chose M1 in 9/15 outer folds, M2 in 3/15, M3 in 1/15, M4 in 2/15, and M5 in 0/15. Its outer mean C, 0.652201, is below fixed M2's 0.654413. This is the relevant descriptive result for the prespecified adaptive selection strategy; declaring M5 the superior model from its highest outer mean would introduce selected-winner bias.

## Tuning and optimism

Among the 75 primary outer forests, node size 60 was selected 63 times, all-predictor `mtry` 69 times, and `nsplit = 10` 62 times. M5 selected the exact combination node size 60 / all six predictors / `nsplit = 10` in 13/15 folds. The preference for larger terminal nodes is a reproducible feature of this search, but does not authorize expanding the grid after inspecting these results. Stable tuning is not equivalent to demonstrated incremental predictive value.

Mean apparent-to-test C gaps are approximately 0.029–0.034 across fixed primary models. These are descriptive optimism measurements, not uncertainty intervals or tests for the much smaller between-model differences.

## Endpoint sensitivity

In the 646-patient sensitivity run, C is 0.640576, 0.643474, 0.645275, 0.652096, and 0.651227 for M1–M5, respectively. Relative to M2, M3 gains +0.001801 C but worsens IBS by +0.000705; M4 gains +0.008622 C and improves IBS by -0.003003; M5 gains +0.007753 C and improves IBS by -0.002406.

The enhancer findings are more favorable here, but this is one changed cohort and one changed partition, not a paired estimate of the effect of correcting ten endpoints. It does not override the small, unstable primary differences. The adaptive strategy remains near M1 (C = 0.640603) and selected neither M4 nor M5 in this sensitivity run.

## Within-histology findings and sparse medulloblastoma support

The following are descriptive averages of the three repeat-level within-histology C estimates. Each repeat estimate weights its evaluable folds by their concordance-pair denominator; raw risk predictions from different forests are never pooled.

| Histology | M2 | M3 | M4 | M5 |
|---|---:|---:|---:|---:|
| CNS-GBM | 0.530765 | 0.529927 | 0.484280 | 0.473304 |
| CNS-Medullo | 0.598316 | 0.657618 | 0.604071 | 0.690924 |
| Eso-AdenoCA | 0.493018 | 0.487371 | 0.499629 | 0.475265 |
| Ovary-AdenoCA | 0.422415 | 0.459706 | 0.421969 | 0.453831 |
| Panc-AdenoCA | 0.573275 | 0.577539 | 0.571570 | 0.575955 |
| Skin-Melanoma | 0.500965 | 0.515574 | 0.495497 | 0.492788 |

There is no uniform within-histology benefit. For example, M4 and M5 are below M2 in CNS-GBM in all three repeats. Several other histology/model scores remain near or below 0.5. Such small, heterogeneous subsets do not support a pan-histology claim, and subgroup inspection creates additional exploratory multiplicity.

Medulloblastoma is the most conspicuous lead: M1's mean C is 0.314347, rising to 0.598316 for M2 and 0.657618 for M3. The M3-minus-M2 repeat differences are +0.093029, +0.057991, and +0.026887. M5's mean is 0.690924, but its differences versus M2 are +0.138307, +0.152713, and -0.013197, positive in only two repeats.

This apparent pattern is sparse, not validated. The medulloblastoma subgroup contains 91 patients but only 16 deaths. Directly combining each saved outer assignment with its training-derived common horizon gives:

| Primary repeat | Held-out deaths contributing a concordance comparison | Evaluable folds | Mean common horizon |
|---|---:|---:|---:|
| 1 | 8 | 4/5 | 544.48 |
| 2 | 7 | 4/5 | 542.12 |
| 3 | 8 | 5/5 | 535.84 |

A contributing death occurs by its fold's common horizon and has at least one later-observed patient in that held-out histology/fold. These are largely the same patients rearranged across folds, not three independent replications. Across primary folds the common horizon ranges from 483 to 579 source-reported time units; no day/year conversion is assumed. Two repeat/fold cells have no medulloblastoma comparable pairs, each affecting all five models.

The common-horizon analysis uses histology-specific training censoring KM within histology, versus overall training KM for overall scores. Primary overall evaluation also uses a longer horizon. Therefore the subgroup scores cannot be subtracted from primary overall C to quantify a pure between-histology contribution. This exploratory lead should not be used to select a subgroup-specific predictor from these data.

## Limits on interpretation

The protocol was frozen for this extension, but the dataset had already been inspected: this remains a post-hoc exploratory study. Repeats and overlapping folds are dependent; repeat ranges describe split sensitivity, not confidence limits or population uncertainty. No formal p-values or ordinary independent-fold tests were used. External replication is absent, and the six selected histologies do not represent all PCAWG cancers. Stage and treatment are absent from the clinical reference. Marginal censoring assumptions, historical negative-call provenance, structural-zero encodings, and gene/enhancer annotation limitations remain.

FANTOM5 overlaps measure reference annotation density, not patient-specific enhancer activity, contacts, causal regulation, or functional hitchhiking. Computational validation cannot turn the observed prediction differences into mechanistic or causal evidence. Likewise, summed saved per-fit timings are not end-to-end elapsed runtime, particularly with concurrent or resumed runs.

**Defensible conclusion:** the current fixed models show at most small and inconsistent overall gains beyond ecDNA CN; endpoint sensitivity and sparse medulloblastoma patterns motivate independent follow-up, not a claim of established added predictive value.
