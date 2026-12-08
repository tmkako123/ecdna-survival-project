# Inherited cohort provenance

These small source/QC snapshots were copied on 2026-11-03 to document upstream cohort selection without depending on absolute paths in the final package. They are supporting provenance, not new modeling inputs, and were not added to or substituted into the frozen model manifest.

## Cohort flow

The local upstream `master_rsf_dataset_with_Feature_max_max_copy_number.csv` contains 1,739 records. A read-only check of its `histology_abbreviation` column found one missing/blank label. The original filter removes that record before calculating eligibility. Consequently, the [histology summary](histology_eligibility_summary_top10_only.csv) accounts for 1,738 donors; the six rows marked `eligible` sum to 658. Eligibility requires both at least ten ecDNA-positive donors and at least 10% positivity within histology; there is no CN > 5 filter.

[The course exclusion table](exclusions.csv) removes DO33512 (missing age) and DO37758 (zero survival time), both recorded deaths. [The course count table](cohort_counts.csv) records 656 primary patients, 414 deaths, 242 censored observations and the 646-person endpoint-sensitivity cohort. [The course preparation code](course_data_preparation.R) documents the eligibility/endpoint checks. The extension imports the already frozen 656-person cohort rather than rerunning upstream project selection.

The upstream master is not duplicated in this small provenance folder. Its SHA256 at verification was `254b136114e8e8f2b863bd5d43d4d414bdc3929e789753a156b522d3608c2c0a`. Its 1,739 rows represent the local survival-available table, not the entire global PCAWG population.

## Copied source files

| Packaged file | Original basename | SHA256 |
|---|---|---|
| [filter_by_10_percent.R](filter_by_10_percent.R) | `filter_by_10%.R` | `3b75dbbe3aeaefbcb23a633dfa4fb4f8eac6d1b641263268da98fefa529192d3` |
| [histology_eligibility_summary_top10_only.csv](histology_eligibility_summary_top10_only.csv) | Same | `75f49fa42ec4e9aeee12e464beb544eabb123954aebfbb9aa9438291d607b262` |
| [exclusions.csv](exclusions.csv) | Same | `9de70e68950f00052c05f4b3e41fd3d45b2824183d587e9b201a2d5caa084c7a` |
| [cohort_counts.csv](cohort_counts.csv) | Same | `c2c5fd78322be7b3463a5a5f9cc5fa46577ce66c07ce1e0d648e6e5df21581eb` |
| [cohort_by_histology.csv](cohort_by_histology.csv) | Same | `0a5132b4daa20fa7e2375b6aad928af31f30de2dc0a1e5ac5a0c0e8b745b158f` |
| [course_data_preparation.R](course_data_preparation.R) | `src/data.R` | `e710b5b6974213897faa07a955c512b8a8aa85d2f4f20d436d2dcb86c03e0952` |

The filter, eligibility summary and inspected upstream master originated from the local `Project_PCAWG/random_survival_forest/feature_max_cn_master_rsf_file_creation_with_mild_threshold` directory. The course code and QC tables originated from `Project_2_2026/src/` and `Project_2_2026/results/data_qc/`, respectively. The copied filter's relative input filename and original code are preserved verbatim; it is retained for inspection and is not part of the extension's rerun commands. The full original projects remain untouched.

These provenance documents contain donor identifiers and are subject to the same sharing review as other patient-level project QC.
