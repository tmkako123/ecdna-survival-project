# ecDNA biological features in random survival forests

> **Source submission copy (audit started December 7, 2026).** This folder contains code and documentation, not the raw/processed patient datasets or saved model forests described below. See [the script guide](docs/SCRIPT_GUIDE.md) for every script, its input/output contract, and full versus processed-cohort-only rerun instructions. See [the audit record](docs/AUDIT_20261207.md) for checks actually completed and remaining limits. The manifest-freezing safeguard was strengthened and auxiliary gene CN sums were made deterministic in this copy; both originals are retained under `provenance/frozen_source/`. Modeled features and numerical model definitions are unchanged. Use a new analysis root and newly generated manifest with this revised package rather than resuming old checkpoints with changed source.

An exploratory comparison of ecDNA abundance, oncogene cargo and reference enhancer architecture in survival prediction. The original study completed 5,500 production forest fits and recorded independent numerical checks. Its individual fits, predictions, raw/derived datasets, figures, and historical verification records remain in the original analysis directory, not in this source submission copy. The packaged protocol and source document that analysis; the dated audit records the separate checks performed for submission.

## Results at a glance

The biological additions produced small, inconsistent overall gains beyond maximum ecDNA CN. The joint model had the highest observed mean C-index, but improved over the CN model in only two of three repeated evaluations. Its mean improvement was +0.00144 C, with essentially unchanged probability error. This is not an established clinical prediction benefit or a significance claim.

| Model | Primary mean C-index | Primary mean IBS |
|---|---:|---:|
| M1: age, sex, cancer type | 0.6518 | 0.16406 |
| M2: M1 + maximum ecDNA CN | 0.6544 | 0.16348 |
| M3: M2 + COSMIC oncogene cargo | 0.6550 | 0.16323 |
| M4: M2 + direct enhancer density | 0.6551 | 0.16472 |
| M5: M2 + both biological features | 0.6559 | 0.16340 |

Higher C-index and lower integrated Brier score (IBS) are better. Values average the three repeated nested-CV runs, not independent cohorts. The inner-selected feature-family strategy achieved C = 0.6522 and selected the clinical-only model in 9/15 outer-training partitions. Thus the descriptively highest-scoring fixed model was not a reliably identified winner using training data alone.

The most notable post-hoc biological lead was medulloblastoma: adding gene cargo increased within-cancer C from 0.598 to 0.658 on average and in all three repeats. However, there were only 91 patients, 12 ecDNA-positive tumors and 16 deaths, with only 8, 7 and 8 deaths contributing comparable pairs across the repeated evaluations. It requires targeted independent validation. Enhancer effects were also stronger in the single endpoint-exclusion run than in the primary analysis; this overlapping-cohort result is not replication.

For the algorithms question, inner tuning preferred node size 60 in 63/75 primary choices, all predictors at each split in 69/75, and 10 split candidates in 62/75. The tuning results favored regularized forests; adding variables alone did not yield reliable predictive gains.

- [Detailed findings and interpretation](docs/RESULTS.md)
- [Six-figure PDF collection](figures/RSF_biological_expansion_figure_book.pdf)
- [Paired dumbbell figure](figures/02_paired_dumbbell_comparisons.pdf)
- [Primary and sensitivity performance table](results/summary/model_performance_summary.csv)
- [Paired comparisons across repeats](results/summary/paired_differences_by_repeat.csv)
- [Independent result review](docs/INDEPENDENT_RESULT_REVIEW.md)

## Research question and analysis scope

Does ecDNA gene cargo or reference regulatory architecture improve held-out survival prediction beyond age, sex, cancer histology and maximum ecDNA copy number?

This is a post-hoc exploratory extension of an already examined PCAWG cohort. The [protocol](docs/PROTOCOL.md), predictors and tuning grid were frozen before evaluating the expanded models, but previous analyses of these patients informed the research question. Nested cross-validation evaluates the present modeling procedures; it does not make this an independent confirmatory study. The original course-project runs are preserved separately and are not overwritten by this extension.

## Data and cohort construction

The upstream local survival-available master contains 1,739 donor records, not the entire global PCAWG cohort. The inherited histology filter keeps cancer types with both at least 10 recorded ecDNA-positive donors and an ecDNA-positive proportion of at least 10%. It does not apply a CN > 5 cutoff. One donor lacks a usable histology label and is removed before the histology-level eligibility calculation.

| Cohort step | Donors | Definition |
|---|---:|---|
| Local survival-available master | 1,739 | Starting upstream project table |
| Usable histology labels | 1,738 | One missing/blank label removed before eligibility calculation |
| Six eligible histologies | 658 | Glioblastoma, medulloblastoma, esophageal adenocarcinoma, ovarian adenocarcinoma, pancreatic adenocarcinoma and melanoma |
| Primary analysis cohort | 656 | Exclude DO33512 for missing age and DO37758 for a zero-time death |
| Endpoint sensitivity cohort | 646 | Additionally exclude the ten previously flagged endpoint-discordant donors |

The primary cohort has 414 deaths and 242 right-censored observations. Recorded ecDNA positivity is `raw_cn > 0`: 148 donors are positive and 508 have recorded zero. The endpoint sensitivity cohort has 404 deaths and 242 censored observations. All five primary models use exactly the same 656 donors; gene/enhancer annotation adds no exclusions.

The endpoint is the inherited `donor_survival_time` with `death_event` (1 = death; 0 = censored). Ten deceased donors have discordant source `_TIME_TO_EVENT` annotations. The primary endpoint is retained without guessing a correction; the separate exclusion analysis tests qualitative sensitivity. Times remain in source-reported units because the original time-unit dictionary was not independently verified.

The [cohort provenance note](references/cohort_provenance/PROVENANCE.md), [original eligibility summary](references/cohort_provenance/histology_eligibility_summary_top10_only.csv), [filter code](references/cohort_provenance/filter_by_10_percent.R) and [exclusion table](references/cohort_provenance/exclusions.csv) document these inherited decisions. [The frozen base cohort](data/raw/base/analysis_cohort.csv) is the starting point for this extension, and [the assembled cohort](data/processed/analysis_cohort.csv) adds the audited biological features.

## Fixed feature definitions

The [annotation audit](docs/DATA_ANNOTATION_AUDIT.md) gives source coverage, join rules, independent checks and limitations. Feature construction uses donor identity, recorded ecDNA status/CN and external annotations, not survival associations.

### Maximum ecDNA copy number

Let \(C_i\) be the previously derived maximum ecDNA copy number for donor \(i\). The modeled feature is

\[
X_i^{\mathrm{CN}} = \log_2(1+C_i).
\]

The columns are `raw_cn` and `log_cn`. This is a maximum-CN summary, not a count of ecDNA molecules, total amplified DNA or transcriptional activity. The extension preserves the inherited values and status calls.

### COSMIC oncogene cargo

For each donor, all source-annotated gene symbols are unioned across that donor's ecDNA-classified reconstructed features. Let \(A_{if}\) be the annotated symbol set on feature \(f\), and let \(\mathcal G\) be the fixed COSMIC Cancer Gene Census v104 GRCh37 set of 328 Tier 1/2 genes whose role contains `oncogene`. Matching is exact and case-sensitive; no alias conversion is applied.

\[
G_i = \left|\mathcal G\cap\bigcup_{f\in\mathcal F_i} A_{if}\right|,
\qquad
X_i^{\mathrm{cargo}} = \log_2(1+G_i).
\]

`cgc_oncogene_n` stores \(G_i\); `log_cgc_oncogenes` is the model variable. A gene on multiple features is counted once. The original source's canonical-oncogene labels describe a different gene set and are retained as `source_oncogene_n`, not relabeled as COSMIC counts. The Tier-1-only set has 287 genes but is not the primary model feature.

Detailed source records also retain gene CN. Descriptive dosage summaries first calculate \(c_{ig}=\max_f c_{igf}\), then sum or take the maximum over the chosen gene set. These are copy-dosage indices, not expression measurements, and are not additional predictors in M1–M5. Truncated gene annotations are retained and flagged; cargo count does not guarantee intact, expressed or functional oncogenes.

The gene sources reconcile all 148 positive donors to 241 ecDNA features and 4,208 feature–gene records. Sixty positive donors have no exact-symbol CGC oncogene match; two have explicitly no annotated genes. These are measured annotation zeros, not missing patients. Exact symbols can miss historical names: the separate audit verifies two stable-ID-supported donor mappings and identifies six further locus-compatible donor candidates. Those findings do not alter the frozen counts.

### Direct reference-enhancer density

The reference is the FANTOM5 permissive hg19 atlas, containing 65,423 unique enhancer intervals. ecDNA intervals use GRCh37/hg19. BED coordinates are zero-based and half-open; touching boundaries alone are not overlaps.

Let \(U_i\) be the genomic union of the donor's ecDNA intervals, merged within chromosome, with union length \(L_i\) in base pairs. Let \(N_i\) count distinct reference enhancer identifiers overlapping \(U_i\) by at least one base. Each enhancer is counted once per donor, including when it overlaps more than one reconstructed segment. For ecDNA-positive donors,

\[
D_i=\frac{10^6N_i}{L_i},
\qquad
X_i^{\mathrm{enh}}=\log_2(1+D_i).
\]

The corresponding columns are `direct_enhancer_count`, `direct_ecdna_union_bp`, `direct_enhancer_density_model_per_mb` and `log_enhancer_density`. Union length is not CN-weighted and need not equal the length of a physical circular molecule.

All 148 positive donors have valid direct interval annotations; two have a measured zero enhancer overlap. The approach also annotates all 35 positives without the earlier oncogene-window annotation: 33 have reference-enhancer overlaps and two have measured zero. This improves structural annotation completeness, not availability of functional enhancer assays. The old oncogene-window features could include sequence outside ecDNA and are not interchangeable with direct ecDNA overlaps.

### Zero and missing-data policy

Explicit empty source gene lists or valid ecDNA intervals with no enhancer hit yield known zero counts. Missing or invalid positive annotations must fail validation rather than silently become zero. No model-input imputation is used in the assembled cohort.

Recorded-negative donors receive structural-zero gene/count encodings. Their physical enhancer density is undefined and left blank in its descriptive field; a separate modeling field encodes zero and a flag records whether density is defined. CN is included in M2–M5, allowing the forest to distinguish recorded absence from a positive donor with low/zero annotated cargo or enhancer density. This encoding does not independently establish assay sensitivity or a true negative ecDNA call.

## Prespecified model comparisons

Age is age at diagnosis; sex and the six-level histology variable are categorical predictors. Stage, grade, treatment, purity, ploidy and WGD are not part of the present clinical baseline.

| Model | Predictors | Number of input variables | Primary comparison |
|---|---|---:|---|
| M1 | Age, sex, histology | 3 | Clinical reference |
| M2 | M1 + `log_cn` | 4 | M2 − M1: incremental CN information |
| M3 | M2 + `log_cgc_oncogenes` | 5 | M3 − M2: cargo beyond CN |
| M4 | M2 + `log_enhancer_density` | 5 | M4 − M2: reference enhancer density beyond CN |
| M5 | M2 + both biological features | 6 | M5 − M2: joint biological annotation beyond CN |

A comparison of M3/M4/M5 against M1 does not isolate the new annotation because CN also changes. Individual gene identities, dosage summaries, raw enhancer counts, total interval span and feature number are retained for audit, not screened for favorable survival associations or substituted into the five models.

## Training, tuning and evaluation

### Nested cross-validation

Three fixed primary repeats use seeds 20261113, 20271113 and 20281113. Each repeat has five outer folds and three inner folds. Folds balance the joint histology/event strata, and every model shares the same partitions within a repeat. The inner splits are created only from that outer fold's training patients. Repeat seeds change both the partitions and forest random-number streams, so the repeat spread includes resampling and algorithm variability. Fixing 500 trees reduces but does not remove forest stochasticity.

Each model independently evaluates all 18 combinations:

| Setting | Values |
|---|---|
| Terminal node size | 5, 20, 60 |
| Variables considered at a split (`mtry`) | 1, 2, all input variables |
| Random split candidates (`nsplit`) | 1, 10 |
| Trees per forest | 500, fixed |
| Split rule | Log-rank |
| Sampling | 63.2% of training rows, rounded down, without replacement |
| Parallelism within a forest | 2 threads in the frozen configuration |

Mean inner-fold Uno-style C-index chooses the hyperparameters. Exact ties prefer larger nodes, then smaller `mtry`, then smaller `nsplit`. The selected setting is refit on the entire outer-training partition and evaluated once on its held-out outer fold. Prediction receives only the declared predictor columns, not held-out outcomes.

The separate `InnerSelected` strategy also chooses the feature-set family from inner scores. Exact family ties follow the fixed order M1, M2, M3, M4, M5. Its outer predictions and metrics reuse the already fitted selected forest for the chosen family; it is not an ensemble and does not add another tuning search. Outer performance does not choose this strategy.

The expected production fit budget is 4,125 primary fits plus 1,375 endpoint-sensitivity fits, or 5,500 total. One model/outer-fold combination requires \(18\times3+1=55\) fits. The separate smoke mode uses 20 trees, two outer/two inner folds and two settings, solely to test execution; its performance is not a scientific result. The earlier project used a different tree-count decision, so its historical scores are not paired estimates for this extension.

### Metrics and time support

The primary metric is a training-weighted Uno-style concordance index: higher predicted risk should identify the earlier-death patient in a comparable pair. Equal observed times are excluded; risk differences within \(10^{-8}\) receive half credit. Event weights use the training censoring survival estimate immediately before the event, \(1/\widehat G(T_i-)^2\). These explicit tie conventions are implemented in [the metric code](src/vendor/metrics.R), rather than assumed identical to every external implementation.

IPCW integrated Brier score (IBS; lower is better) evaluates survival-probability error. It reflects both discrimination and calibration, not calibration alone. Brier scores are integrated by the trapezoidal rule over 50 equally spaced points from zero to the supported horizon and divided by the horizon.

For each training partition, the candidate horizon is the type-8 80th percentile of its observed death times. It is shortened if needed to stay before the first censoring-KM decrement below 0.10. Censoring distributions, support limits and horizons use training data only. Competing models within an outer fold use the same evaluation horizon; horizons may differ between folds, repeats and endpoint cohorts.

Primary summaries are unweighted means of the five outer-fold scores within each repeat, then the mean and range of the three primary repeat estimates. Paired differences match mode, repeat and outer fold. Positive \(\Delta C\) and negative \(\Delta\mathrm{IBS}\) favor the added-feature model. Raw forest risk scores from different fits are never pooled into a single C-index.

Secondary outputs cover apparent training minus test C-index (an optimism diagnostic), parameter selection, inner-selected family frequency, fitting time and within-histology concordance. The within-histology summary uses a common fold-specific horizon equal to the minimum supported horizon across the overall training cohort and its histology subsets; censoring weights come from the respective histology's training subset. Fold concordances are averaged using their weighted comparable-pair denominators, not by concatenating raw risk scores. Small subgroup support remains a limitation.

The endpoint sensitivity repeats the complete five-model/18-setting design once in 646 patients. Its new patient set and partitions mean it is not a paired fourth repeat of the primary analysis.

## Reproducibility

Run commands from the extension root, the directory containing `config/`, `data/`, `src/` and `docs/`, not from `docs/`. The runner does not accept an independent `--run-id`: output identity is the combination of extension root, mode and repeat.

Python feature builders use the standard library. Modeling requires R packages `randomForestSRC`, `survival`, `jsonlite` and `ggplot2`; independent enhancer validation also requires `data.table`. Figure rendering additionally uses `patchwork` and `scales`, with optional `ragg` for PNG output. Recorded package/R versions in each run's `sessionInfo.txt` and `signature.rds` are the environment reference; changing the recorded environment is not an unchanged-input resume.

### Inspect or resume an existing frozen run

This subsection applies to the original, fully populated analysis directory with its original frozen source. It does not authorize mixing revised submission source with historical checkpoints. Paths under `data/` and `results/` below describe required analysis artifacts, not files included in this source-only folder. For a new run from this package, follow `docs/SCRIPT_GUIDE.md`.

[The frozen manifest](data/manifest.csv) covers raw inputs, derived tables, configuration, model code and the protocol. Each repeat also stores a signature containing configuration, mode, repeat, donor IDs, manifest and environment. A hash/signature mismatch is an intentional stop, not a prompt to overwrite the manifest.

```sh
# Read-only checks of frozen inputs, feature sets and nested partitions.
Rscript src/validate_expansion.R --root .

# Example: resume an interrupted primary repeat 2 with unchanged inputs.
# Choose the actual unfinished mode/repeat; do not start a second worker
# for a directory already being processed.
Rscript src/run_expansion.R --root . --mode primary --repeat 2
```

Existing completed fit checkpoints are reused. Do not rerun feature builders, cohort assembly or `freeze_manifest.R` in an in-progress/completed run. Builders may regenerate metadata timestamps and source-path provenance, changing frozen hashes even when numeric features are unchanged. Do not edit frozen files to make an existing checkpoint pass. Preserve the original run and use a separate root for any rebuild, specification change or incompatible environment.

### Create a separate fresh analysis copy

The historical-copy example below starts in the original full extension directory, where `data/` exists. It is not a copy command to run inside this source-only submission folder. The script guide gives the corresponding source-package and processed-only preparation workflows.

This example copies inputs and source documents, never completed model outputs. It refuses to reuse an existing destination. It does not alter the source extension or original course runs.

```sh
# Start in the extension root. Choose a new sibling directory.
new_root="${PWD}_fresh_rebuild"
if [ -e "$new_root" ]; then
  printf '%s\n' "Destination already exists; choose a new directory."
  exit 1
fi
mkdir "$new_root"
cp -R config data docs references src "$new_root/"
cd "$new_root"

# Rebuild only inside this fresh copy, using raw snapshots copied from the original analysis.
python3 src/build_gene_features.py
python3 src/build_enhancer_features.py --stage .
Rscript src/assemble_cohort.R .

# Independent annotation checks; their reports are not model inputs.
python3 src/test_enhancer_features.py
Rscript src/validate_gene_features.R --root .
Rscript src/validate_enhancer_features.R

# Freeze after rebuilding and before any production model is started.
Rscript src/freeze_manifest.R .
Rscript src/validate_expansion.R --root .
```

For an exact frozen-input rerun rather than an input rebuild, copy the same directories to a new empty root, retain the copied manifest, skip both builders/cohort assembly/refreezing, and validate the unchanged files there. In both cases, all new fits belong to the new root. Numeric annotation reproducibility is distinct from byte-identical metadata regeneration.

### Execute the fixed production design

```sh
# Optional execution smoke test, stored separately and never summarized
# as scientific evidence.
Rscript src/run_expansion.R --root . --mode smoke --repeat 1

# Run serially as shown, or one independent worker per mode/repeat.
Rscript src/run_expansion.R --root . --mode primary --repeat 1
Rscript src/run_expansion.R --root . --mode primary --repeat 2
Rscript src/run_expansion.R --root . --mode primary --repeat 3
Rscript src/run_expansion.R --root . --mode sensitivity --repeat 1
```

All four production runs must contain `COMPLETED.csv` before final summarization. The summary script enforces that gate. The full validator reloads selected forests, checks training rows/predictors, reproduces predictions and metrics, and tests that changing or removing held-out non-predictor information cannot affect predictions; it does not fit new forests.

```sh
# Only after all three primary repeats and endpoint sensitivity finish.
Rscript src/validate_expansion.R --root . --results \
  --report results/validation/qa_report.csv
Rscript src/summarize_expansion.R .
Rscript src/validate_result_integrity.R --root .
Rscript src/describe_annotation_relationships.R .
Rscript src/render_expansion_figures.R .
```

The last two commands generate outcome-blind annotation descriptions and figures from finalized summaries, respectively. Review generated figures at readable size as well as checking their source tables. Do not run availability/rename audit scripts as though their external original-project paths were additional modeled inputs; their retained audit outputs describe a bounded local search and independent annotation review.

## Original analysis directory and output map

This map describes a populated analysis root. Patient data, model checkpoints, and historical run outputs are retained in the original project and are not bundled with this source submission.

| Location | Contents |
|---|---|
| [config](config/) | Frozen five-model configuration and enhancer definitions |
| [data/raw/base](data/raw/base/) | Inherited course cohort and master snapshots |
| [data/raw/gene](data/raw/gene/) | Source aggregate/gene-CN records and COSMIC v104 GRCh37 |
| [data/raw/enhancer_inputs](data/raw/enhancer_inputs/) | FANTOM5 reference, exact-feature manifest and 241 ecDNA BED snapshots |
| [data/processed](data/processed/) | Modeling cohorts, donor features, interval unions and overlap pairs |
| [gene data dictionary](data/processed/gene_features/gene_feature_data_dictionary.csv) | Definitions of count and dosage audit fields |
| [src](src/) | Builders, independent validators, model runner, summary and figure code |
| [results/feature_qc](results/feature_qc/) and [results/qc](results/qc/) | Annotation completeness/reconciliation, independent checks and rename evidence |
| [results/resource_audit](results/resource_audit/) | Bounded future-data inventory and clinical coverage |
| [results/primary](results/primary/) | Primary repeat directories `repeat01`–`repeat03` |
| [results/sensitivity](results/sensitivity/) | Endpoint-sensitivity `repeat01` |
| `results/summary/` | Tables generated only after all four production runs complete |
| `figures/` and `figures/source_data/` | Final PDF/PNG figures and plotted source tables |
| [references](references/) | Biological/methodological references and inherited cohort provenance |

Each production repeat retains `signature.rds`, `config.rds`, `resolved_config.json`, `files_md5.csv`, `sessionInfo.txt`, source snapshots, outer/inner fold assignments, all inner scores, outer metrics and selected-model/prediction checkpoints. `inner_selected_family_metrics.csv` records the inner-only family strategy; `COMPLETED.csv` is the completion marker.

The principal summary tables are `model_performance_by_repeat.csv`, `model_performance_summary.csv`, `paired_differences_by_repeat.csv`, `paired_difference_summary.csv`, `hyperparameter_selection_counts.csv`, `inner_selected_family_counts.csv`, `within_histology_performance_by_repeat.csv` and `runtime_summary.csv`.

## Interpretation limits

- The prevalence-based six-histology cohort is selected, not representative of all PCAWG tumors. Histology adjustment does not resolve all clinical confounding or guarantee transportability.
- Age/sex/histology is an incomplete clinical baseline: stage, grade and treatment information are not uniformly available or harmonized. CN, cargo and enhancer density are observational correlates, not causal exposures.
- Some recorded CN-zero donors lack a row in aggregate classification output. Processing-manifest coverage is not end-to-end confirmation of a negative call. This extension preserves the original status definition.
- Reference gene/enhancer annotations do not measure tumor-specific RNA, H3K27ac, accessibility, enhancer–gene contacts, BET occupancy or ecDNA segregation/hitchhiking. Counts cannot establish functional activation or a drug target.
- Strict gene symbols undercount some renamed genes; blind synonym expansion can incorrectly merge distinct loci. Truncated-gene annotations and tissue-dependent oncogene roles further limit biological interpretation.
- IPCW requires appropriate noninformative censoring. Marginal training KM weights may be inadequate when censoring depends on clinical context; nested CV does not repair that assumption.
- Outer folds overlap in training data and repeats reuse the same patients. Repeat ranges describe sensitivity to resampling and forest randomness, not population uncertainty. Do not use ordinary fold-wise significance tests or confidence intervals treating the 15 primary outer folds as independent observations.
- The largest observed outer mean is a descriptive ranking, not an unbiased validation of a newly chosen winner. A small or absent incremental gain concerns these summaries and this design, not the absence of ecDNA biology. Independent external validation would be required for a clinical prediction claim.

See the [interpretation guide](docs/INTERPRETATION_GUIDE.md) and [validation notes](docs/VALIDATION_NOTES.md) for additional reporting constraints.

## Future feature availability

The [resource availability audit](docs/NEXT_FEATURE_RESOURCES.md) records what was actually located, without changing frozen predictors. Purity, ploidy and WGD match 640 of the 656 patients. Stage/grade require histology-specific harmonization; treatment receipt/response require timing checks to avoid using post-baseline information. These are candidates for a separately specified exploratory comparison, not automatic additions to this run.

The located full RNA-expression matrix belongs to CCLE/DepMap cell lines (`ACH...` identifiers), not the PCAWG survival donors (`DO...`). No patient-matched PCAWG expression matrix or H3K27ac/accessibility assay was located in the bounded search; that is not proof that none exists elsewhere. Patient RNA features require verified donor–specimen–RNA-aliquot matching, a gene-annotation release and normalization metadata. The WGS processing manifest is a genome-data crosswalk, not evidence of matched RNA or chromatin measurements.

Versioned stable-ID gene normalization with locus checks is feasible as future work. Any revised symbol/count definition, new genomic-context adjustment or functional data integration requires a new protocol/version and separate outputs; it must not silently replace the frozen M1–M5 analysis.

## References and sharing

See [References and resource scope](references/REFERENCES.md) for the studies motivating RSF evaluation, COSMIC, FANTOM5 and ecDNA biology. Motivating references do not validate predictive performance in this cohort. [AI-assistance documentation](docs/AI_ASSISTANCE.md) records the computational assistance scope.

This is a source submission for a local research analysis, not an unrestricted public-data release. Check source terms, including COSMIC licensing, before posting raw annotations. Donor-level clinical tables, derived cohorts, predictions, QC records and saved forests can contain individual-level information and require the appropriate sharing permissions. A GitHub-style README is a documentation format, not authorization to publish those materials.
