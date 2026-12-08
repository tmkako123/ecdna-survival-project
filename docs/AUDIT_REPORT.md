# Source-code audit and submission packaging

Audit started December 7 and completed December 8, 2026. The original project was
reviewed read-only. Fresh analyses, figure builds and tests ran in separate local
workspaces. Corrections were applied to this submission copy, not to the historical
code or results in the parent project.

## Scope and conclusion

The original review covered the copy-number study, the later five-model biological
extension, annotation builders/validators, final report figures, and optional
presentation code. The current package contains the analysis and figure-plotting
scripts, configurations, tests and documentation. On December 8, 2026, the plotting
folder was renamed from `report_draft_v2` to `figure_plotting`, and the optional
`presentation/` slide-deck folder was removed at the owner's request. Its eight
scripts and README are no longer included. Historical deck checks below describe
the earlier audit. Duplicate historical run snapshots, donor-level datasets and
predictions, and saved forests are also excluded.

All 7,740 production forest fits were rerun: 2,240 for the original study and
5,500 for the biological extension. Available historical numerical result tables
matched the fresh results exactly, excluding runtime. Raw annotation reconstruction
reproduced every modeled feature exactly. The final saved-result checks are
specified below. No change to the reported model-performance estimates was needed.

The review found reproducibility and documentation defects, described below.
There is no claim that testing proves the absence of every possible error. The
specific checks, scope of reruns and unavailable raw inputs are recorded so a
reviewer can assess what the evidence supports.

## Corrections made in the submission copy

| Finding | Correction and verification | Effect on reported estimates |
|---|---|---|
| The extension manifest freezer guarded primary runs only; a started smoke-only or sensitivity-only root could be refrozen. | The guard now checks all run modes. Four regression cases demonstrate safe behavior. The original script is retained under extension `provenance/frozen_source/`. | No model/metric logic changed. Historical hashes remain historical; new runs need a new manifest. |
| The combined supplementary renderer assumed its output folder already existed. | It creates the directory and preserves its numerical validation/input-integrity receipts. Tested in a clean output directory. | Layout/output handling only. |
| Presentation scripts depended on an unconditional macOS font path (historical audit; scripts subsequently removed). | Added installed-font lookup and fallback support. Full macOS deck build and explicit DejaVu Sans resolution/measurement passed before removal. | Illustrations/text layout only; full Linux execution was not tested. |
| Slide-builder header/prerequisites described an older 15-slide build (historical audit; scripts subsequently removed). | Documentation was corrected to describe the 18-slide deck and asset-generation steps before removal. | Documentation only. |
| Export metadata did not cover the final combined biological Figure 5. | Added a validator using the current figure manifest; all current biological exports are checked. | Export checking only. |
| The legacy export validator had an undocumented write and brittle argument handling. | Documented its JSON output and added an argparse interface for root/override paths. | Validation interface only. |
| Supplemental synthetic endpoint reconstruction read rounded processed covariates while aiming to reproduce the original generating process. | The active postprocessor now rebuilds exact predictors from the raw master using frozen preprocessing. A regression test compares the exported CSV text with a direct raw reconstruction and perturbs a temporary processed predictor. | The fit metrics and report tables are unchanged; auxiliary endpoint reconstruction is now exact to the intended process. The original postprocessor is retained under `provenance/original_postprocessing/`. |
| Auxiliary gene copy-number sums iterated over an unordered Python set, causing last-digit differences across runs/hash seeds. | The active builder orders identifiers and uses `math.fsum`; a regression test runs a synthetic fixture with three Python hash seeds. The historical builder is preserved as provenance. | Audit-only sums changed at approximately 1e-14 scale. Modeled distinct oncogene counts and all M1–M5 predictors are unchanged. |
| Code, data requirements and historical versus current layouts were scattered across folders. | Added the complete root script inventory, data/software/run guides, independent validators, code provenance and package checksums. Historical READMEs are labeled as such. | Documentation/packaging only. |

`SOURCE_PROVENANCE.csv` identifies every unchanged, corrected and newly added
R/Python file with SHA-256 checksums and its original relative path. Frozen
numerical model code, the metric definitions, modeled feature definitions, CV rules, seeds
and statistical comparisons were preserved.

## Original copy-number study

The five original data, metric, simulation, forest-integration and summary test
suites passed. A fresh 29-fit engineering smoke run and a fresh nine-fit pilot
completed; the pilot again selected 100 trees. Both scientific runs were executed
from the unchanged source: 1,690 full-run fits plus 550 endpoint-sensitivity fits.

Available historical tables were compared with regenerated tables, excluding
machine-dependent fit time. The primary and sensitivity inner scores, held-out
performance, 1,140 simulation rows, 15 simulation parameter contrasts and pilot
summaries matched exactly. All 153 completed-run postprocessing checks passed.

The independent saved-result validator passed 1,551 checks on the new complete
runs. It verified all 20 selected outer forests, their held-out predictions and
C/IBS, training data, apparent-training C/optimism, and prediction independence
from held-out IDs/outcomes. It checked all 1,140 simulation checkpoints and
reconstructed all 60 outcome realizations/horizons. No numerical tolerance was
relaxed to make these checks pass. The 14 frozen model/configuration/test files
remain byte-identical to the original production source.

### Precision finding during independent replay

A new replay check initially found an apparent-training C-index difference of
approximately 0.0000217. This was traced to reading the transformed original-study
cohort back from CSV. In the investigated fold, 106 `log_cn` values differed from
their in-memory originals by at most 5.33e-15; 13 of 524 training risk predictions
changed because tiny shifts can cross exact tree split thresholds.

Reconstructing predictors from the raw master with the frozen preprocessing
function restored the training score exactly (0.67846645700672592). Live and
serialized forest predictions agreed when given the same exact predictors. The
new independent validator was corrected to rebuild the in-memory values without
writing data. The original analysis runner already used those values. The
supplemental synthetic-endpoint exporter had the same CSV-rounding issue and was
corrected in the submission copy. Its 153 postprocessing checks and new precision
regression test passed; model fits and historical report estimates are unchanged.
This distinction is documented in DATA_INPUTS.md and the core guide.

## Biological extension

Five interval unit tests, gene-feature self-tests, and four manifest-guard
regression cases passed. A separate 50-fit extension smoke run passed. The
processed-only workspace helper was tested in a new destination, checking copied
cohort hashes, feature transforms, fold separation and manifest construction.

All 5,500 production forests completed in the three primary repeats and the
endpoint sensitivity run. Fresh results matched eight historical tables exactly:
5,667 rows and 76,895 numeric values, excluding runtime. This includes all 5,400
inner-evaluation rows, 80 paired fold-comparison rows, model/IBS summaries,
within-cancer scores and family-selection results.

The saved-prediction/leakage validator passed for all 100 new outer forests,
including predictor-only and outcome/ID-perturbation checks. The independent
integrity validator checked all production fit records and 700 common-horizon
evaluations, and reconciled the summary arithmetic.

After the raw inputs downloaded, all 281 original frozen-manifest hashes passed.
An independent raw reconstruction passed 29 gene checks and enhancer validation
for all 656 donors. Twelve derived CSV tables were reconciled, and every modeled
cohort field was exactly reproduced. The maximum auxiliary gene-CN sum rounding
difference was 9.95e-14; the deterministic-summation correction and three-hash-seed
regression test are documented above. These auxiliary values are not predictors.

These numerical reruns use the exact frozen processed feature tables and the
original model specifications/seeds. Their newly generated manifests list only
files actually present. They are explicitly labeled numerical reruns, not complete
reconstruction of the raw genomic annotations.

## Figures and historical presentation checks

The current report uses original Figures 1–4, combined biological Figure 5 and
combined supplementary Figure S1. All of their plotting source and dependencies
are accounted for in the package; individual-level cohort inputs remain external.

| Executed check/build | Observed result |
|---|---|
| Publication figures | Seven figures; 19 checks passed |
| Biological report figures | 76 arithmetic/integrity checks passed |
| Combined supplementary figure | 19 checks passed; clean output-directory build passed |
| Earlier presentation figure book | 12 figures; 44 R checks and 136 Python export checks passed |
| Talk result panels (before slide-deck removal) | Eight panels rebuilt |
| Drawing/equation prerequisites and PowerPoint (before slide-deck removal) | All prerequisite scripts ran; 18-slide deck built with notes |
| Final combined Figure 5 and S1 | Rendered and visually inspected |

The optional deck was rebuilt during the original audit to check execution and asset completeness;
this was not a new full visual review of every slide. Alternate-font resolution
was tested, but an entire Linux presentation build was not performed. The deck
code is no longer distributed. The separate 12-figure landscape figure-book
renderer remains under `src/postprocessing/`; it is a scientific figure exporter.

## Remaining verification limits

At the start of review, many original archived model/checkpoint files and raw
annotation files were macOS iCloud placeholders. Their filenames were present but
their contents were not locally readable. The original-study archival validator
therefore stopped at its availability check; three locally cached original forests
were independently verified. Fresh full numerical reruns provided a separate
execution/reproducibility check without pretending that every old checkpoint had
been read.

Raw biological inputs were initially cloud-only too. Targeted iCloud downloads
recovered all remaining annotation inputs during the audit. All 281 original
frozen-manifest hashes then passed, and raw gene/enhancer reconstruction could be
checked independently in a fresh directory. Initial availability failures are
retained as historical diagnostic logs, not counted as successful checks.

The model design's scientific assumptions and limitations remain those documented
in the protocol and interpretation guide. Reproducing code does not create an
independent patient cohort or verify the underlying clinical annotations.

## Package checks and evidence

The original 70-source audit included the eight subsequently removed slide-deck
scripts. The current package has 62 R/Python sources (46 R and 16 Python), with
every script listed in the main README. The data-free algorithm suites passed
during the original audit. Seven
workspace-helper regression tests check overwrite protection, input handling,
virtual-environment exclusion and the distinction between fresh output directories
and restored archives. Eight manifest-checker tests reject empty, incomplete,
duplicated, changed and unsafe-path manifests and verify cache exclusion.

The package includes a complete SHA-256 file manifest and source provenance map.
The final distribution was checked against the manifest before and after copying
to the requested project folder. The packaged CSV schema/archive scan found no
patient-level cohort/prediction tables or serialized model/data archives.

The package's `audit/` directory contains concise execution receipts and
environment records. Full new model outputs and raw console logs remain in the
separate local audit workspace, outside this source-only submission. The final
package contains no archived model objects or patient-level output tables.

## December 8 layout update

The current 62 source files passed a fresh syntax check after the plotting-folder
rename and slide-deck removal. The renamed biological and supplementary plotting
commands were executed in a separate copy with the required cohort inputs. Their
76 and 19 numerical/input-integrity checks passed, and four PDF/PNG pairs passed
export validation. Every generated report figure was written under
`figure_plotting/latex/figures/`; no old `report_draft_v2` output directory was
created. These checks are recorded in `audit/layout_update_checks.json`.

Active instructions, source paths, dependencies and file checksums were updated.
Original paths in `SOURCE_PROVENANCE.csv` and historical audit records retain their
original meanings. No analysis model was changed or rerun for this layout update.
