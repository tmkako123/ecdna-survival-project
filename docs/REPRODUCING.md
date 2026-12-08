# Running the source package

Run commands from the package/workspace directory specified in each section.
Commands below use a new workspace to protect completed analyses. Replace example
paths with your actual locations; keep paths containing spaces in quotes.

## 1. Check code and software without data

From `project_src_for_submit/`:

```bash
python3 scripts/check_sources.py --verify-manifest
Rscript scripts/check_environment.R
python3 extensions/biological_features_v1/src/test_enhancer_features.py
Rscript validation/run_algorithm_unit_tests.R
python3 validation/test_package_helpers.py
python3 extensions/biological_features_v1/src/test_freeze_manifest.py
python3 extensions/biological_features_v1/src/test_gene_sum_reproducibility.py
```

The manifest check applies to the delivered package before editing. If you change
files, a checksum mismatch correctly reports that it is no longer the exact
delivered copy. Parsing alone does not verify scientific correctness.

## 2. Make an analysis workspace using the local project data

```bash
python3 scripts/prepare_workspace.py \
  --source-project "/path/to/Project_2_2026" \
  --destination "/path/outside/the/project/Project_2_2026_reproduction" \
  --dry-run
```

The helper refuses existing destinations and destinations inside the original
project. It also stops if an input exists only in iCloud. After checking the plan,
repeat the command without `--dry-run`. Add `--include-results` only when you
intend to check the existing saved models; it copies the large results archive.
No donor data are copied into the submission folder itself.

By default the helper omits the package's small historical `results/` snapshots
when creating a fitting workspace. This leaves the production output directories
empty. `--include-results` explicitly copies the original archive instead; that
option is for checking/resuming old compatible runs, not for starting a new design.

## 3. Original copy-number study

From the NEW workspace root:

```bash
Rscript src/run_analysis.R --mode prepare
Rscript src/run_analysis.R --mode test
Rscript src/run_analysis.R --mode smoke --run-id smoke_check
Rscript src/run_analysis.R --mode pilot --run-id pilot_verified
Rscript src/run_analysis.R --mode full --run-id full_v1 --pilot-run-id pilot_verified
Rscript src/run_analysis.R --mode sensitivity --run-id sensitivity_v1 --pilot-run-id pilot_verified
Rscript validation/validate_saved_core_results.R --root . --report results/validation/core_checks.csv
Rscript src/postprocessing/summarize_completed_runs.R .
```

The unit/integration tests run before the fitting modes. Smoke uses a deliberately
small engineering design. The pilot chooses tree count using the recorded RMSE
tolerance. `full` runs primary nested validation and all simulations; sensitivity
runs the endpoint-exclusion cohort. With the selected 100-tree pilot setting,
the scientific design contains 1,690 full-run fits and 550 sensitivity fits.

The canonical IDs above are safe only because this is a NEW workspace with empty
production output directories. They also match the downstream plotting scripts.
Do not execute these fitting commands inside this submission folder: its small
`results/full_v1/` tables are figure inputs, not a resumable run. In an existing
working project, use new run IDs after changes to code, settings, inputs, or
software. An unchanged run ID resumes compatible checkpoints. The core script
guide explains how the saved-result validator accepts alternative run names.

## 4. Biological extension: numerical rerun from frozen cohorts

This route requires the three model-ready/base tables described in DATA_INPUTS.md.
From the package root:

```bash
python3 extensions/biological_features_v1/src/prepare_processed_only_audit.py \
  --input-root "/path/to/Project_2_2026/extensions/biological_features_v1" \
  --destination "/path/to/a/new/biological_numerical_rerun"
```

Then work in that newly created directory:

```bash
Rscript src/run_expansion.R --root . --mode smoke --repeat 1
Rscript src/run_expansion.R --root . --mode primary --repeat 1
Rscript src/run_expansion.R --root . --mode primary --repeat 2
Rscript src/run_expansion.R --root . --mode primary --repeat 3
Rscript src/run_expansion.R --root . --mode sensitivity --repeat 1
Rscript src/validate_expansion.R --root . --results --report results/validation/prediction_checks.csv
Rscript src/summarize_expansion.R .
Rscript src/validate_result_integrity.R --root .
```

Each production run has 1,375 fits (5 outer folds, 5 model families, 54 inner
fits plus 1 final fit per family/fold); all four runs total 5,500 fits. They use
500 trees per forest. Runtime can be substantial. Different mode/repeat directories
may run independently, but never launch two workers for the same mode/repeat.
Summarize only after all four production completion markers exist.

The helper does not claim to rebuild raw gene/enhancer annotations. It records
which exact frozen tables were copied and freezes only files actually present.

## 5. Biological extension: rebuild raw features

Use a fresh workspace containing ALL original extension raw inputs. From that
workspace's extension root, before any production run:

```bash
python3 src/build_gene_features.py
python3 src/build_enhancer_features.py --stage .
Rscript src/assemble_cohort.R .
python3 src/test_enhancer_features.py
Rscript src/validate_gene_features.R --root .
Rscript src/validate_enhancer_features.R
Rscript src/freeze_manifest.R .
Rscript src/validate_expansion.R --root .
```

Then use the production commands above. Metadata timestamps and provenance paths
can change on a rebuild, so numeric feature agreement and byte-identical metadata
are different checks. The patched freezer refuses to replace a manifest once any
analysis run has started. Its original version is retained as provenance.

## 6. Figures

The self-contained report biological plots can be recreated without patient data:

```bash
Rscript figure_plotting/latex/figure_code/render_biological_figures.R figure_plotting/latex
```

This writes the combined report Figure 5 and the separate reference Figures 5/6
under `figure_plotting/latex/figures/`. For original study figures and the combined
supplementary figure, follow [FIGURE_PLOTTING_GUIDE.md](FIGURE_PLOTTING_GUIDE.md).
Those scripts use the original completed-run IDs and may require inputs omitted
from this code-only package. They never fit new forests.

## 7. Existing saved results versus a new analysis

The December 7 audit adds independent saved-result validators. Use them on a
downloaded, intact archive. Their checks include model training rows, held-out
prediction isolation, recalculated metrics, folds, selected settings, and result
table arithmetic. If the archive is incomplete, stop and obtain the missing
files; do not declare a partial check a complete validation.

The packaged `freeze_manifest.R` has a safety correction, and `build_gene_features.py`
has deterministic auxiliary floating-point summation. Consequently, an old
manifest that hashes their historical bytes will not match the corrected files.
For archival validation, use the original frozen source retained with that run;
for new fits, generate a fresh manifest in a new directory. Never edit the stored
hashes just to bypass a mismatch.
