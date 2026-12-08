# Figure plotting source guide

This guide describes the visualization code included in the submission source package. These scripts read completed results; they do not fit forests, select hyperparameters, or change clinical outcomes. Run commands from the package root unless a different directory is shown. The exact code and input hashes are recorded in the package manifests.

## Which figures belong to the final report?

The final report uses **Figures 1–4**, **combined Figure 5** (`Figure_5_biological_extension`), and **combined supplementary Figure S1** (`Figure_S1_supplementary`). The separately exported biological Figures 5 and 6 and the separate original S1–S3 are retained as component/reference versions. They are not extra figures in the current report. The older `figures/presentation_v2` collection is a 12-page scientific figure book. Its renderer remains included. The separate slide-deck source folder has been removed from this package.

| Report item | Source script | Input and interpretation |
| --- | --- | --- |
| Figure 1: cohort | `src/postprocessing/render_publication_figures.R` | Processed 656-patient cohort; outcome counts, ecDNA-positive proportions, and positive-patient copy-number distribution. Needs the external individual-level cohort file. |
| Figure 2: tuning | Same script | Original primary inner scores, outer selected settings, and training-versus-held-out scores. Inner ranges span outer-fold means; they are not confidence intervals. |
| Figure 3: simulations | Same script | 1,140 simulation metric rows and 15 planned contrasts. Unadjusted t intervals summarize independent synthetic realizations; symbol fill records Holm correction across 15 contrasts. |
| Figure 4: copy-number value | Same script | Paired held-out scores, fixed-setting simulated differences, and common-horizon pooled/within-cancer comparisons. Patient fold means are descriptive. |
| Figure 5: biological extension | `figure_plotting/latex/figure_code/render_biological_figures.R` | Six included aggregate result snapshots. Includes all five models, three primary repeats, six cancer types, and the separate endpoint-exclusion run. Runs without donor-level inputs. |
| Supplementary Figure S1 | `figure_plotting/latex/figure_code/render_supplementary_figure.R` | The original tree-count pilot, sensitivity tuning, and within-cancer plots combined into one figure. Currently rebuilds all publication panels before selecting these; therefore it also requires the cohort file used by Figure 1. |

## Script-by-script reference

### Original-study figures and export checks

| Script | What it does | Inputs | Outputs and invocation |
| --- | --- | --- | --- |
| `src/postprocessing/render_publication_figures.R` | Constructs seven original-study figures with publication typography and records arithmetic/input-integrity checks. All 18 settings and planned contrasts are retained. | CSVs listed in `docs/FIGURE_INPUTS.csv`; individual cohort plus aggregate results. | `Rscript src/postprocessing/render_publication_figures.R .` writes PDFs/600-dpi PNGs to `figures/publication_v1/`; plotted tables, 19 checks and input hashes to `results/figure_publication_v1/`. Optional second/third arguments override those two output directories. |
| `src/postprocessing/render_presentation_figures.R` | Produces the earlier 12-figure landscape result collection, including dumbbells, tuning surfaces and runtime comparisons. | Both processed cohorts and aggregate result CSVs listed in the input inventory. | `Rscript src/postprocessing/render_presentation_figures.R .` writes individual PDFs/300-dpi PNGs and a 12-page PDF to `figures/presentation_v2/`; 44 numerical/plot checks and plotted tables to `results/figure_redesign_v2/`. Optional second/third arguments override output/audit directories. |
| `src/postprocessing/validate_figure_exports.py` | Checks the landscape collection's counts, page sizes, searchable labels, embedded fonts and PNG resolution; also requires all R checks to pass. It does not visually inspect charts. | Previously rendered landscape files and `figure_validation.csv`. | `python3 src/postprocessing/validate_figure_exports.py .`; writes `results/figure_redesign_v2/export_validation.json`. Supports `--figures PATH --audit PATH` for custom destinations. Depends on pypdf and Pillow. |

`src/postprocessing/summarize_completed_runs.R` computes the original-study aggregate inputs rather than only plotting them; see the core-analysis guide for its saved-model/checkpoint dependencies. The shipped result CSVs are snapshots of completed analyses, not synthetic test fixtures. Fixed row/count checks intentionally guard this particular 656/646-patient study; this is not a generic plotting API for arbitrary cohorts.

### Current report biological and supplementary figures

All paths in this table begin `figure_plotting/latex/figure_code/`.

| File | Responsibility |
| --- | --- |
| `render_biological_figures.R` | Entry point. Reads aggregate `input_data/`, checks input dimensions, recalculates model means and paired deltas, sources the panel modules, then exports three figure versions. Saves 76 checks, plotted source tables, checksums, dimensions and R session information. Run `Rscript figure_plotting/latex/figure_code/render_biological_figures.R figure_plotting/latex`. |
| `style_publication.R` | Shared Helvetica theme, neutral axes, point/line sizing and color definitions. Sourced by the driver; it is not a standalone renderer. |
| `redesign_figure5.R` | Four paired-comparison blocks: M2−M1, M3−M2, M4−M2, M5−M2. Each has three repeat rows and a mean row for C-index and IBS. Checks all paired keys and means. Exposes `fig5` and `height5`; writes `source_data/fig5_v2_pairs.csv`. |
| `redesign_figure6.R` | Cancer-specific mean C-index pairs, medulloblastoma repeat-level pairs and sensitivity deltas. Preserves the negative medulloblastoma sensitivity contrast. Exposes `fig6`/`height6` and three `fig6_v2_*.csv` source tables. |
| `redesign_figure5_combined.R` | Reuses those plot objects to make the final report's five-panel Figure 5. It changes layout only. Verifies the sensitivity table row order. Requires the preceding two modules to have been sourced by the driver. |
| `render_supplementary_figure.R` | Reuses the original publication panels before their export step and combines the pilot, sensitivity tuning and original within-cancer results. Run `Rscript figure_plotting/latex/figure_code/render_supplementary_figure.R .`. Creates its output directory, writes `Figure_S1_supplementary.pdf/.png`, and saves `supplementary_validation.csv` plus `supplementary_input_integrity.csv`. |
| `validate_exports.py` | Added in this audit to validate all three biological export versions, including the current combined figure, against `figure_manifest.csv`. Also checks the combined supplementary PDF/PNG when present. Checks single-page PDFs, searchable text, millimetre dimensions and effective 600-dpi PNG density. Run `python3 figure_plotting/latex/figure_code/validate_exports.py figure_plotting/latex`. Writes `export_validation.json`. |

The panel modules rely on shared objects established by the driver. Running a panel module with `Rscript` directly is not a supported command. The report caption explains reference models, repeated-split dependence and directions of benefit. Higher C-index is better; lower IBS is better. The sensitivity run is a different endpoint cohort with new partitions, not a fourth primary repeat.

## Inputs and dependency boundaries

`docs/FIGURE_INPUTS.csv` lists 17 original-study visualization inputs with SHA-256 hashes. Fifteen aggregate CSVs are included at their original `results/...` paths. The two omitted files are `data/processed/analysis_cohort.csv` and `data/processed/endpoint_sensitivity_cohort.csv`; obtain them through the documented data-preparation workflow or restore authorized frozen inputs. They contain individual-level records. Consequently, the biological figures run directly from this package, while the original cohort-dependent figures need those files first.

The biological driver's six aggregate snapshots under `figure_code/input_data/` are included, as are its four plotted source tables. No source dataset, individual prediction table, saved forest, or licensed reference-annotation collection is required for that driver. Do not change the aggregate snapshots to make a model run appear successful; regenerate summaries from a valid completed analysis when rerunning science.

R visualization dependencies: ggplot2, patchwork and scales; the legacy landscape figure renderer also writes JSON with jsonlite. Python export validation needs pypdf and Pillow. R uses Quartz on macOS and Cairo elsewhere; the operating system must support the chosen graphics device/fonts.

## Audit findings and evidence

The December 7 source review rendered and visually inspected the current combined report figures. The following corrections are included in the retained plotting code:

1. The supplementary renderer now creates its destination directory and saves its numerical and input-integrity checks. A clean-directory render passed.
2. The report export checker now covers the combined final Figure 5 by reading the current figure manifest.
3. The legacy export checker uses explicit command-line arguments and documents the JSON audit record that it writes.

Observed checks for the retained figure code were: seven publication figures/19 checks; biological figures/76 checks; combined supplementary/19 checks; and the 12-figure landscape collection/44 R checks and 136 Python export checks. Plotters rejected dropped-data warnings; input checksums remained unchanged. The main audit report records the historical review scope, including slide code that was subsequently removed from the submission package.

The December 8 layout update moves the report plotting paths to `figure_plotting/` and removes slide-deck instructions and dependencies. It does not change model fitting or plotted scientific estimates. Full saved-model audit status is documented in the main audit report.
