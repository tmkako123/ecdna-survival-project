# Biological-extension figures

Reproduce from the source-package root:

```bash
Rscript figure_plotting/latex/figure_code/render_biological_figures.R figure_plotting/latex
```

Required R packages: ggplot2, patchwork and scales. The script renders vector PDFs and 600-dpi PNGs into `figure_plotting/latex/figures/`. It does not fit models or modify the input tables.

`input_data/` contains exact copies of aggregate result tables from `extensions/biological_features_v1/results/summary/` in the source project. No donor-level data are included. `source_data/` records every plotted estimate. `figure_validation.csv` records 76 passing arithmetic and integrity checks; `input_integrity.csv` contains input MD5 values. `export_validation.json` records dimensions, resolution, and visual review.

The design follows the paired comparison layout in the original `publication_v1` Figure 4: Helvetica, approximately 8-point labels, 7-point ticks, light axes and a white background. Blue circles consistently identify the reference model; orange diamonds identify the model with added features. The reference is stated for each comparison. Colors encode comparison roles rather than individual model IDs.

Figure 5 is 183 x 138 mm. Four comparison blocks cover all five model versions: M2 versus M1, then M3, M4, and M5 versus M2. Each block has three labeled repeat rows and a shaded arithmetic mean row. Lines connect paired scores. Column a shows C-index (higher is better); column b shows IBS (lower is better). No confidence intervals are drawn. Plotted values are recorded in `source_data/fig5_v2_pairs.csv`.

Figure 6 is 183 x 130 mm. Panel a shows paired mean within-cancer C-index scores, comparing M2 with M3, M4, and M5. Panel b shows M2 and M3 medulloblastoma scores separately for each primary repeat and the endpoint-exclusion run; the shaded row shows the reversed oncogene-count advantage. Panel c gives exact overall sensitivity changes from M2, rounded to four decimal places. Positive C-index changes and negative IBS changes favor the added model. These values are in the three `source_data/fig6_v2_*.csv` files.

**Figure 5 (combined), 183 x 184 mm, is the one the report uses since 2026-12-07.** It sets the two figures above as one figure: panels a,b are Figure 5 and panels c,d,e are Figure 6a-c, drawn by `redesign_figure5_combined.R` from the same plots, data and checks. Only the layout changed: tighter row spacing, one legend at the top for every panel (in c-e the reference model is clinical + CN), a bold letter and title on panels c-e, no footnote inside the image (the caption carries it), and panel e's "higher/lower is better" notes moved into its subtitle, with true minus signs. The driver still renders the separate Figures 5 and 6 for reference. The combined layout was made with Claude (Anthropic).

These figures were redesigned with OpenAI Codex assistance on 2026-12-02 from the frozen result summaries. Only presentation changed; no models were refitted and no estimates were altered.

## Supplementary Figure S1 (combined)

`render_supplementary_figure.R` draws the report's only supplementary figure, 183 x 148 mm, from the full project (run it from the project root: `Rscript figure_plotting/latex/figure_code/render_supplementary_figure.R .`). It sets draft v2's Figures S1-S3 as one figure: panels a,b are the tree-count pilot (old S1), c is tuning after endpoint exclusions (old S2) and d is the within-cancer results of the original copy-number study (old S3). The panels, data and checks come from `src/postprocessing/render_publication_figures.R`, run up to its export step with its own outputs sent to a temporary folder, so `figures/publication_v1` is not rewritten. Only the layout is new. Made with Claude (Anthropic) on 2026-12-07.

## Source-package audit and export verification (2026-12-07)

The current report uses the combined `Figure_5_biological_extension`, not the separate component Figures 5 and 6. The driver exports all three for traceability. After rendering, run:

```bash
# From the source-package root:
python3 figure_plotting/latex/figure_code/validate_exports.py figure_plotting/latex
```

This validates every biological PDF/PNG against `figure_manifest.csv` and includes combined supplementary S1 when present. It writes current `export_validation.json`; visual review remains separate. The supplementary renderer now creates its figure directory and saves `supplementary_validation.csv`/`supplementary_input_integrity.csv`. Full script, input and dependency documentation is in the [figure plotting guide](../../../docs/FIGURE_PLOTTING_GUIDE.md) when viewing this directory within the source package (the guide itself is at the package-root `docs/`).
