# Software and environment

The numerical analyses use R. Python is used for biological annotation builders,
validation, and figure-export checks. Nothing installs packages
automatically when the analysis starts.

## R

The December 7 audit used R 4.5.2 on macOS with these installed versions:

| Package | Tested version | Used for |
|---|---:|---|
| randomForestSRC | 3.6.2 | Random survival forest fitting and prediction |
| survival | 3.8.6 | Survival response, censoring calculations, independent metric checks |
| jsonlite | 2.0.0 | Configuration and completion records |
| ggplot2 | 4.0.2 | Scientific plots |
| data.table | 1.18.2.1 | Independent enhancer-overlap verification |
| patchwork | 1.3.2 | Multi-panel figures |
| scales | 1.4.0 | Plot axis formatting |
| ragg | Optional; not installed in the audit | Alternative PNG graphics device |

Install from an R console if needed:

```r
install.packages(c("randomForestSRC", "survival", "jsonlite", "ggplot2",
                   "data.table", "patchwork", "scales"))
```

That command installs the versions currently offered by the configured repository;
it does not promise the historical versions above. Exact checkpoint resumption
requires the environment recorded with the original run. For a different R/package
environment, use a fresh analysis directory and compare results within numerical
tolerances. Runtime values are machine-dependent.

```bash
Rscript scripts/check_environment.R
```

## Python

Python 3.10 or later is recommended. Feature construction and the new workspace
helpers use the standard library. Interval unit tests also use the standard library.
The audit used Python 3.12.16 for packaging and Python tools where available.

The figure-export dependencies, pypdf and Pillow, are listed in
`requirements-visuals.txt`. Install into a virtual environment rather than changing
an unrelated project environment:

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements-visuals.txt
```

These are dependency names, not a lockfile. `audit/environment_python.json` records
the available bundled packages at the time of the original audit, including
packages used for slide scripts that are no longer distributed. The core RSF analyses do not
depend on these Python visualization packages.

## Rendering and platform differences

R plots use a vector PDF device and a PNG device. The original macOS outputs use
Helvetica. Font substitution on another operating system can change text layout
without changing plotted numbers.

PDF export checks use pypdf and Pillow. Scientific plotting source
tables and numeric validations are more appropriate for cross-platform comparison
than a byte-for-byte comparison of graphics files.

## Environment records

Production runs save `sessionInfo.txt`, configuration objects, source snapshots,
and checksums. The original study includes package versions in its run signature;
the extension similarly records its environment. Do not edit a saved signature to
force an incompatible checkpoint to load.
