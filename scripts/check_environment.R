#!/usr/bin/env Rscript
# Read-only check; package installation is always an explicit user action.
required <- c("randomForestSRC", "survival", "jsonlite", "ggplot2")
optional <- c("data.table", "patchwork", "scales", "ragg")
packages <- c(required, optional)
available <- vapply(packages, requireNamespace, logical(1), quietly = TRUE)
versions <- vapply(packages, function(p) {
  if (requireNamespace(p, quietly = TRUE)) as.character(packageVersion(p)) else "MISSING"
}, character(1))
print(data.frame(package = packages,
                 role = ifelse(packages %in% required, "modeling", "validation/figures"),
                 version = versions), row.names = FALSE)
cat("\n", R.version.string, "\n", sep = "")
if (!all(available[seq_along(required)])) {
  cat("Required modeling packages are missing. See docs/DEPENDENCIES.md.\n")
  quit(status = 1L)
}
cat("Modeling dependencies are available. No files were changed.\n")
