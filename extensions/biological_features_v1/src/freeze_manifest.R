#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly=TRUE)
root <- normalizePath(if(length(args))args[1] else getwd(),mustWork=TRUE)
# All model modes use this manifest in their checkpoint signatures. Replacing it
# after any run starts would invalidate the existing provenance chain.
started_modes <- c("primary", "sensitivity", "smoke")
started_modes <- started_modes[vapply(started_modes, function(mode) {
  length(list.files(file.path(root, "results", mode), recursive = TRUE)) > 0L
}, logical(1))]
if (length(started_modes))
  stop("Analysis already started in ", paste(started_modes, collapse = ", "),
       ": do not change the frozen manifest. Use a separate fresh root.")
files <- unique(c(list.files(file.path(root,"data/raw"),recursive=TRUE,full.names=TRUE),
  list.files(file.path(root,"data/processed"),recursive=TRUE,full.names=TRUE),
  list.files(file.path(root,"config"),recursive=TRUE,full.names=TRUE),
  file.path(root,c("src/build_gene_features.py","src/build_enhancer_features.py",
    "src/assemble_cohort.R","src/run_expansion.R","src/freeze_manifest.R",
    "src/vendor/core.R","src/vendor/metrics.R","src/vendor/workflows.R","docs/PROTOCOL.md"))))
files<-sort(files[file.exists(files)&!dir.exists(files)])
manifest<-data.frame(path=substring(files,nchar(root)+2L),md5=unname(tools::md5sum(files)))
stopifnot(!anyNA(manifest$md5),!anyDuplicated(manifest$path))
write.csv(manifest,file.path(root,"data/manifest.csv"),row.names=FALSE)
message("Frozen ",nrow(manifest)," source/input/derived-data files.")
