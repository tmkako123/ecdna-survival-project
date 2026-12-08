#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly=TRUE)
root <- normalizePath(if(length(args))args[1] else getwd(),mustWork=TRUE)
if(length(list.files(file.path(root,"results/primary"),recursive=TRUE)))
  stop("Primary analysis already started: do not change the frozen manifest.")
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
