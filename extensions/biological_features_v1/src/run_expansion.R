#!/usr/bin/env Rscript
# Each mode/repeat owns an immutable signature and independent checkpoints.
args <- commandArgs(trailingOnly=TRUE)
arg <- function(key, default=NULL) {
  j <- match(paste0("--",key),args)
  if (is.na(j)) default else {if(j==length(args)) stop("Missing --",key); args[j+1L]}
}
root <- normalizePath(arg("root",getwd()),mustWork=TRUE)
mode <- arg("mode","primary")
repeat_id <- as.integer(arg("repeat","1"))
stopifnot(mode %in% c("primary","sensitivity","smoke"), repeat_id %in% 1:3)
if(mode=="sensitivity" && repeat_id!=1L) stop("Frozen protocol has one endpoint-sensitivity repeat.")
for (f in c("config/analysis_config.R","config/extension_config.R",
            "src/vendor/metrics.R","src/vendor/core.R","src/vendor/workflows.R"))
  source(file.path(root,f))
cfg <- extension_config()
cfg$seed <- cfg$repeat_seeds[repeat_id]
data <- read.csv(file.path(root,"data/processed/analysis_cohort.csv"),stringsAsFactors=FALSE)
data$sex <- factor(data$sex); data$histology <- factor(data$histology)
if(mode=="sensitivity") data <- data[!data$endpoint_discordant,,drop=FALSE]
stopifnot(nrow(data)==if(mode=="sensitivity")646L else 656L)
if(mode=="smoke") { cfg$forest$ntree <- 20L; cfg$cv$outer_folds <- 2L; cfg$cv$inner_folds <- 2L }
stopifnot(!anyDuplicated(data$id),!anyNA(data[,unique(unlist(cfg$feature_sets))]),
          all(is.finite(data$time)),all(data$time>0),all(data$event %in% 0:1))
manifest <- read.csv(file.path(root,"data/manifest.csv"),stringsAsFactors=FALSE)
current_hash <- unname(tools::md5sum(file.path(root,manifest$path)))
if(anyNA(current_hash)||!identical(current_hash,manifest$md5)) stop("Frozen input/code manifest mismatch.")
out <- file.path(root,"results",mode,sprintf("repeat%02d",repeat_id))
signature <- list(config=cfg,mode=mode,repeat_id=repeat_id,ids=data$id,
                  manifest=manifest,environment=check_environment())
sigfile <- file.path(out,"signature.rds")
if(dir.exists(out)&&length(list.files(out))&&!file.exists(sigfile))
  stop("Nonempty run has no signature; use a clean output directory.")
if(file.exists(sigfile)&&!identical(readRDS(sigfile),signature))
  stop("Stale results: inputs/code/config/environment differ. Do not reuse checkpoints.")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
saveRDS(signature,sigfile); saveRDS(cfg,file.path(out,"config.rds"))
write_csv(manifest,file.path(out,"files_md5.csv"))
jsonlite::write_json(cfg,file.path(out,"resolved_config.json"),pretty=TRUE,auto_unbox=TRUE)
writeLines(capture.output(sessionInfo()),file.path(out,"sessionInfo.txt"))
for(f in manifest$path[grepl("^(src|config)/",manifest$path)]) {
  dest <- file.path(out,"source_snapshot",f)
  dir.create(dirname(dest),recursive=TRUE,showWarnings=FALSE)
  stopifnot(file.copy(file.path(root,f),dest,overwrite=TRUE))
}
# Assert that the estimator really receives the declared predictors.
base_fit_rsf <- fit_rsf
fit_rsf <- function(train,predictors,parameters,cfg,seed) {
  fit <- base_fit_rsf(train,predictors,parameters,cfg,seed)
  if(!identical(as.character(fit$model$xvar.names),as.character(predictors)))
    stop("Forest predictor mismatch.")
  fit
}
message("Starting ",mode," repeat ",repeat_id,"; n=",nrow(data),
        "; trees=",cfg$forest$ntree,"; five independent inner-CV searches.")
t0 <- proc.time()[[3]]
run_nested_cv(data,cfg,out,smoke=mode=="smoke")
outer <- read.csv(file.path(out,"real_outer_metrics.csv"),stringsAsFactors=FALSE)
# Model-family selection uses inner CV only. Outer C/IBS NEVER select a model.
adaptive <- lapply(sort(unique(outer$outer_fold)),function(f) {
  x <- outer[outer$outer_fold==f,,drop=FALSE]
  x <- x[order(-x$inner_selected_uno_c,match(x$feature_set,names(cfg$feature_sets))),,drop=FALSE]
  x <- x[1,,drop=FALSE]
  x$selected_feature_set <- x$feature_set; x$feature_set <- "InnerSelected"
  x
})
write_csv(do.call(rbind,adaptive),file.path(out,"inner_selected_family_metrics.csv"))
write_csv(data.frame(mode,repeat_id,n=nrow(data),events=sum(data$event),
  elapsed_seconds=proc.time()[[3]]-t0,completed_at=as.character(Sys.time())),
  file.path(out,"COMPLETED.csv"))
message("Completed ",mode," repeat ",repeat_id)
