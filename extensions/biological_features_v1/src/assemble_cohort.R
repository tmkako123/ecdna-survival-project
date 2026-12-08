#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly=TRUE)
root <- normalizePath(if(length(args)) args[1] else getwd(),mustWork=TRUE)
source(file.path(root,"src/vendor/core.R"))
base <- read.csv(file.path(root,"data/raw/base/analysis_cohort.csv"),stringsAsFactors=FALSE)
g <- read.csv(file.path(root,"data/processed/gene_features/gene_features_by_donor.csv"),stringsAsFactors=FALSE)
e <- read.csv(file.path(root,"data/processed/enhancer_donor_features.csv"),stringsAsFactors=FALSE)
stopifnot(nrow(base)==656L,!anyDuplicated(base$id),!anyDuplicated(g$id),!anyDuplicated(e$id),
          setequal(base$id,g$id),setequal(base$id,e$id))
g <- g[match(base$id,g$id),,drop=FALSE]; e <- e[match(base$id,e$id),,drop=FALSE]
stopifnot(identical(base$id,g$id),identical(base$id,e$id),
          all(g$gene_annotations_complete==1),
          all(g$recorded_ecdna_positive==(base$raw_cn>0)))
new_g <- setdiff(names(g),names(base)); new_e <- setdiff(names(e),c(names(base),new_g))
d <- cbind(base,g[,new_g,drop=FALSE],e[,new_e,drop=FALSE])
d$log_cgc_oncogenes <- d$log2p1_cgc_oncogene_n
d$log_enhancer_density <- d$log_direct_enhancer_density
stopifnot(!anyNA(d$log_cgc_oncogenes),!anyNA(d$log_enhancer_density),
  all(is.finite(d$log_cgc_oncogenes)),all(is.finite(d$log_enhancer_density)),
  all(abs(d$log_cn-log2(1+d$raw_cn))<1e-12),
  all(d$log_cgc_oncogenes[d$raw_cn==0]==0),all(d$log_enhancer_density[d$raw_cn==0]==0))
write_csv(d,file.path(root,"data/processed/analysis_cohort.csv"))
write_csv(d[!d$endpoint_discordant,,drop=FALSE],file.path(root,"data/processed/endpoint_sensitivity_cohort.csv"))
count <- aggregate(cbind(n=rep(1,nrow(d)),events=d$event,ecDNA_positive=as.integer(d$raw_cn>0))~histology,d,sum)
write_csv(count,file.path(root,"results/feature_qc/cohort_by_histology.csv"))
summary <- do.call(rbind,lapply(c("raw_cn","cgc_oncogene_n","source_oncogene_n",
  "cgc_oncogene_cn_sum","direct_enhancer_count","direct_ecdna_union_bp",
  "direct_enhancer_density_model_per_mb"),function(v){
    x<-d[d$raw_cn>0,v];q<-quantile(x,c(0,.25,.5,.75,1))
    data.frame(feature=v,n=length(x),missing=sum(is.na(x)),zero=sum(x==0),
               min=q[1],q25=q[2],median=q[3],q75=q[4],max=q[5],row.names=NULL)
  }))
write_csv(summary,file.path(root,"results/feature_qc/positive_feature_summary.csv"))
message("Assembled ",nrow(d)," patients; ",sum(d$event)," events; ",sum(d$raw_cn>0)," ecDNA-positive; no model-input imputation.")
