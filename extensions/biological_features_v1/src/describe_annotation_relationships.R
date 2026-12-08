#!/usr/bin/env Rscript
# Outcome-blind descriptions; these do not select or change model predictors.
args<-commandArgs(trailingOnly=TRUE)
root<-normalizePath(if(length(args))args[1] else getwd(),mustWork=TRUE)
source(file.path(root,"src/vendor/core.R"))
d<-read.csv(file.path(root,"data/processed/analysis_cohort.csv"),stringsAsFactors=FALSE)
d<-d[d$raw_cn>0,,drop=FALSE]
out<-file.path(root,"results/feature_qc")
tab<-as.data.frame(table(cgc_oncogene_exact_match=d$cgc_oncogene_n>0,
                        reference_enhancer_overlap=d$direct_enhancer_count>0))
names(tab)[3]<-"patients"
write_csv(tab,file.path(out,"cgc_enhancer_overlap_cross_table.csv"))
tab<-as.data.frame(table(source_oncogene_annotation=d$source_oncogene_n>0,
                        reference_enhancer_overlap=d$direct_enhancer_count>0))
names(tab)[3]<-"patients"
write_csv(tab,file.path(out,"source_oncogene_enhancer_cross_table.csv"))
x<-d[,c("log_cn","log_cgc_oncogenes","log_enhancer_density")]
rho<-cor(x,method="spearman")
write_csv(data.frame(feature=rownames(rho),rho,check.names=FALSE),
          file.path(out,"carrier_feature_spearman_correlations.csv"))
byhist<-do.call(rbind,lapply(split(d,d$histology),function(z){
  data.frame(histology=z$histology[1],carriers=nrow(z),
    cgc_exact_match=sum(z$cgc_oncogene_n>0),source_oncogene_annotation=sum(z$source_oncogene_n>0),
    reference_enhancer_overlap=sum(z$direct_enhancer_count>0),
    median_cn=median(z$raw_cn),median_cgc_oncogenes=median(z$cgc_oncogene_n),
    median_enhancer_count=median(z$direct_enhancer_count),
    median_enhancer_density=median(z$direct_enhancer_density_model_per_mb))
}))
write_csv(byhist,file.path(out,"biological_annotations_by_histology.csv"))
cat("Outcome-blind carrier-only descriptions saved; no P values or predictor selection.\n")
