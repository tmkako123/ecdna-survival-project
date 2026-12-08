#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly=TRUE)
root <- normalizePath(if(length(args))args[1] else getwd(),mustWork=TRUE)
source(file.path(root,"src/vendor/core.R"))
source(file.path(root,"config/analysis_config.R"))
source(file.path(root,"config/extension_config.R"))
cfg <- extension_config()
out <- file.path(root,"results/summary"); dir.create(out,recursive=TRUE,showWarnings=FALSE)
read_runs <- function(filename) {
  rows<-list()
  for(mode in c("primary","sensitivity")) for(r in if(mode=="primary")1:3 else 1L) {
    folder<-file.path(root,"results",mode,sprintf("repeat%02d",r))
    stopifnot(file.exists(file.path(folder,"COMPLETED.csv")))
    x<-read.csv(file.path(folder,filename),stringsAsFactors=FALSE)
    rows[[length(rows)+1L]]<-cbind(mode=mode,repeat_id=r,x)
  }
  do.call(rbind,rows)
}
outer<-read_runs("real_outer_metrics.csv")
adaptive<-read_runs("inner_selected_family_metrics.csv")
inner<-read_runs("real_inner_scores.csv")
within<-read_runs("real_within_histology_common_horizon_metrics.csv")
write_csv(outer,file.path(out,"all_outer_metrics.csv"))
write_csv(adaptive,file.path(out,"inner_selected_family_outer_metrics.csv"))
write_csv(inner,file.path(out,"all_inner_scores.csv"))
write_csv(within,file.path(out,"all_within_histology_common_metrics.csv"))
cols<-c("mode","repeat_id","feature_set","outer_fold","uno_c","ibs","optimism_gap")
combined<-rbind(outer[,cols],adaptive[,cols])
repeats<-aggregate(cbind(uno_c,ibs,optimism_gap)~mode+repeat_id+feature_set,combined,mean)
write_csv(repeats,file.path(out,"model_performance_by_repeat.csv"))
model_summary<-do.call(rbind,lapply(split(repeats,interaction(repeats$mode,repeats$feature_set,drop=TRUE)),function(x)
  data.frame(mode=x$mode[1],feature_set=x$feature_set[1],repeats=nrow(x),
    mean_uno_c=mean(x$uno_c),min_repeat_uno_c=min(x$uno_c),max_repeat_uno_c=max(x$uno_c),
    mean_ibs=mean(x$ibs),min_repeat_ibs=min(x$ibs),max_repeat_ibs=max(x$ibs),
    mean_optimism_gap=mean(x$optimism_gap))))
write_csv(model_summary,file.path(out,"model_performance_summary.csv"))
diffs<-do.call(rbind,lapply(cfg$comparisons,function(pair){
  a<-outer[outer$feature_set==pair[1],]; b<-outer[outer$feature_set==pair[2],]
  x<-merge(a,b,by=c("mode","repeat_id","outer_fold"),suffixes=c("_added","_reference"))
  stopifnot(all(x$tau_added==x$tau_reference),all(x$n_test_added==x$n_test_reference))
  data.frame(x[,c("mode","repeat_id","outer_fold")],comparison=paste(pair,collapse="-"),
    reference=pair[2],added=pair[1],reference_c=x$uno_c_reference,added_c=x$uno_c_added,
    delta_c=x$uno_c_added-x$uno_c_reference,delta_ibs=x$ibs_added-x$ibs_reference)
}))
write_csv(diffs,file.path(out,"paired_differences_by_fold.csv"))
rd<-aggregate(cbind(reference_c,added_c,delta_c,delta_ibs)~mode+repeat_id+comparison+reference+added,diffs,mean)
write_csv(rd,file.path(out,"paired_differences_by_repeat.csv"))
ds<-do.call(rbind,lapply(split(rd,interaction(rd$mode,rd$comparison,drop=TRUE)),function(x)
  data.frame(mode=x$mode[1],comparison=x$comparison[1],repeats=nrow(x),mean_delta_c=mean(x$delta_c),
    min_repeat_delta_c=min(x$delta_c),max_repeat_delta_c=max(x$delta_c),
    repeats_c_improved=sum(x$delta_c>0),mean_delta_ibs=mean(x$delta_ibs),
    repeats_ibs_improved=sum(x$delta_ibs<0))))
write_csv(ds,file.path(out,"paired_difference_summary.csv"))
counts<-aggregate(rep(1,nrow(outer)),outer[,c("mode","feature_set","nodesize","mtry","nsplit")],sum)
names(counts)[ncol(counts)]<-"selected_folds"
write_csv(counts,file.path(out,"hyperparameter_selection_counts.csv"))
family<-aggregate(rep(1,nrow(adaptive)),adaptive[,c("mode","selected_feature_set")],sum)
names(family)[ncol(family)]<-"selected_folds"
write_csv(family,file.path(out,"inner_selected_family_counts.csv"))
inner$mtry_rule<-ifelse(inner$mtry==1,"1",ifelse(inner$mtry==2,"2","all"))
tuning<-aggregate(cbind(uno_c,ibs,fit_seconds)~mode+feature_set+nodesize+mtry_rule+nsplit,inner,mean)
write_csv(tuning,file.path(out,"inner_tuning_grid_summary.csv"))
# Weighted concordance averages folds within histology; never pools uncalibrated risk scores.
ws<-do.call(rbind,lapply(split(within,interaction(within$mode,within$repeat_id,within$feature_set,within$histology,drop=TRUE)),function(x){
  ok<-is.finite(x$uno_c)&x$weighted_pairs>0
  data.frame(mode=x$mode[1],repeat_id=x$repeat_id[1],feature_set=x$feature_set[1],histology=x$histology[1],
    uno_c=if(any(ok))weighted.mean(x$uno_c[ok],x$weighted_pairs[ok])else NA_real_,
    evaluable_folds=sum(ok),weighted_pairs=sum(x$weighted_pairs[ok]))
}))
write_csv(ws,file.path(out,"within_histology_performance_by_repeat.csv"))
ct<-aggregate(fit_seconds~mode,inner,sum)
ot<-aggregate(fit_seconds~mode,outer,sum)
runtime<-merge(ct,ot,by="mode",suffixes=c("_inner","_outer"))
runtime$model_fit_count<-c(primary=4125L,sensitivity=1375L)[runtime$mode]
write_csv(runtime,file.path(out,"runtime_summary.csv"))
capture.output(print(model_summary),print(ds),file=file.path(out,"summary_console.txt"))
message("Summarized four complete runs, including model-family selection and paired comparisons.")
