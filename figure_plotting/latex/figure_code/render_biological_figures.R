#!/usr/bin/env Rscript
# Reproduce the biological-extension figures from the aggregate, frozen result tables in input_data/:
# draft v2's separate Figures 5 and 6, and the combined Figure 5 the report now uses.
# No models are fitted. Run: Rscript figure_code/render_biological_figures.R .
suppressPackageStartupMessages({library(ggplot2);library(patchwork);library(scales)})
args <- commandArgs(trailingOnly=TRUE)
root <- normalizePath(if(length(args)) args[1] else '.',mustWork=TRUE)
code <- file.path(root,'figure_code'); out <- file.path(root,'figures')
dir.create(out,recursive=TRUE,showWarnings=FALSE)
dir.create(file.path(code,'source_data'),recursive=TRUE,showWarnings=FALSE)
source(file.path(code,'style_publication.R'))
COL <- c(M1='#257de0',M2='#f47230',M3='#8064a2',M4='#199b91',M5='#333333')
SHAPE <- c(M1=21,M2=23,M3=24,M4=22,M5=25)
LAB <- c(M1='M1  Clinical',M2='M2  + copy number',M3='M3  M2 + oncogenes',M4='M4  M2 + enhancers',M5='M5  M2 + both')
ADDLAB <- c(M3='M3  + oncogenes',M4='M4  + enhancers',M5='M5  + both')
HIST <- c('CNS-GBM'='Glioblastoma','CNS-Medullo'='Medulloblastoma','Eso-AdenoCA'='Esophageal',
          'Ovary-AdenoCA'='Ovarian','Panc-AdenoCA'='Pancreatic','Skin-Melanoma'='Melanoma')
input_paths <- list.files(file.path(code,'input_data'),full.names=TRUE)
input_hash <- unname(tools::md5sum(input_paths))
read_in <- function(name) read.csv(file.path(code,'input_data',name),stringsAsFactors=FALSE)
checks <- list()
check <- function(name,value) {
 checks[[length(checks)+1]] <<- data.frame(check=name,passed=isTRUE(value))
 if(!isTRUE(value)) stop('Figure validation failed: ',name)
}
near <- function(x,y) length(x)==length(y) && all(is.finite(x)) && all(is.finite(y)) && max(abs(x-y)) < 1e-10
save_source <- function(d,name) write.csv(d,file.path(code,'source_data',paste0(name,'.csv')),row.names=FALSE)
perf <- read_in('model_performance_by_repeat.csv')
means <- read_in('model_performance_summary.csv')
delta <- read_in('paired_differences_by_repeat.csv')
delta_summary <- read_in('paired_difference_summary.csv')
within <- read_in('within_histology_performance_by_repeat.csv')
check('all expected aggregate input rows',nrow(perf)==24 && nrow(means)==12 && nrow(delta)==16 && nrow(within)==120)
for(analysis_mode in c('primary','sensitivity')) for(model in names(COL)) {
 d <- subset(perf,mode==analysis_mode & feature_set==model)
 s <- subset(means,mode==analysis_mode & feature_set==model)
 check(paste('performance mean',analysis_mode,model),nrow(s)==1 && near(mean(d$uno_c),s$mean_uno_c) && near(mean(d$ibs),s$mean_ibs))
}
for(i in seq_len(nrow(delta))) {
 d <- delta[i,]
 r <- subset(perf,mode==d$mode & repeat_id==d$repeat_id & feature_set==d$reference)
 a <- subset(perf,mode==d$mode & repeat_id==d$repeat_id & feature_set==d$added)
 check(paste('paired arithmetic',d$mode,d$repeat_id,d$comparison),nrow(r)==1 && nrow(a)==1 && near(a$uno_c-r$uno_c,d$delta_c) && near(a$ibs-r$ibs,d$delta_ibs))
}
for(i in seq_len(nrow(delta_summary))) {
 s <- delta_summary[i,]; d <- subset(delta,mode==s$mode & comparison==s$comparison)
 check(paste('delta mean',s$mode,s$comparison),near(mean(d$delta_c),s$mean_delta_c) && near(mean(d$delta_ibs),s$mean_delta_ibs))
}

vector_pdf <- function(filename,width,height,bg='white',...) {
 if(identical(Sys.info()[['sysname']],'Darwin')) grDevices::quartz(type='pdf',file=filename,width=width,height=height,family='Helvetica',bg=bg)
 else grDevices::cairo_pdf(filename,width=width,height=height,family='Helvetica',bg=bg)
}
source(file.path(code,'redesign_figure5.R'),local=TRUE)
source(file.path(code,'redesign_figure6.R'),local=TRUE)
source(file.path(code,'redesign_figure5_combined.R'),local=TRUE)
figures <- list(Figure_5_biological_added_value=list(plot=fig5,height=height5),
                Figure_6_biological_context=list(plot=fig6,height=height6),
                Figure_5_biological_extension=list(plot=fig5_combined,height=height5_combined))
manifest <- list()
for(name in names(figures)) {
 f <- figures[[name]]
 withCallingHandlers({
  ggsave(file.path(out,paste0(name,'.pdf')),f$plot,width=183/25.4,height=f$height/25.4,device=vector_pdf,bg='white')
  ggsave(file.path(out,paste0(name,'.png')),f$plot,width=183/25.4,height=f$height/25.4,dpi=600,bg='white')
 },warning=function(w) if(grepl('Removed|outside.*scale',conditionMessage(w))) stop('Plotting data were dropped: ',conditionMessage(w)))
 manifest[[name]] <- data.frame(figure=name,width_mm=183,height_mm=f$height,png_dpi=600)
}
check('copied inputs unchanged',identical(input_hash,unname(tools::md5sum(input_paths))))
write.csv(do.call(rbind,checks),file.path(code,'figure_validation.csv'),row.names=FALSE)
write.csv(do.call(rbind,manifest),file.path(code,'figure_manifest.csv'),row.names=FALSE)
write.csv(data.frame(file=basename(input_paths),md5=input_hash),file.path(code,'input_integrity.csv'),row.names=FALSE)
capture.output(sessionInfo(),file=file.path(code,'sessionInfo.txt'))
message('Complete: all ',length(checks),' numerical/integrity checks passed.')

