# Figure 6: explicit before/after comparisons and a small sensitivity table.
# Loaded by render_biological_figures.R after input checks and shared theme.
f6_col <- c(reference='#257de0', added='#f47230')
f6_shape <- c(reference=21,added=23)
f6_mean <- aggregate(uno_c~histology+feature_set,subset(within,mode=='primary'),mean)
f6_base <- subset(f6_mean,feature_set=='M2',select=c(histology,uno_c))
names(f6_base)[2] <- 'reference'
f6_pairs <- merge(subset(f6_mean,feature_set %in% c('M3','M4','M5')),f6_base,by='histology')
names(f6_pairs)[names(f6_pairs)=='uno_c'] <- 'added'
f6_hist_order <- c('Panc-AdenoCA','Ovary-AdenoCA','Eso-AdenoCA','CNS-Medullo','Skin-Melanoma','CNS-GBM')
f6_pairs$histology <- factor(f6_pairs$histology,levels=rev(f6_hist_order))
f6_pairs$comparison <- factor(f6_pairs$feature_set,levels=c('M3','M4','M5'),
                             labels=c('Add oncogenes','Add enhancer density','Add both'))
check('Figure 6 has all eighteen mean histology pairs',nrow(f6_pairs)==18 && !anyNA(f6_pairs))
f6_long <- rbind(transform(f6_pairs,role='reference',value=reference),
                 transform(f6_pairs,role='added',value=added))
f6_long$role <- factor(f6_long$role,levels=c('reference','added'))
save_source(f6_pairs,'fig6_v2_within_cancer_pairs')

f6a <- ggplot()+
 geom_vline(xintercept=.5,colour=AXIS,linewidth=lw(.6),linetype='dashed')+
 geom_segment(data=f6_pairs,aes(x=reference,xend=added,y=histology,yend=histology),
              colour=LINK,linewidth=lw(1.25))+
 geom_point(data=f6_long,aes(value,histology,fill=role,shape=role,size=role),
            colour='white',stroke=.35)+
 scale_fill_manual(values=f6_col,labels=c('Clinical + CN','With added feature(s)'),name=NULL)+
 scale_shape_manual(values=f6_shape,labels=c('Clinical + CN','With added feature(s)'),name=NULL)+
 scale_size_manual(values=c(reference=2.7,added=2.1),labels=c('Clinical + CN','With added feature(s)'),name=NULL)+
 scale_y_discrete(labels=HIST)+
 scale_x_continuous(breaks=c(.4,.5,.6,.7),limits=c(.39,.72),
                    labels=label_number(accuracy=.01),expand=expansion(mult=c(.03,.03)))+
 facet_grid(.~comparison)+
 labs(x='Mean within-cancer C-index across three repeats  (higher is better)',y=NULL)+
 tag('a')+theme_pub('x')+
 theme(panel.spacing.x=grid::unit(22,'pt'),strip.text=element_text(size=8,face='bold'),
       plot.margin=margin(4,4,3,4))

f6_med <- subset(within,histology=='CNS-Medullo' & feature_set %in% c('M2','M3'))
f6_med$row <- ifelse(f6_med$mode=='primary',5-f6_med$repeat_id,1)
f6_med$role <- factor(ifelse(f6_med$feature_set=='M2','reference','added'),
                      levels=c('reference','added'))
f6_medpairs <- reshape(f6_med[c('mode','repeat_id','row','feature_set','uno_c')],
                       idvar=c('mode','repeat_id','row'),timevar='feature_set',direction='wide')
check('Figure 6 four medulloblastoma pairs',nrow(f6_medpairs)==4)
check('Figure 6 primary gene gains remain positive',
      all(with(subset(f6_medpairs,mode=='primary'),uno_c.M3-uno_c.M2>0)))
check('Figure 6 endpoint-exclusion reversal remains visible',
      with(subset(f6_medpairs,mode=='sensitivity'),uno_c.M3-uno_c.M2<0))
save_source(f6_medpairs,'fig6_v2_medulloblastoma_pairs')
f6b <- ggplot()+
 annotate('rect',xmin=-Inf,xmax=Inf,ymin=.5,ymax=1.5,fill='#f0f0f0')+
 geom_segment(data=f6_medpairs,aes(x=uno_c.M2,xend=uno_c.M3,y=row,yend=row),
              colour=LINK,linewidth=lw(1.25))+
 geom_point(data=f6_med,aes(uno_c,row,fill=role,shape=role,size=role),
            colour='white',stroke=.35)+
 scale_fill_manual(values=f6_col,labels=c('Clinical + CN','Add oncogenes'),name=NULL)+
 scale_shape_manual(values=f6_shape,labels=c('Clinical + CN','Add oncogenes'),name=NULL)+
 scale_size_manual(values=c(reference=2.7,added=2.1),labels=c('Clinical + CN','Add oncogenes'),name=NULL)+
 scale_y_continuous(breaks=1:4,labels=c('After endpoint\nexclusions','Primary run 3','Primary run 2','Primary run 1'),
                    limits=c(.5,4.5),expand=c(0,0))+
 scale_x_continuous(breaks=c(.55,.60,.65,.70),limits=c(.52,.73),
                    labels=label_number(accuracy=.01))+
 labs(title='Medulloblastoma',x='C-index  (higher is better)',y=NULL)+
 tag('b')+theme_pub('x')+
 theme(plot.title=element_text(size=8,face='bold',margin=margin(b=5)),
       legend.text=element_text(size=7),legend.key.width=grid::unit(9,'pt'),
       plot.margin=margin(5,8,3,4))

f6_sens <- subset(delta,mode=='sensitivity' & reference=='M2')
f6_sens <- f6_sens[match(c('M3','M4','M5'),f6_sens$added),]
f6_sens$row <- 3:1
f6_sens$label <- c('Add oncogenes','Add enhancer density','Add both')
f6_sens$c_label <- sprintf('%+.4f',f6_sens$delta_c)
f6_sens$ibs_label <- sprintf('%+.4f',f6_sens$delta_ibs)
check('Figure 6 sensitivity table has three exact paired changes',
      nrow(f6_sens)==3 && near(f6_sens$delta_c,f6_sens$added_c-f6_sens$reference_c))
save_source(f6_sens,'fig6_v2_sensitivity_table')
f6_sbase <- subset(perf,mode=='sensitivity' & feature_set=='M2')
f6_ref_note <- sprintf('Reference: C-index %.4f; IBS %.4f',f6_sbase$uno_c,f6_sbase$ibs)
f6c <- ggplot()+
 annotate('segment',x=0,xend=1.6,y=3.63,yend=3.63,colour=AXIS,linewidth=lw(.7))+
 annotate('segment',x=0,xend=1.6,y=c(2.5,1.5,.5),yend=c(2.5,1.5,.5),colour=GRID,linewidth=lw(.5))+
 annotate('text',x=c(1.04,1.46),y=4.05,label=c('C-index\nhigher is better','IBS\nlower is better'),
          family='Helvetica',size=7.5*PT,lineheight=1.1,colour=INK)+
 geom_text(data=f6_sens,aes(x=.01,y=row,label=label),hjust=0,
           family='Helvetica',size=7.6*PT,colour=INK)+
 geom_text(data=f6_sens,aes(x=1.04,y=row,label=c_label),
           family='Helvetica',size=8.6*PT,colour=INK)+
 geom_text(data=f6_sens,aes(x=1.46,y=row,label=ibs_label),
           family='Helvetica',size=8.6*PT,colour=INK)+
 annotate('text',x=.01,y=.02,label=f6_ref_note,hjust=0,vjust=0,
          family='Helvetica',size=6.8*PT,colour=INK2)+
 coord_cartesian(xlim=c(0,1.65),ylim=c(-.05,4.55),clip='off',expand=FALSE)+
 labs(title='After endpoint exclusions',
      subtitle='Overall change from clinical + CN (one run)')+tag('c')+
 theme_void(base_family='Helvetica',base_size=8)+
 theme(plot.title=element_text(size=8,face='bold',colour=INK,margin=margin(b=4)),
       plot.subtitle=element_text(size=7,colour=INK2,margin=margin(b=6)),
       plot.tag=element_text(size=9,face='bold'),plot.tag.position='topleft',
       plot.margin=margin(5,6,3,8),plot.background=element_rect(fill='white',colour=NA))
fig6 <- f6a/(f6b|f6c)+plot_layout(heights=c(1.05,1))
height6 <- 130
