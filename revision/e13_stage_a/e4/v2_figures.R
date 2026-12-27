suppressPackageStartupMessages({library(ggplot2);library(patchwork)})
theme_set(theme_bw(base_size=8,base_family='sans')+theme(panel.grid.minor=element_blank(),
  panel.grid.major=element_line(colour='#EEEEEE',linewidth=.2),plot.tag=element_text(face='bold',size=10),
  legend.position='bottom',axis.text=element_text(size=7),plot.margin=margin(5,7,5,5)))
pretty_tissue<-function(x) {
  v<-tolower(gsub('_',' ',x));v<-gsub('haematopoietic','hematopoietic',v);v<-gsub('oesophagus','esophagus',v)
  v<-gsub('hematopoietic and lymphoid tissue','Blood',v)
  paste0(toupper(substr(v,1,1)),substring(v,2))
}
cols<-c(EN='#1B4F72',Shared='#85C1E9',Tissue_union='#E67E22',Tissue_mean='#C0392B')
blabs<-c(EN='EN',Shared='DSEN shared',Tissue_union='Tissue union',Tissue_mean='Tissue mean')
au<-fread(file.path(out4,'auroc_sensitivities.csv'))
scs<-c('all','no_replicates','no_mapk','no_replicates_no_mapk','no_extreme','no_replicates_no_mapk_no_extreme')
sclabs<-c('All assays','No replicates','No ERK MAPK','Neither','No expression extremes','Neither, no extremes')
au[,scenario_label:=factor(scenario,levels=scs,labels=sclabs)]
au[,auroc:=as.numeric(auroc)]
plot_auc<-function(task_name)ggplot(au[threshold==.5 & metric=='Gene_Jaccard' & task==task_name],
  aes(auroc,scenario_label,colour=block,group=block))+
  geom_vline(xintercept=.5,linetype='dashed',colour='#999999',linewidth=.3)+geom_point(position=position_dodge(.6),size=1.7,na.rm=TRUE)+
  scale_colour_manual(values=cols,labels=blabs,name=NULL)+labs(x=paste(if(task_name=='same_target')'Same-target' else 'Same-pathway','AUROC'),y=NULL)
p<-(plot_auc('same_target')|plot_auc('same_pathway'))+plot_layout(guides='collect')+plot_annotation(tag_levels='A',tag_suffix='.')
ggsave(file.path(out4,'moa_sensitivities.pdf'),p,width=7.2,height=3.6,device=cairo_pdf)
# Both denominators are tick labels: selected tissue occurrences / matched shared
# occurrences, not biological sample sizes or independent observations.
ts<-fread(file.path(out4,'tissue_specificity.csv'))[threshold==.5]
ts[,tissue_label:=paste0(pretty_tissue(tissue),' (',tissue_expression_mapped,'/',matched_shared_n,')')]
crlabs<-list(z_gt_1=expression('Odds ratio ('*italic(z)>1*')'),z_lt_minus1=expression('Odds ratio ('*italic(z) < -1*')'),
  abs_z_gt_1=expression('Odds ratio ('*group('|',italic(z),'|')>1*')'),argmax='Odds ratio (argmax)')
empty_panel <- function(title,reason) {
  ggplot()+annotate("text",x=.5,y=.5,label=reason,colour="#596975",size=2.6)+
    xlim(0,1)+ylim(0,1)+labs(title=title)+theme_void()+theme(plot.title=element_text(face="bold",size=8))
}
plot_tissue<-function(cr) {
  d<-melt(ts[criterion==cr],id.vars=c('tissue','tissue_label'),measure.vars=c('odds_ratio_vs_null','odds_ratio_vs_shared'),variable.name='comparison',value.name='odds_ratio')
  d[,odds_ratio:=as.numeric(odds_ratio)]
  if(!any(is.finite(d$odds_ratio) & d$odds_ratio>0))
    return(empty_panel(crlabs[[cr]],"No estimable tissue odds ratios"))
  ggplot(d,aes(odds_ratio,reorder(tissue_label,match(tissue,c(sort(unique(ts[tissue!='Combined',tissue])),'Combined'))),colour=comparison))+
    geom_vline(xintercept=1,linetype='dashed',colour='#999999',linewidth=.3)+geom_point(position=position_dodge(.4),size=1.6,na.rm=TRUE)+
    scale_x_log10(breaks=scales::breaks_log(n=4))+scale_colour_manual(values=c(odds_ratio_vs_null='#1B4F72',odds_ratio_vs_shared='#E67E22'),labels=c('Tissue base rate','Matched shared'),name=NULL)+
    labs(x=crlabs[[cr]],y=NULL)
}
p<-((plot_tissue('z_gt_1')|plot_tissue('z_lt_minus1'))/(plot_tissue('abs_z_gt_1')|plot_tissue('argmax')))+
  plot_layout(guides='collect')+plot_annotation(tag_levels='A',tag_suffix='.')
ggsave(file.path(out4,'tissue_specificity.pdf'),p,width=9,height=6.7,device=cairo_pdf)
ls<-fread(file.path(out4,'level_shift_drug_tissue.csv'))[scope=='all_mean_coefficients']
dr<-fread(file.path(out4,'level_shift_per_drug.csv'))[scope=='all_mean_coefficients']
p1<-ggplot(ls,aes(response_offset,centered_mean_contribution))+geom_hline(yintercept=0,colour='#CCCCCC',linewidth=.3)+
  geom_vline(xintercept=0,colour='#CCCCCC',linewidth=.3)+geom_point(colour='#E67E22',alpha=.5,size=.6)+
  labs(x='Tissue mean response offset',y='Centered tissue-block mean contribution')
dr[,between_fraction:=as.numeric(between_fraction)]
p2<-ggplot(dr[is.finite(between_fraction)],aes(between_fraction))+geom_histogram(bins=20,fill='#1B4F72',colour='white',linewidth=.2)+
  labs(x='Between-tissue fraction of contribution variance',y='Number of drugs')
if(!any(is.finite(dr$between_fraction))) p2<-empty_panel("Between-Tissue Fraction","No nonzero tissue variance")
p<-(p1|p2)+plot_annotation(tag_levels='A',tag_suffix='.')
ggsave(file.path(out4,'level_shift.pdf'),p,width=7.2,height=3.1,device=cairo_pdf)
hp<-fread(file.path(out4,'shared_tissue_hallmark_comparison.csv'))[pathway%in%c('Any_Hallmark','Broad_signaling_proxy','Lineage_program_proxy')]
hp[,`:=`(shared_fraction=as.numeric(shared_fraction),tissue_fraction=as.numeric(tissue_fraction))]
hp<-melt(hp,id.vars=c('threshold','pathway'),measure.vars=c('shared_fraction','tissue_fraction'),variable.name='block',value.name='fraction')
hp[,pathway:=factor(pathway,levels=c('Any_Hallmark','Broad_signaling_proxy','Lineage_program_proxy'),labels=c('Any Hallmark','Broad signaling','Lineage programs'))]
plot_hp<-function(th)ggplot(hp[threshold==th],aes(pathway,fraction,fill=block))+geom_col(position='dodge',width=.65,na.rm=TRUE)+
  scale_fill_manual(values=c(shared_fraction='#85C1E9',tissue_fraction='#E67E22'),labels=c('DSEN shared','Tissue union'),name=NULL)+labs(x=NULL,y='Fraction of stable genes')
p<-(plot_hp(.5)|plot_hp(.3))+plot_layout(guides='collect')+plot_annotation(tag_levels='A',tag_suffix='.')
ggsave(file.path(out4,'hallmark_membership.pdf'),p,width=7.2,height=2.8,device=cairo_pdf)
writeLines(c(
  "MoA sensitivities. Gene Jaccard AUROC for same-target and same-pathway pairs at 50% frequency. Dashed lines mark chance. Neither removes replicates and ERK MAPK drugs. Expression filters remove own-tissue absolute z above one. Both-empty pairs are excluded.",
  "Tissue specificity. High expression, low expression, either extreme and argmax at 50% frequency. Labels give expression-mapped tissue and matched shared counts. Dashed lines mark odds ratio one. Combined odds ratios use Mantel-Haenszel weighting. Gene permutations are shared across drugs within tissue.",
  "Level shifts. Exact centered tissue-block means versus response offsets and the between-tissue fraction of contribution variance. These descriptive diagnostics exclude shared coefficients and intercepts.",
  "Hallmark membership. The panels use inclusive 50% and 30% cutoffs. Drug-level sign flips test paired membership differences. The proxy definitions are in hallmark_proxy_definitions.csv."),
  file.path(out4,"figure_captions.txt"))
