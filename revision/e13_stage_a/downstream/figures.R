blue <- "#1B4F72"
orange <- "#D86B13"
sky <- "#4894BF"
grey <- "#7F8C8D"
ink <- "#213647"
style <- function() theme_minimal(base_size=8,base_family="sans")+
  theme(panel.grid.minor=element_blank(),panel.grid.major=element_line(colour="#E7EBEE",linewidth=.28),
        axis.text=element_text(size=7,colour=ink),axis.title=element_text(size=8,colour=ink),
        plot.title=element_text(face="bold",size=8,colour=ink,margin=margin(b=6)),
        plot.tag=element_text(face="bold",size=10,colour=ink),
        plot.margin=margin(5,8,6,6),legend.position="bottom",legend.title=element_blank(),
        legend.key.width=grid::unit(15,"pt"),legend.text=element_text(size=7),
        legend.margin=margin(1,0,0,0),strip.text=element_text(face="bold",size=8))
save_panel <- function(p,figs,name,h) {
  p <- p + plot_annotation(tag_levels="A",tag_suffix=".") & style()
  for(ext in c("pdf","png")) {
    path <- file.path(figs,paste0(name,".",ext))
    ggsave(path,plot=p,width=183,height=h,units="mm",device=if(ext=="pdf") cairo_pdf else ragg::agg_png,
           dpi=350,bg="white",limitsize=TRUE)
    stopifnot(file.info(path)$size>1000)
  }
}
count_breaks <- function(x) {
  v <- pretty(c(0,x),n=4)
  v[v>=0 & v==floor(v)]
}
overview <- function(figs,perf,hp) {
  colors <- c("EN win"=blue,"Exact tie"=grey,"DSEN win"=orange)
  counts <- as.data.frame(table(outcome=perf$outcome))
  p1 <- ggplot(counts,aes(outcome,Freq,fill=outcome))+
    geom_col(width=.65,show.legend=FALSE)+scale_fill_manual(values=colors)+
    scale_y_continuous(breaks=count_breaks,expand=expansion(mult=c(0,.1)))+
    labs(title="Held-Out Performance",x=NULL,y="Drugs")
  p2 <- ggplot(perf,aes(mse_en,pct_improvement,colour=outcome))+
    geom_hline(yintercept=0,colour=grey,linetype=2,linewidth=.35)+
    geom_point(size=1.55,alpha=.72,show.legend=FALSE)+scale_colour_manual(values=colors)+
    scale_x_sqrt(breaks=scales::breaks_pretty(n=4))+
    labs(title="Prediction Difficulty",x="EN MSE (GDSC AUC²)",y="MSE reduction with DSEN (%)")
  tau <- c(protocol$tau,Inf)
  idx <- match(hp$tau_dsen,tau)
  stopifnot(!anyNA(idx),identical(is.infinite(hp$tau_dsen),!hp$use_dsen))
  td <- data.frame(id=factor(1:6),n=tabulate(idx,6),fallback=is.infinite(tau))
  p3 <- ggplot(td,aes(id,n,fill=fallback))+
    geom_col(width=.68,show.legend=FALSE)+scale_fill_manual(values=c("FALSE"=orange,"TRUE"=grey))+
    scale_x_discrete(labels=c("1","√2","2","2√2","4","∞"))+
    scale_y_continuous(breaks=count_breaks,expand=expansion(mult=c(0,.1)))+
    labs(title="Full-Cohort Tuning",x="Deviation penalty multiplier (τ)",y="Drugs")
  save_panel(wrap_plots(p1,p2,p3,nrow=1,widths=c(1,1.15,1)),figs,"fig2_dsen_overview",72)
}
characterization <- function(figs,tab) {
  fields <- c("en_any_pct","dsen_shared_any_pct","dsen_tissue_any_pct","dsen_combined_any_pct")
  rc <- melt(tab$recovery,id.vars="threshold",measure.vars=fields)
  rc[,method:=factor(variable,levels=fields,labels=c("EN","DSEN shared","DSEN tissue","DSEN combined"))]
  a <- ggplot(rc,aes(threshold,value,colour=method,shape=method,linetype=method))+
    geom_line(linewidth=.65)+geom_point(size=1.8)+
    scale_colour_manual(values=c(blue,sky,orange,"#863D62"))+
    scale_x_sqrt(breaks=tab$recovery$threshold,labels=c("0.5","5","10","25","50","75"))+
    scale_y_continuous(limits=c(0,100))+
    labs(title="Curated Target Recovery",x="Minimum selection frequency (%)",y="Drugs with a target recovered (%)")
  f <- tab$features
  # Empirical distributions retain zero counts. Fallback tissue zeros have
  # their own marker even when every primary model is an EN copy.
  long <- rbindlist(list(
    data.table(n=f$dsen_shared_stable_features,block="Shared"),
    data.table(n=f$dsen_tissue_stable_features[f$use_dsen],block=rep("Tissue",sum(f$use_dsen))),
    data.table(n=f$dsen_tissue_stable_features[!f$use_dsen],block=rep("Fallback zero",sum(!f$use_dsen)))))
  long[,block:=factor(block,levels=c("Shared","Tissue","Fallback zero"))]
  b <- ggplot(long,aes(block,n,colour=block))+
    geom_boxplot(width=.44,outlier.shape=NA,linewidth=.45,show.legend=FALSE)+
    geom_point(position=position_jitter(width=.14,height=0,seed=13),size=1,alpha=.6,show.legend=FALSE)+
    scale_colour_manual(values=c("Shared"=sky,"Tissue"=orange,"Fallback zero"=grey))+
    scale_x_discrete(drop=FALSE)+scale_y_sqrt(breaks=count_breaks)+
    labs(title="Stable Features per Drug",x=NULL,y="Distinct features")
  bld <- tab$balance[,.(active=sum(use_dsen & n_stable>0),empty=sum(use_dsen & n_stable==0),
                        fallback=sum(!use_dsen)),by=tissue]
  bl <- melt(bld,id.vars="tissue")
  c <- ggplot(bl,aes(value,short_tissue(tissue),fill=variable))+
    geom_col(width=.68)+scale_fill_manual(values=c(active=orange,empty="#F5CA9E",fallback=grey),
      labels=c("Stable","No stable features","EN fallback"))+
    scale_x_continuous(breaks=count_breaks)+
    labs(title="Tissue Blocks by Stability",x="Drugs with this tissue",y=NULL)
  save_panel(a/(b|c),figs,"fig3_dsen_characterization",138)
}
short_tissue <- function(x) {
  map <- c(BREAST="Breast",CENTRAL_NERVOUS_SYSTEM="CNS",HAEMATOPOIETIC_AND_LYMPHOID_TISSUE="Blood",
           LARGE_INTESTINE="Large intestine",LUNG="Lung",OVARY="Ovary",PANCREAS="Pancreas",SKIN="Skin")
  unname(map[x])
}
case_features <- function(key,ds,fm,tg,kind) {
  blocks <- cbind(Shared=ds$cnt,ds$tissue_cnt)
  selected <- which(blocks>0,arr.ind=TRUE)
  if(!nrow(selected)) return(NULL)
  j <- selected[,1]
  a <- data.table(drug=key,fit=kind,feature=fm$feature[j],gene=fm$gene[j],target=fm$gene[j] %in% tg,
                  block=colnames(blocks)[selected[,2]],frequency=blocks[selected]/ds$nboot,
                  mean_coef=ds$mean_coefs[selected])
  a[,type:=ifelse(block=="Shared","Shared","Tissue")]
  a[,magnitude:=abs(mean_coef)]
  setorder(a,-frequency,-magnitude,feature,block)
  a[,head(.SD,3L),by=type]
}
case_studies <- function(figs,tables,metrics,ar,fm,tg,read_candidate,active_only=FALSE) {
  preferred <- c("Dabrafenib","Nutlin-3a (-)","Ponatinib","Nilotinib")
  active <- names(ar)[vapply(ar,function(r) r$use_dsen && any(r$dsen_bootstrap$tissue_cnt>0),logical(1))]
  ordered <- metrics$perf[order(-pct_improvement),drug]
  # Keep nominated drugs visible as explicit finite contrasts if the paired
  # rule rejected them. Select the active kinase example first when available.
  if(length(ar)==3L) keys <- names(ar) else {
    kinase <- intersect(c("Ponatinib","Nilotinib"),active)
    keys <- c(preferred[1:2],if(length(kinase)) kinase[1] else "Ponatinib")
  }
  # In production also give an all-active view when any named case was
  # rejected. Prioritize the nominated active drugs, then nested MSE gain.
  if(active_only) keys <- intersect(keys,active)
  records <- list()
  for(key in unique(c(keys,intersect(ordered,active)))) {
    if(length(records)==3L) break
    r <- ar[[key]]
    kind <- if(r$use_dsen) "Primary DSEN" else "Finite candidate (EN fallback)"
    ds <- if(r$use_dsen) r$dsen_bootstrap else read_candidate(key)
    features <- case_features(key,ds,fm,tg[[key]],kind)
    if(is.null(features) || !nrow(features)) next
    records[[key]] <- features
  }
  stopifnot(length(records)==3L)
  data <- rbindlist(records)
  stopifnot(all(data$frequency>0),all(is.finite(data$mean_coef)))
  suffix <- if(active_only) "_active" else ""
  fwrite(data,file.path(tables,paste0("case_study_features",suffix,".csv")))
  rows <- lapply(names(records),function(key) {
    d <- copy(records[[key]])
    p <- metrics$pred[drug==key]
    stopifnot(nrow(p)>0,nrow(d)>0,all(is.finite(p$y)),all(is.finite(p$dsen)))
    d[,label:=paste0(substr(feature,1,23),"  ·  ",ifelse(block=="Shared","Shared",short_tissue(block)))]
    d[,label:=factor(make.unique(label),levels=rev(make.unique(label)))]
    a <- ggplot(p,aes(y,dsen))+
      geom_abline(intercept=0,slope=1,linetype=2,colour=grey,linewidth=.35)+
      geom_point(size=.85,alpha=.54,colour=blue)+
      scale_x_continuous(breaks=scales::breaks_pretty(n=4))+
      scale_y_continuous(breaks=scales::breaks_pretty(n=4))+
      labs(title=key,x="Observed GDSC AUC",y="Held-out DSEN AUC")
    b <- ggplot(d,aes(frequency,label,fill=type))+
      geom_col(width=.63,show.legend=FALSE)+scale_fill_manual(values=c(Shared=sky,Tissue=orange))+
      scale_x_continuous(limits=c(0,1),breaks=seq(0,1,.25),labels=scales::label_percent())+
      labs(title=d$fit[1],x="Selection frequency",y=NULL)
    a+b+plot_layout(widths=c(1,1.22))
  })
  save_panel(wrap_plots(rows,ncol=1),figs,paste0("fig4_case_studies",suffix),168)
  if(!active_only && length(active)>=3L && !all(names(records) %in% active))
    case_studies(figs,tables,metrics,ar,fm,tg,read_candidate,active_only=TRUE)
}
make_figures <- function(figs,tables,metrics,tab,hp,ar,fm,tg,read_candidate) {
  overview(figs,metrics$perf,hp)
  characterization(figs,tab)
  case_studies(figs,tables,metrics,ar,fm,tg,read_candidate)
  writeLines(c(
    sprintf("Fig 2. Nested five-fold prediction for %d drugs. Blue indicates EN wins, orange DSEN wins and gray exact ties. Positive reductions favor DSEN. Infinity marks full-cohort EN fallback.",nrow(hp)),
    sprintf("Fig 3. Any curated target recovered among %d annotated drugs at inclusive frequency cutoffs. Stable features meet the 50%% cutoff. The tissue union counts each feature once per drug. Structural zeros arise from EN fallback.",tab$recovery$n_drugs[1]),
    "Fig 4. Left panels use audited nested predictions. The dashed line marks equality. Right panels show up to three positive-frequency features per block type, ranked by frequency and then absolute mean coefficient. Blue indicates shared effects and orange indicates tissue deviations. Finite candidates are labeled when the full-cohort rule chose EN.",
    if(length(ar)>3L && file.exists(file.path(figs,"fig4_case_studies_active.pdf")))
      "The active-only companion uses primary DSEN models with observed tissue selections. Additional cases were chosen in descending order of audited MSE reduction.",
    sprintf("Each full-cohort selection frequency uses %d bootstrap draws.",ar[[1]]$dsen_bootstrap$nboot)),
    file.path(figs,"captions.txt"))
}
