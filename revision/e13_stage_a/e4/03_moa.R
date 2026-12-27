inp <- readRDS(file.path(out4,'inputs.rds')); sel <- readRDS(file.path(out4,'selections.rds'))
gs <- readRDS(file.path(out4,'genesets.rds'))
drugs <- sel$drugs; n <- length(drugs); universe <- inp$universe
idx <- t(combn(seq_len(n),2)); ii<-idx[,1]; jj<-idx[,2]
repl <- sub('_repl_.*$','',drugs[ii])==sub('_repl_.*$','',drugs[jj])
targets <- fread(file.path(root,'data/drug_targets_curated.csv'))
aliases <- fread(file.path(root,'data/gene_name_mapping.csv'))
targets[,target_gene:=toupper(target_gene)]
j <- match(targets$target_gene,toupper(aliases$alias)); targets$target_gene[!is.na(j)]<-toupper(aliases$hgnc_symbol[j[!is.na(j)]])
targets <- targets[drug_name%in%drugs & source!='not_found']
tsets <- lapply(drugs,function(d) unique(targets[drug_name==d & target_gene%in%universe,target_gene]))
psets <- lapply(drugs,function(d) unique(targets[drug_name==d & !is.na(target_pathway) &
  !target_pathway%in%c('Other','Other, kinases','Unclassified',''),target_pathway]))
overlap <- function(s) as.matrix(crossprod(incidence(s,unique(unlist(s)))))>0
tm <- overlap(tsets); pm <- overlap(psets)
pok <- lengths(psets)>0; tok <- lengths(tsets)>0
diffm <- outer(pok,pok,'&') & !pm & !tm
put(data.table(drug=drugs,targets=vapply(tsets,paste,character(1),collapse=';'),
  pathways=vapply(psets,paste,character(1),collapse=';'),n_targets=lengths(tsets),n_pathways=lengths(psets)), 'drug_annotations.csv')
meta <- data.table(drug1=drugs[ii],drug2=drugs[jj],replicate_pair=repl,
  same_target=tm[idx],same_pathway=pm[idx],different_pathway=diffm[idx],
  shared_tissues=vapply(seq_len(nrow(idx)),function(k) length(intersect(sel$tissues[[ii[k]]],sel$tissues[[jj[k]]])),integer(1)))
put(meta,'pair_annotations.csv')
# Whole annotation bundles move together between drug labels. Keep the observed
# replicate-pair exclusion fixed, and apply it to every permutation.
set.seed(seed); permutations <- cbind(seq_len(n), replicate(B,sample.int(n)))
pos_t <- pos_p <- neg <- matrix(FALSE,nrow(idx),B+1L)
for(b in seq_len(B+1L)) {
  a <- permutations[ii,b]; c <- permutations[jj,b]; ind<-cbind(a,c)
  pos_t[,b]<-tm[ind] & !repl; pos_p[,b]<-pm[ind] & !repl; neg[,b]<-diffm[ind] & !repl
}
saveRDS(permutations,file.path(out4,'drug_label_permutations.rds'))
sets_by_collection <- lapply(split(gs,gs$collection),function(g) {
  ss <- lapply(split(g$gene,g$gs_name),intersect,y=universe)
  ss[lengths(ss)>=5 & lengths(ss)<=5000]
})
put(rbindlist(lapply(names(sets_by_collection),function(co) data.table(collection=co,
  pathway=names(sets_by_collection[[co]]),universe_size=length(universe),set_size=lengths(sets_by_collection[[co]])))), 'enrichment_set_sizes.csv')
smats <- lapply(sets_by_collection,incidence,universe=universe)
similarities <- function(ss, save_profiles=FALSE, th=NA_real_, block='') {
  x <- incidence(ss,universe); cross <- as.matrix(crossprod(x)); sizes<-lengths(ss)
  den<-outer(sizes,sizes,'+')-cross
  jac<-cross/den; jac[den==0]<-NA_real_ # both empty undefined; exactly one empty zero
  jac0<-jac; jac0[den==0]<-0
  ans<-list(Gene_Jaccard=jac,Gene_Jaccard_empty0=jac0)
  for(co in names(smats)) {
    hits<-as.matrix(crossprod(smats[[co]],x)); m<-as.numeric(colSums(smats[[co]]))
    prof<-matrix(-phyper(as.vector(hits)-1,rep(m,ncol(x)),length(universe)-rep(m,ncol(x)),
      rep(sizes,each=length(m)),lower.tail=FALSE,log.p=TRUE)/log(10),nrow=length(m))
    ans[[paste0(co,'_correlation')]]<-suppressWarnings(cor(prof))
    if(save_profiles) {
      put(data.table(threshold=th,block=block,collection=co,drug=rep(drugs,each=nrow(prof)),
        pathway=rep(names(sets_by_collection[[co]]),n),minus_log10_p=as.vector(prof)),
        sprintf('enrichment_profiles_%s_%s_%s.csv',th,block,gsub(':','_',co)))
    }
  }
  ans
}
# Tie-aware AUROC from binned ordered scores, without repeated sorting.
stats_for <- function(score, pos, negatives) {
  valid<-is.finite(score); levels<-sort(unique(score[valid])); bins<-match(score[valid],levels)
  out<-matrix(NA_real_,ncol(pos),4,dimnames=list(NULL,c('auc','difference','npos','nneg')))
  for(b in seq_len(ncol(pos))) {
    p<-pos[valid,b]; q<-negatives[valid,b]; np<-sum(p); nq<-sum(q)
    out[b,3:4]<-c(np,nq)
    if(np && nq) {
      bp<-tabulate(bins[p],length(levels)); bq<-tabulate(bins[q],length(levels))
      out[b,]<-c(sum(bp*(cumsum(bq)-bq/2))/(np*nq),sum(levels*bp)/np-sum(levels*bq)/nq,np,nq)
    }
  }
  out
}
summary_rows<-list(); auc_rows<-list(); pathway_rows<-list(); pair_rows<-list()
for(th in c(.5,.3)) {
  g<-sel$genes[threshold==th]
  take<-function(block_name,tis=NULL) lapply(drugs,function(d) {
    if(is.null(tis)) unique(g[drug==d & block==block_name,gene]) else unique(g[drug==d & block=='Tissue' & tissue==tis,gene])
  })
  base<-list(Shared=take('Shared'),Tissue_union=take('Tissue'),EN=take('EN'))
  sims<-lapply(names(base),function(bl) similarities(base[[bl]],TRUE,th,bl)); names(sims)<-names(base)
  sums<-lapply(sims[[1]],function(z) matrix(0,n,n)); ns<-sums
  tissue_pair_rows<-list()
  for(tis in colnames(inp$means)) {
    present<-vapply(sel$tissues,function(v) tis%in%v,logical(1)); valid<-outer(present,present,'&')
    ss<-similarities(take('Tissue',tis))
    for(metric in names(ss)) {
      v<-ss[[metric]]; ok<-valid & is.finite(v)
      sums[[metric]][ok]<-sums[[metric]][ok]+v[ok]; ns[[metric]][ok]<-ns[[metric]][ok]+1
      pp<-copy(meta[valid[idx]])
      pp[,`:=`(threshold=th,tissue=tis,metric=metric,similarity=v[idx][valid[idx]])]
      tissue_pair_rows[[length(tissue_pair_rows)+1L]]<-pp
    }
  }
  put(rbindlist(tissue_pair_rows),paste0('pair_tissue_similarities_',th,'.csv.gz'))
  sims$Tissue_mean<-Map(function(s,k) {a<-s/k;a[k==0]<-NA_real_;a},sums,ns)
  for(bl in names(sims)) for(metric in names(sims[[bl]])) {

    # Numerical ties must survive CSV serialization; otherwise roundoff-level
    # differences in equal correlations can change ranks on re-import.
    score<-round(sims[[bl]][[metric]][idx],12)
    pr<-copy(meta); pr[,`:=`(threshold=th,block=bl,metric=metric,similarity=score,
      n_evaluable_tissues=if(bl=='Tissue_mean') ns[[metric]][idx] else NA_integer_)]
    pair_rows[[length(pair_rows)+1]]<-pr
    cl<-list(same_target=meta$same_target & !repl,same_pathway=meta$same_pathway & !repl,
      different_pathway=meta$different_pathway & !repl,replicate=meta$replicate_pair)
    for(cc in names(cl)) summary_rows[[length(summary_rows)+1]]<-data.table(threshold=th,block=bl,metric=metric,class=cc,
      n_pairs=sum(cl[[cc]]),n_evaluable=sum(cl[[cc]] & is.finite(score)),mean_similarity=safe_mean(score[cl[[cc]]]),
      median_similarity=if(any(is.finite(score[cl[[cc]]]))) median(score[cl[[cc]]],na.rm=TRUE) else NA_real_)
    for(task in c('same_target','same_pathway')) {
      st<-stats_for(score,if(task=='same_target') pos_t else pos_p,neg)
      auc_rows[[length(auc_rows)+1]]<-data.table(threshold=th,block=bl,metric=metric,task=task,
        auroc=st[1,1],mean_difference=st[1,2],n_positive=st[1,3],n_negative=st[1,4],
        permutation_p=perm_p(st[1,1],st[-1,1]),mean_difference_p=perm_p(st[1,2],st[-1,2]),
        n_permutations=B,null_auc_mean=safe_mean(st[-1,1]))
    }
    for(path in sort(unique(unlist(psets)))) {
      has<-vapply(psets,function(p) path%in%p,logical(1)); within<-has[ii]&has[jj]&!repl
      # Keep singleton pathways with NA scores for small smoke cohorts.
      pathway_rows[[length(pathway_rows)+1]]<-data.table(threshold=th,block=bl,metric=metric,pathway=path,
        n_drugs=sum(has),n_pairs=sum(within),n_evaluable=sum(within & is.finite(score)),
        mean_similarity=safe_mean(score[within]),different_pathway_mean=safe_mean(score[meta$different_pathway & !repl]))
    }
  }
}
au<-rbindlist(auc_rows); au[,permutation_q:=p.adjust(permutation_p,'BH'),by=threshold]
put(au,'auroc.csv'); put(rbindlist(summary_rows),'pair_class_summary.csv')
put(rbindlist(pathway_rows),'per_pathway_consistency.csv')
pp<-rbindlist(pair_rows); put(pp,'pair_similarities.csv'); put(pp[replicate_pair==TRUE],'replicate_pair_similarities.csv')
writeLines(capture.output(sessionInfo()),file.path(out4,'moa_session.txt'))
