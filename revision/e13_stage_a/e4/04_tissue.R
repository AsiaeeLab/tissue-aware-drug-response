inp<-readRDS(file.path(out4,'inputs.rds')); sel<-readRDS(file.path(out4,'selections.rds'))
gs<-readRDS(file.path(out4,'genesets.rds')); tissues<-colnames(inp$means); T<-length(tissues)
exgenes<-rownames(inp$means); results<-list(); details<-list(); pathway_results<-list(); breadth<-list()
for(th in c(.5,.3)) {
  g<-sel$genes[threshold==th]
  blocks<-sel$inventory[threshold==th & block=='Tissue',.(drug,tissue,n_genes)]
  tg<-lapply(seq_len(nrow(blocks)),function(i) g[drug==blocks$drug[i] & block=='Tissue' & tissue==blocks$tissue[i],gene])
  sg<-lapply(blocks$drug,function(d) g[drug==d & block=='Shared',gene])
  ti<-lapply(tg,match,table=exgenes); si<-lapply(sg,match,table=exgenes)
  ti<-lapply(ti,function(i)i[!is.na(i)]); si<-lapply(si,function(i)i[!is.na(i)])
  nt<-lengths(ti); ns<-lengths(si); observed<-match(blocks$tissue,tissues)
  groups<-split(seq_len(nrow(blocks)),blocks$drug)
  # Shuffle tissue labels of all eligible blocks within each drug, including empty blocks.
  set.seed(seed+1L); assignments<-matrix(observed,nrow(blocks),B+1L)
  for(b in 2:(B+1L)) for(ix in groups) assignments[ix,b]<-sample(observed[ix],length(ix))
  saveRDS(assignments,file.path(out4,paste0('tissue_label_permutations_',th,'.rds')))
  for(criterion in c('z_gt_1','argmax')) {
    flag<-if(criterion=='z_gt_1') inp$z>1 else inp$top
    ht<-t(vapply(ti,function(i) colSums(flag[i,,drop=FALSE]),numeric(T)))
    hs<-t(vapply(si,function(i) colSums(flag[i,,drop=FALSE]),numeric(T)))
    matched<-nt>0 & ns>0
    rates<-array(NA_real_,c(B+1L,T+1L,5L))
    for(b in seq_len(B+1L)) {
      lab<-assignments[,b]; hit_t<-ht[cbind(seq_len(nrow(blocks)),lab)]; hit_s<-hs[cbind(seq_len(nrow(blocks)),lab)]
      for(k in seq_len(T+1L)) {
        ix<-if(k==T+1L) rep(TRUE,nrow(blocks)) else lab==k
        ma<-ix & matched
        rates[b,k,]<-c(sum(hit_t[ix]),sum(nt[ix]),sum(hit_t[ma]),sum(hit_s[ma]),
          if(any(ma)) log(odds(sum(hit_t[ma]),sum(nt[ma]),sum(hit_s[ma]),sum(ns[ma]))) else NA_real_)
      }
    }
    for(k in seq_len(T+1L)) {
      ix<-if(k==T+1L) rep(TRUE,nrow(blocks)) else observed==k
      ma<-ix & matched; null_rate<-rates[-1,k,1]/rates[-1,k,2]
      a<-rates[1,k,1]; n<-rates[1,k,2]; at<-rates[1,k,3]; ash<-rates[1,k,4]
      results[[length(results)+1L]]<-data.table(threshold=th,tissue=if(k==T+1L)'Overall' else tissues[k],criterion=criterion,
        n_blocks=sum(ix),n_nonempty_blocks=sum(ix & nt>0),tissue_gene_occurrences=sum(blocks$n_genes[ix]),
        tissue_expression_mapped=n,tissue_specific=a,tissue_fraction=a/n,
        matched_blocks=sum(ma),matched_tissue_n=sum(nt[ma]),matched_tissue_specific=at,
        matched_shared_n=sum(ns[ma]),matched_shared_specific=ash,
        shared_fraction=ash/sum(ns[ma]),odds_ratio_vs_shared=exp(rates[1,k,5]),
        permutation_p_vs_shared=perm_p(rates[1,k,5],rates[-1,k,5]),
        null_mean_fraction=mean(null_rate,na.rm=TRUE),odds_ratio_vs_null=odds(a,n,n*mean(null_rate,na.rm=TRUE),n),
        permutation_p_vs_null=perm_p(a/n,null_rate),n_permutations=B)
    }
  }
  for(i in seq_len(nrow(blocks))) {
    zt<-match(blocks$tissue[i],tissues); ix<-match(tg[[i]],exgenes)
    if(length(ix)) details[[length(details)+1L]]<-data.table(threshold=th,drug=blocks$drug[i],tissue=blocks$tissue[i],
      gene=tg[[i]],expression_available=!is.na(ix),mean_expression=inp$means[ix,zt],
      z_other7=inp$z[ix,zt],argmax=inp$top[ix,zt],tau=inp$tau[ix])
  }
  for(bl in c('Shared','Tissue','EN')) {
    # Tissue rows preserve drug/tissue occurrences; shared/EN count once per drug.
    ix<-match(g[block==bl,gene],exgenes)
    breadth[[length(breadth)+1L]]<-data.table(threshold=th,block=bl,n_gene_occurrences=length(ix),
      n_expression_mapped=sum(!is.na(ix)),median_tau=median(inp$tau[ix],na.rm=TRUE),mean_tau=mean(inp$tau[ix],na.rm=TRUE))
  }
  # Gene membership is compared on per-drug unions so drugs, not gene rows,
  # are the permutation unit. Zero selections have undefined membership fractions.
  h<-gs[collection=='Hallmark']; ss<-split(h$gene,h$gs_name)
  broad<-c('HALLMARK_P53_PATHWAY','HALLMARK_KRAS_SIGNALING_UP','HALLMARK_KRAS_SIGNALING_DN',
    'HALLMARK_PI3K_AKT_MTOR_SIGNALING','HALLMARK_MTORC1_SIGNALING')
  lineage<-c('HALLMARK_ANDROGEN_RESPONSE','HALLMARK_ESTROGEN_RESPONSE_EARLY','HALLMARK_ESTROGEN_RESPONSE_LATE',
    'HALLMARK_MYOGENESIS','HALLMARK_ADIPOGENESIS','HALLMARK_PANCREAS_BETA_CELLS',
    'HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION')
  ss$Any_Hallmark<-unique(h$gene)
  ss$Broad_signaling_proxy<-unique(h[gs_name%in%broad,gene])
  ss$Lineage_program_proxy<-unique(h[gs_name%in%lineage,gene])
  put(data.table(category=c(rep('Broad_signaling_proxy',length(broad)),rep('Lineage_program_proxy',length(lineage))),
    pathway=c(broad,lineage)),'hallmark_proxy_definitions.csv')
  ds<-lapply(sel$drugs,function(d) unique(g[drug==d & block=='Shared',gene]))
  dt<-lapply(sel$drugs,function(d) unique(g[drug==d & block=='Tissue',gene]))
  n1<-lengths(ds); n2<-lengths(dt); ok<-n1>0 & n2>0
  set.seed(seed+2L); flips<-matrix(sample(c(-1,1),sum(ok)*B,replace=TRUE),sum(ok),B)
  for(pa in names(ss)) {
    a<-vapply(ds,function(v)sum(v%in%ss[[pa]]),integer(1)); b<-vapply(dt,function(v)sum(v%in%ss[[pa]]),integer(1))
    diff<-a[ok]/n1[ok]-b[ok]/n2[ok]; null<-if(length(diff)) as.numeric(crossprod(diff,flips))/length(diff) else rep(NA_real_,B)
    pathway_results[[length(pathway_results)+1L]]<-data.table(threshold=th,pathway=pa,
      shared_gene_occurrences=sum(n1),shared_hits=sum(a),shared_fraction=sum(a)/sum(n1),
      tissue_union_gene_occurrences=sum(n2),tissue_hits=sum(b),tissue_fraction=sum(b)/sum(n2),
      odds_ratio_shared_vs_tissue=if(sum(n1)*sum(n2)>0) odds(sum(a),sum(n1),sum(b),sum(n2)) else NA_real_,
      matched_drugs=sum(ok),mean_paired_fraction_difference=mean(diff),
      paired_permutation_p_two_sided=perm_p(abs(mean(diff)),abs(null)),n_permutations=B)
  }
}
rt<-rbindlist(results)
rt[,permutation_q_vs_null:=p.adjust(permutation_p_vs_null,'BH'),by=threshold]
rt[,permutation_q_vs_shared:=p.adjust(permutation_p_vs_shared,'BH'),by=threshold]
put(rt,'v1_tissue_specificity_reference.csv')
if(!length(details)) details<-list(data.table(threshold=numeric(),drug=character(),tissue=character(),gene=character(),
  expression_available=logical(),mean_expression=numeric(),z_other7=numeric(),argmax=logical(),tau=numeric()))
put(rbindlist(details),'stable_tissue_gene_expression.csv')
put(rbindlist(breadth),'expression_breadth_summary.csv')
pa<-rbindlist(pathway_results);pa[,paired_permutation_q:=p.adjust(paired_permutation_p_two_sided,'BH'),by=threshold]
put(pa,'shared_tissue_hallmark_comparison.csv')
writeLines(capture.output(sessionInfo()),file.path(out4,'tissue_session.txt'))
