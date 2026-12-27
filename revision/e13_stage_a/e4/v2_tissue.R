# Tissue-fixed gene-label null: the same gene permutation is used for every
# drug in a tissue, preserving repeated selections and the selection burden.
perm_p<-v2_perm_p
inp <- readRDS(file.path(out4,'inputs.rds'))
manifest <- fread(file.path(out4,'scenario_manifest.csv'))
criteria <- list(z_gt_1=inp$z>1,z_lt_minus1=inp$z< -1,abs_z_gt_1=abs(inp$z)>1,argmax=inp$top)
exgenes <- rownames(inp$means); tissues <- colnames(inp$means)
results <- list(); nulls <- list(); removals <- list()
# MH OR using strata-specific 2x2 tables, no fabricated independent-gene CIs.
mh <- function(a,n,b,m) {
  ok <- n>0 & m>0; a<-a[ok];n<-n[ok];b<-b[ok];m<-m[ok]
  if(!length(n)) return(NA_real_)
  num<-sum(a*(m-b)/(n+m));den<-sum((n-a)*b/(n+m))
  if(den==0) return(if(num>0) Inf else NA_real_)
  num/den
}
for(sc in manifest$scenario) {
  message('Tissue-fixed tests: ',sc)
  sel <- readRDS(file.path(manifest[scenario==sc,directory],'selections.rds'))
  conditional <- grepl('no_extreme',sc)
  for(th in c(.5,.3)) {
    g <- sel$genes[threshold==th]
    inv <- sel$inventory[threshold==th & block=='Tissue']
    per <- list(); draws <- list()
    for(tis in tissues) {
      k<-match(tis,tissues); ds<-inv[tissue==tis,drug]
      # For the filtered sensitivity the null and the shared comparator must
      # also condition on |z|<=1; forced-zero criteria are not inferential tests.
      eligible <- if(conditional) which(is.finite(inp$z[,k]) & abs(inp$z[,k])<=1) else seq_along(exgenes)
      tg<-lapply(ds,function(d) intersect(g[drug==d & block=='Tissue' & tissue==tis,gene],exgenes[eligible]))
      sg<-lapply(ds,function(d) intersect(g[drug==d & block=='Shared',gene],exgenes[eligible]))
      nt<-lengths(tg);ns<-lengths(sg);matched<-nt>0 & ns>0
      weights<-function(ss) tabulate(match(unlist(ss,use.names=FALSE),exgenes[eligible]),nbins=length(eligible))
      wt<-weights(tg);wm<-weights(tg[matched]);ws<-weights(sg[matched])
      f<-do.call(cbind,lapply(criteria,function(z) as.numeric(z[eligible,k])))
      set.seed(seed+100L+k)
      h<-array(NA_real_,c(B+1L,4L,3L))
      h[1,,1]<-as.numeric(crossprod(wt,f));h[1,,2]<-as.numeric(crossprod(wm,f));h[1,,3]<-as.numeric(crossprod(ws,f))
      if(!sum(nt)) h[]<-0 else for(b in seq_len(B)) {
        fp<-f[sample.int(nrow(f)),,drop=FALSE]
        h[b+1L,,1]<-as.numeric(crossprod(wt,fp))
        h[b+1L,,2]<-as.numeric(crossprod(wm,fp))
        h[b+1L,,3]<-as.numeric(crossprod(ws,fp))
      }
      draws[[tis]]<-h
      for(cr in names(criteria)) {
        cidx<-match(cr,names(criteria)); a<-h[1,cidx,1];n<-sum(nt); at<-h[1,cidx,2];ash<-h[1,cidx,3]
        base<-mean(f[,cidx]); exp<-n*base;nm<-sum(nt[matched]);sm<-sum(ns[matched])
        # A random permutation assigns exactly G*base hits without replacement
        # to G genes. Repeated selections of a gene share one indicator.
        G <- length(wt)
        hit_var <- if(G>1) base*(1-base)*(G*sum(as.numeric(wt)^2)-sum(wt)^2)/(G-1) else 0
        null_or<-log(odds(h[-1,cidx,2],nm,h[-1,cidx,3],sm))
        testable<-n>0 && base>0 && base<1
        per[[length(per)+1L]]<-data.table(scenario=sc,threshold=th,tissue=tis,criterion=cr,
          n_blocks=length(ds),n_nonempty_blocks=sum(nt>0),tissue_expression_mapped=n,
          tissue_specific=a,tissue_fraction=if(n>0)a/n else NA_real_,background_genes=length(eligible),
          background_fraction=base,expected_hits=exp,null_hit_variance=hit_var,observed_minus_expected=a-exp,
          odds_ratio_vs_null=if(n>0)odds(a,n,exp,n) else NA_real_,
          permutation_p_vs_null=if(testable)perm_p(a,h[-1,cidx,1]) else NA_real_,
          matched_blocks=sum(matched),matched_tissue_n=nm,matched_tissue_specific=at,matched_shared_n=sm,
          matched_shared_specific=ash,shared_fraction=if(sm>0)ash/sm else NA_real_,
          odds_ratio_vs_shared=if(nm>0 && sm>0)odds(at,nm,ash,sm) else NA_real_,
          permutation_p_vs_shared=if(testable && nm>0 && sm>0)perm_p(log(odds(at,nm,ash,sm)),null_or) else NA_real_,
          statistic='Per-tissue observed minus expected; corrected descriptive OR',n_permutations=B,
          conditional_background=conditional)
      }
    }
    per<-rbindlist(per)
    for(cr in names(criteria)) {
      q<-per[criterion==cr];cidx<-match(cr,names(criteria))
      hh<-sapply(draws,function(z)z[,cidx,1]);ht<-sapply(draws,function(z)z[,cidx,2]);hs<-sapply(draws,function(z)z[,cidx,3])
      null_stat<-rowSums(hh)-sum(q$expected_hits)
      null_mh<-vapply(seq_len(B+1L),function(b) mh(ht[b,],q$matched_tissue_n,hs[b,],q$matched_shared_n),1.)
      testable<-any(q$background_fraction>0 & q$background_fraction<1 & q$tissue_expression_mapped>0)
      combined<-data.table(scenario=sc,threshold=th,tissue='Combined',criterion=cr,
        n_blocks=sum(q$n_blocks),n_nonempty_blocks=sum(q$n_nonempty_blocks),tissue_expression_mapped=sum(q$tissue_expression_mapped),
        tissue_specific=sum(q$tissue_specific),tissue_fraction=sum(q$tissue_specific)/sum(q$tissue_expression_mapped),
        background_genes=NA_integer_,background_fraction=sum(q$expected_hits)/sum(q$tissue_expression_mapped),
        expected_hits=sum(q$expected_hits),null_hit_variance=sum(q$null_hit_variance),observed_minus_expected=sum(q$observed_minus_expected),
        odds_ratio_vs_null=mh(q$tissue_specific,q$tissue_expression_mapped,q$expected_hits,q$tissue_expression_mapped),
        permutation_p_vs_null=if(testable)perm_p(null_stat[1],null_stat[-1]) else NA_real_,
        matched_blocks=sum(q$matched_blocks),matched_tissue_n=sum(q$matched_tissue_n),matched_tissue_specific=sum(q$matched_tissue_specific),
        matched_shared_n=sum(q$matched_shared_n),matched_shared_specific=sum(q$matched_shared_specific),
        shared_fraction=sum(q$matched_shared_specific)/sum(q$matched_shared_n),odds_ratio_vs_shared=null_mh[1],
        permutation_p_vs_shared=if(testable)perm_p(null_mh[1],null_mh[-1]) else NA_real_,
        statistic='Sum of tissue-specific observed minus expected; MH descriptive OR',n_permutations=B,conditional_background=conditional)
      results[[length(results)+1L]]<-rbind(q,combined)
      nulls[[paste(sc,th,cr,sep='/')]]<-list(tissues=tissues,hits=hh,matched_tissue_hits=ht,matched_shared_hits=hs,
        observed_minus_expected=null_stat,mh_vs_shared=null_mh)
    }
  }
}
rt<-rbindlist(results)
rt[,permutation_q_vs_null:=p.adjust(permutation_p_vs_null,'BH'),by=.(scenario,threshold)]
rt[,permutation_q_vs_shared:=p.adjust(permutation_p_vs_shared,'BH'),by=.(scenario,threshold)]
put(rt,'tissue_specificity_sensitivities.csv');put(rt[scenario=='all'],'tissue_specificity.csv')
saveRDS(nulls,file.path(out4,'tissue_fixed_null_statistics.rds'))
# Also retain the auditor's exact selected-block column expectation as a
# descriptive background sensitivity (not the v2 permutation distribution).
sel<-readRDS(file.path(out4,'selections.rds'));auditrows<-list()
for(th in c(.5,.3)) {
  g<-sel$genes[threshold==th & block=='Tissue' & gene%in%exgenes]
  inv<-sel$inventory[threshold==th & block=='Tissue',.(drug,tissue)]
  inv[,n_tissues:=.N,by=drug]
  for(cr in names(criteria)) {
    flag<-criteria[[cr]]
    nn<-g[,.(n=.N),by=.(drug,tissue)]
    hits<-if(nrow(g)) g[,as.list(colSums(flag[gene,,drop=FALSE])),by=.(drug,tissue)] else {
      empty<-g[,.(drug,tissue)]
      for(t in tissues) set(empty,j=t,value=numeric())
      empty
    }
    b<-merge(inv,merge(nn,hits,by=c('drug','tissue')),by=c('drug','tissue'),all.x=TRUE)
    for(col in c('n',tissues))set(b,which(is.na(b[[col]])),col,0)
    for(t in tissues) {
      eligible_drugs<-inv[tissue==t,drug];q<-b[drug%in%eligible_drugs];o<-b[tissue==t]
      rate<-if(sum(q$n)) sum(q[[t]]/q$n_tissues)/sum(q$n/q$n_tissues) else NA_real_
      auditrows[[length(auditrows)+1L]]<-data.table(threshold=th,criterion=cr,tissue=t,
        n=sum(o$n),observed=sum(o[[t]]),column_null_fraction=rate,expected=sum(o$n)*rate)
    }
  }
}
put(rbindlist(auditrows),'audit_column_expectation.csv')
