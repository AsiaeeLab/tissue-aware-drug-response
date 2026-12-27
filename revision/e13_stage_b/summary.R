# Metric definitions and paired comparisons ported from E3b finalization.
safe_avg <- function(x,fun=mean) if(any(is.finite(x))) fun(x[is.finite(x)]) else NA_real_
# Use the same rule for correlations and their pooled and within-tissue counts.
constant_prediction_vector <- function(x) sd(x) == 0 || diff(range(x)) <= 1e-12
e3b_correlation <- function(x,y,method='spearman',minimum=3L,zero=FALSE) {
 ok <- is.finite(x)&is.finite(y); x<-x[ok];y<-y[ok]
 if(length(x)<minimum || sd(y)==0) return(NA_real_)
 if(constant_prediction_vector(x)) return(if(zero) 0 else NA_real_)
 cor(x,y,method=method)
}

e3b_metric_tables <- function(p,inventory,zero=FALSE) {
 keys<-c('drug','direction','dataset','method','partition','tissue_scope')
 wt<-p[,.(n=.N,n_finite=sum(is.finite(prediction)&is.finite(y)),
   constant_prediction=constant_prediction_vector(prediction),constant_outcome=uniqueN(y)==1L,
   spearman=e3b_correlation(prediction,y,minimum=10L,zero=zero)),by=c(keys,'tissue')]
 wt[,zero_scored:=zero & n_finite>=10 & constant_prediction & !constant_outcome]
 m<-p[,.(n=.N,n_finite=sum(is.finite(prediction)&is.finite(y)),
   n_rrid_alias=sum(overlap=='shared_rrid_alias'),
   constant_prediction=constant_prediction_vector(prediction),constant_outcome=uniqueN(y)==1L,
   spearman=e3b_correlation(prediction,y,zero=zero),
   pearson=e3b_correlation(prediction,y,'pearson',zero=zero)),by=keys]
 wm<-wt[,.(n_tissues_ge10=sum(n>=10),n_tissues_defined=sum(is.finite(spearman)),
   n_tissues_zero_scored=sum(zero_scored),within_tissue_spearman=safe_avg(spearman)),by=keys]
 m<-merge(m,wm,by=keys)
 scaffold<-unique(p[,.(drug,direction,dataset,method)])[
   ,CJ(partition=c('independent','shared'),tissue_scope=c('seen','unseen')),by=.(drug,direction,dataset,method)]
 m<-merge(scaffold,m,by=keys,all.x=TRUE)
 m<-m[!(method=="tglasso" & tissue_scope=="unseen")]
 for(nm in c('n','n_finite','n_rrid_alias','n_tissues_ge10','n_tissues_defined','n_tissues_zero_scored'))
   set(m,which(is.na(m[[nm]])),nm,0L)
 m[,zero_scored:=zero & n_finite>=3 & !is.na(constant_prediction) & constant_prediction & !constant_outcome]
 fits<-inventory[,.(n_selected=sum(n_selected)),by=.(drug,direction,method)]
 fits[,direction:=ifelse(direction=='GDSC','GDSC_to_external','CTRP_to_GDSC')]
 m<-merge(m,fits,by=c('drug','direction','method'),all.x=TRUE)
 m[,no_features_selected:=!is.na(n_selected)&n_selected==0]
 group<-setdiff(keys,'drug')
 summary<-m[,.(n_drugs=.N,n_with_rows=sum(n>0),n_spearman_defined=sum(is.finite(spearman)),
   n_pearson_defined=sum(is.finite(pearson)),n_constant_prediction=sum(constant_prediction %in% TRUE),
   n_no_feature_fits=sum(no_features_selected & n>0),n_zero_scored=sum(zero_scored),
   median_spearman=safe_avg(spearman,median),median_pearson=safe_avg(pearson,median),
   median_within_tissue=safe_avg(within_tissue_spearman,median),
   n_within_defined=sum(is.finite(within_tissue_spearman)),
   fraction_positive_within=safe_avg(as.numeric(within_tissue_spearman>0))),by=group]
 list(per_drug_metrics=m,per_tissue_metrics=wt,summary=summary)
}

e3b_paired_tests <- function(m) {
 keys<-c('drug','direction','dataset','partition','tissue_scope')
 metrics<-c('spearman','pearson','within_tissue_spearman'); rows<-list()
 for(unit in c('gdsc_column','base_compound')) {
   mm<-copy(m)
   if(unit=='base_compound') {
     mm[,base:=sub('_repl_.*$','',drug)];setorder(mm,drug)
     mm<-mm[,.SD[1],by=c('base',setdiff(keys,'drug'),'method')]
   }
   for(other in setdiff(methods_primary,'dsen')) {
     z<-merge(mm[method=='dsen',c(keys,metrics),with=FALSE],
       mm[method==other,c(keys,metrics),with=FALSE],by=keys,suffixes=c('_dsen','_other'))
     if(!nrow(z)) next
     for(metric in metrics) {
       a<-paste0(metric,'_dsen'); b<-paste0(metric,'_other')
       rows[[length(rows)+1L]]<-z[,{
         ok<-is.finite(get(a))&is.finite(get(b)); delta<-get(a)[ok]-get(b)[ok]
         list(n_pairs=sum(ok),n_dsen_better=sum(delta>0),n_ties=sum(delta==0),
           median_difference=safe_avg(delta,median),
           p=if(!length(delta)) NA_real_ else if(all(delta==0)) 1 else
             suppressWarnings(wilcox.test(delta,exact=FALSE)$p.value))
       },by=setdiff(keys,'drug')][,`:=`(comparison=paste('dsen',other,sep='_vs_'),
         metric=metric,unit=unit,family=if(other=='tmean') 'tissue_mean_reference' else 'model_comparisons')]
     }
   }
 }
 tests<-rbindlist(rows)
 # Group model comparisons together and keep the tissue mean reference separate.
 tests[,p_bh:=p.adjust(p,'BH'),by=.(direction,dataset,partition,tissue_scope,unit,metric,family)]
 tests[]
}

e3b_permutation <- function(mat,B) {
 stopifnot(is.matrix(mat),nrow(mat)==ncol(mat))
 n<-nrow(mat);obs<-safe_avg(diag(mat))
 null<-if(n>=2) replicate(B,safe_avg(mat[cbind(seq_len(n),sample(seq_len(n)))])) else numeric()
 finite<-null[is.finite(null)]
 list(summary=data.table(n_compounds=n,n_matched_defined=sum(is.finite(diag(mat))),
   observed_mean=obs,observed_median=safe_avg(diag(mat),median),null_mean=safe_avg(null),
   null_q025=if(length(finite)) unname(quantile(finite,.025)) else NA_real_,
   null_q975=if(length(finite)) unname(quantile(finite,.975)) else NA_real_,
   permutations=length(null),n_null_defined=length(finite),
   p=if(is.finite(obs)&&length(finite)) (1+sum(finite>=obs))/(1+length(finite)) else NA_real_,
   status=if(n<2) 'fewer_than_2_compounds' else if(!is.finite(obs)) 'undefined_signatures' else 'complete'),
   draws=data.table(permutation=seq_along(null),null_mean=null))
}

# Keep the actual selected model (possibly EN) distinct from the finite candidate.
diagnostics <- function(u,f) {
  a <- f$fits
  r <- f$decisions
  ans <- data.table(drug=u$drug,direction=u$direction,n_train=length(u$y),
    n_tissues=uniqueN(u$tissue),n_validation=nrow(u$validation),p_screen=length(f$mu),
    mutations_dropped=f$mutations_dropped,reference=a$en_ti$reference,
    use_dsen=r$use_dsen["dsen"],use_dsen_p05se=r$use_dsen["dsen_p05se"],
    use_dsen_argmin=r$use_dsen["dsen_argmin"],d_bar=r$d_bar,se_d=r$se_d,t_stat=r$t_stat,
    rf_mtry=a$rf$mtry,rf_min_node_size=a$rf$min.node.size,rf_oob_mse=a$rf$oob_mse,
    rf_trees=a$rf$num.trees,rf_seed=a$rf$seed,tg_tissues=length(a$tglasso$by_tissue),
    peak_rss_kib=f$peak_rss_kib)
  for (arm in c("en","en_ti","dsen","dsen_finite")) {
    for (field in c("alpha","tau","frac_idx","frac","lambda_max","lambda"))
      ans[[paste(arm,field,sep="_")]] <- a[[arm]][[field]]
    ans[[paste0(arm,"_n_shared")]] <- nrow(a[[arm]]$shared)
    ans[[paste0(arm,"_n_deviations")]] <- sum(vapply(a[[arm]]$deviations,nrow,0L))
  }
  for (family in names(f$best)) {
    tag <- if (family=="dsen") "dsen_finite" else family
    ans[[paste0(tag,"_cv_mse")]] <- f$best[[family]]$inner_mse
    for (k in 1:5) ans[[paste0(tag,"_fold_",k)]] <- f$best[[family]]$inner_fold_mse[k]
  }
  for (stage in names(f$timing)) ans[[paste0(stage,"_seconds")]] <- f$timing[[stage]]
  ans
}
report_unit <- function(u,f) {
  direction <- if (u$direction=="forward") "GDSC" else "CTRP"
  inv <- rbindlist(lapply(all_arms,function(arm) {
    fit <- f$fits[[arm]]
    count <- if (!is.null(fit$shared)) nrow(fit$shared)+sum(vapply(fit$deviations,nrow,0L)) else NA_integer_
    data.table(drug=u$drug,direction=direction,method=arm,n_selected=count)
  }))
  # Row order and the dataset-qualified test IDs are validated in read_unit.
  rows <- cbind(as.data.table(u$validation),as.data.table(f$pred))
  list(rows=rows,inventory=inv,diagnostics=diagnostics(u,f),
       blocks=signature_blocks(u,f))
}
prediction_reports <- function(rows,inventory) {
  p <- melt(rows,measure.vars=all_arms,variable.name="method",value.name="prediction",
            variable.factor=FALSE)
  p <- p[!(method=="tglasso" & tissue_scope=="unseen")]
  stopifnot(all(is.finite(p$prediction)),all(is.finite(p$y)))
  policies <- c("zero","drop_na")
  both <- lapply(policies,function(policy) {
    tab <- e3b_metric_tables(p,inventory,zero=policy=="zero")
    m <- tab$per_drug_metrics
    sm <- tab$summary[!(partition=="shared" & tissue_scope=="unseen")]
    paired <- e3b_paired_tests(m[method %in% methods_primary &
                                  !(partition=="shared" & tissue_scope=="unseen")])
    lapply(list(summary=sm,per_drug=m,pairwise=paired),function(z) {
      z[,constant_correlation:=policy]
      z[,stratum:=paste(partition,tissue_scope,sep="_")]
      z[]
    })
  })
  merge_policies <- function(key) rbindlist(lapply(both,"[[",key))
  sm <- merge_policies("summary")
  m <- merge_policies("per_drug")
  tests <- merge_policies("pairwise")
  primary <- sm[method %in% methods_primary]
  stopifnot(!any(tests$tissue_scope=="unseen" & tests$comparison=="dsen_vs_tglasso"),
            !anyDuplicated(m,by=c("drug","direction","dataset","method","stratum","constant_correlation")),
            !any(m[constant_correlation=="drop_na"]$zero_scored))
  list(summary_predictions=primary,per_drug_predictions=m[method %in% methods_primary],
       pairwise_tests=tests,
       sensitivity_summary=sm[!method %in% methods_primary],
       sensitivity_per_drug=m[!method %in% methods_primary])
}
write_report <- function(tab,path) {
  stopifnot(nrow(tab)>0L,!anyDuplicated(names(tab)))
  publish(path,function(tmp) {
    fwrite(tab,tmp,na="NA",nThread=1L)
    checked <- fread(tmp,na.strings="NA",nThread=1L)
    stopifnot(identical(dim(checked),dim(tab)),identical(names(checked),names(tab)))
  })
}
summarize_units <- function(units,features,out,fp,B) {
  start <- clock_sec()
  # Summary sources are versioned separately so a CSV change cannot discard fits.
  source_md5 <- checked_md5(c("summary.R","signatures.R"))
  parts <- lapply(units,function(u) report_unit(u,read_unit(out,u,fp)))
  rows <- rbindlist(lapply(parts,"[[","rows"),use.names=TRUE)
  cohorts <- cohort_summary(rows)
  if (fp$mode=="production") compare_cohorts(cohorts)
  predictions <- prediction_reports(rows,rbindlist(lapply(parts,"[[","inventory")))
  signatures <- signature_reports(parts,features,B)
  files <- c(predictions,signatures,list(cohort_summary=cohorts,
             selection_diagnostics=rbindlist(lapply(parts,"[[","diagnostics"))))
  validate_reports(files,fp$mode)
  paths <- file.path(out,paste0(names(files),".csv"))
  for (i in seq_along(files)) write_report(files[[i]],paths[i])
  stopifnot(identical(checked_md5(names(source_md5)),source_md5))
  provenance <- list(fit_fingerprint=checksum(fp),source_md5=source_md5,
                     reports=checked_md5(paths),permutations=B,global_seed=7L,tissue_seed=42L,
                     msigdb="2026.1.Hs",seconds=clock_sec()-start)
  atomic_rds(provenance,file.path(out,"reports.rds"))
  message("Verified ",length(files)," CSVs in ",round(provenance$seconds,2)," s in ",out)
}
validate_reports <- function(files,mode) {
  sm <- files$summary_predictions
  paired <- files$pairwise_tests
  diagnostic <- files$selection_diagnostics
  perm <- files$permutation_summary
  n <- if (mode=="smoke") c(ctrp=2L,gcsi=2L,gdsc=2L) else c(ctrp=79L,gcsi=17L,gdsc=77L)
  B <- if (mode=="smoke") 100L else 1000L
  valid <- if (mode=="smoke") 2L else 68L
  stopifnot(nrow(diagnostic)==if (mode=="smoke") 4L else 162L,
            nrow(sm)==2L*3L*(6L+5L+6L),all(sm$n_drugs==n[sm$dataset]),
            nrow(paired)==2L*3L*2L*3L*(5L+4L+5L),
            all(paired$n_pairs<=n[paired$dataset]),all(paired$n_pairs>=0),
            all(sm[method=="tmean" & constant_correlation=="zero" & n_within_defined>0,
                   median_within_tissue]==0),
            nrow(perm[block %in% c("EN","Shared")])==9L,
            all(perm[block %in% c("EN","Shared"),n_compounds]==valid),
            all(perm[n_compounds>=2,permutations]==B),all(perm[n_compounds<2,permutations]==0L))
}
