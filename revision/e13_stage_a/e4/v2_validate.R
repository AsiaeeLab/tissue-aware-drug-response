stopifnot(v2_perm_p(1,c(0,1,Inf))==.75,v2_perm_p(Inf,c(0,1,Inf))==.5)
m<-fread(file.path(out4,'scenario_manifest.csv'));checks<-character()
for(i in seq_len(nrow(m))) {
  sel<-readRDS(file.path(m$directory[i],'selections.rds'))
  pp<-fread(file.path(m$directory[i],'pair_similarities.csv'));au<-fread(file.path(m$directory[i],'auroc.csv'))
  stopifnot(nrow(pp)==choose(length(sel$drugs),2)*2*4*6)
  for(k in seq_len(nrow(au))) {
    a<-au[k];p<-pp[threshold==a$threshold & block==a$block & metric==a$metric & !replicate_pair & is.finite(similarity)]
    p<-p[p[[a$task]]|different_pathway];positive<-p[[a$task]];np<-sum(positive);nn<-sum(!positive)
    auc<-(sum(rank(p$similarity)[positive])-np*(np+1)/2)/(np*nn)
    stopifnot((!is.finite(auc) && !is.finite(a$auroc)) || abs(auc-a$auroc)<1e-12)
  }
  if(grepl('no_replicates',m$scenario[i]))stopifnot(!any(grepl('_repl_',sel$drugs)))
  if(grepl('no_mapk',m$scenario[i]))stopifnot(!any(grepl('ERK MAPK',fread(file.path(m$directory[i],'drug_annotations.csv'))$pathways,fixed=TRUE)))
  if(grepl('no_extreme',m$scenario[i])) {
    inp<-readRDS(file.path(out4,'inputs.rds'));g<-sel$genes[block=='Tissue']
    z<-inp$z[cbind(match(g$gene,rownames(inp$z)),match(g$tissue,colnames(inp$z)))]
    stopifnot(!any(abs(z)>1,na.rm=TRUE))
  }
  checks<-c(checks,paste(m$scenario[i],': all AUROCs reproduced by independent ranks; exclusions checked.'))
}
ts<-fread(file.path(out4,'tissue_specificity_sensitivities.csv'));nulls<-readRDS(file.path(out4,'tissue_fixed_null_statistics.rds'))
stopifnot(all(ts[is.finite(permutation_p_vs_shared),permutation_p_vs_shared]>=0),all(ts[is.finite(permutation_p_vs_shared),permutation_p_vs_shared]<=1))
diagnostics <- list()
for(key in names(nulls)) {
  parts<-strsplit(key,'/',fixed=TRUE)[[1]];q<-ts[scenario==parts[1]&threshold==as.numeric(parts[2])&criterion==parts[3]]
  co<-q[tissue=='Combined'];q<-q[tissue!='Combined'];z<-nulls[[key]]
  stopifnot(abs(sum(q$expected_hits)-co$expected_hits)<1e-9,
    sum(q$tissue_specific)==co$tissue_specific,all(abs(q$expected_hits-q$background_fraction*q$tissue_expression_mapped)<1e-9),
    nrow(z$hits)==B+1,all(z$hits[1,]==q$tissue_specific))
  # The sample SD can be zero for rare, possible events in 100 draws.
  # Use the exact finite-population SE of the permutation average instead.
  simulated <- colMeans(z$hits[-1,,drop=FALSE])
  se <- sqrt(q$null_hit_variance/B)
  stopifnot(all(is.finite(se)),all(abs(simulated-q$expected_hits)<=6*se+1e-8))
  diagnostics[[key]] <- data.table(test=key,tissue=q$tissue,expectation=q$expected_hits,
                                  simulated=simulated,mc_se=se,empirical_sd=apply(z$hits[-1,,drop=FALSE],2,sd))
  if(is.finite(co$permutation_p_vs_null))stopifnot(abs(co$permutation_p_vs_null-perm_p(z$observed_minus_expected[1],z$observed_minus_expected[-1]))<1e-12)
  if(is.finite(co$permutation_p_vs_shared))stopifnot(abs(co$permutation_p_vs_shared-v2_perm_p(z$mh_vs_shared[1],z$mh_vs_shared[-1]))<1e-12)
  # Independent Mantel-Haenszel calculation with expected, tissue-fixed margins.
  n<-q$tissue_expression_mapped;a<-q$tissue_specific;b<-q$expected_hits;ok<-n>0
  mh<-sum(a[ok]*(n[ok]-b[ok])/(2*n[ok]))/sum((n[ok]-a[ok])*b[ok]/(2*n[ok]))
  if(is.finite(mh))stopifnot(abs(mh-co$odds_ratio_vs_null)<1e-10)
}
put(rbindlist(diagnostics),'permutation_expectation_checks.csv')
checks<-c(checks,'All combined tissue hits, expected counts, MH odds ratios and permutation p values reconciled.')
dr<-fread(file.path(out4,'level_shift_per_drug.csv'))
stopifnot(all(abs(dr$total_ss-dr$between_ss-dr$within_ss)<1e-9*pmax(1,dr$total_ss)),
  all(dr[is.finite(between_fraction),between_fraction]>=-1e-12),all(dr[is.finite(between_fraction),between_fraction]<=1+1e-12))
# Independent per-line recomputation of every variance fraction and offset.
l<-fread(file.path(out4,'level_shift_per_line.csv.gz'),tmpdir=tempdir())
for(s in unique(l$scope))for(d in unique(l$drug)) {
  q<-l[scope==s & drug==d];a<-dr[scope==s & drug==d]
  mu<-ave(q$tissue_contribution,q$tissue,FUN=mean);grand<-mean(q$tissue_contribution)
  stopifnot(abs(sum((mu-grand)^2)-a$between_ss)<1e-8,abs(sum((q$tissue_contribution-mu)^2)-a$within_ss)<1e-8)
}
checks<-c(checks,'All drug/scope between- and within-tissue sums of squares reproduced from per-line projections.')
cf<-fread(file.path(out4,'stability_cutoff_check.csv'));stopifnot(all(cf$inclusive-cf$strict==cf$exact_boundary))
checks<-c(checks,'Inclusive-versus-strict stability counts reconcile exactly at both thresholds.')
files<-list.files(file.path(code_dir,'e4'),full.names=TRUE)
put(data.table(file=files,sha256=vapply(files,digest::digest,'',algo='sha256',file=TRUE)),'v2_source_sha256.csv')
writeLines(c('PASS',checks,capture.output(sessionInfo())),file.path(out4,'v2_validation.txt'))
