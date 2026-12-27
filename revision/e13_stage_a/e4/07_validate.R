inp<-readRDS(file.path(out4,'inputs.rds'));sel<-readRDS(file.path(out4,'selections.rds'))
pp<-fread(file.path(out4,'pair_similarities.csv')); au<-fread(file.path(out4,'auroc.csv'))
checks<-character()
stopifnot(nrow(pp)==choose(length(sel$drugs),2)*2L*4L*6L)
stopifnot(all(pp[metric%in%c('Gene_Jaccard','Gene_Jaccard_empty0') & is.finite(similarity),similarity]>=0),
  all(pp[metric%in%c('Gene_Jaccard','Gene_Jaccard_empty0') & is.finite(similarity),similarity]<=1))
for(k in seq_len(nrow(au))) {
  a<-au[k]; p<-pp[threshold==a$threshold & block==a$block & metric==a$metric & !replicate_pair & is.finite(similarity)]
  use<-p[[a$task]] | p$different_pathway; val<-p$similarity[use]; pos<-p[[a$task]][use]
  nr<-sum(pos); nc<-sum(!pos)
  independent_auc<-(sum(rank(val,ties.method='average')[pos])-nr*(nr+1)/2)/(nr*nc)
  stopifnot((!is.finite(independent_auc) && !is.finite(a$auroc)) || abs(independent_auc-a$auroc)<1e-12)
}
checks<-c(checks,'All AUROCs independently reproduced with the Mann-Whitney rank formula.')
set.seed(seed+5L)
sample_pairs<-pp[threshold==.5 & block=='Tissue_mean' & metric=='Gene_Jaccard'][sample(.N,min(.N,100))]
for(k in seq_len(nrow(sample_pairs))) {
  p<-sample_pairs[k]; tissue<-intersect(sel$tissues[[p$drug1]],sel$tissues[[p$drug2]])
  v<-sapply(tissue,function(t) {
    a<-sel$genes[threshold==.5 & drug==p$drug1 & block=='Tissue' & tissue==t,gene]
    b<-sel$genes[threshold==.5 & drug==p$drug2 & block=='Tissue' & tissue==t,gene]
    if(!length(union(a,b))) NA_real_ else length(intersect(a,b))/length(union(a,b))
  })
  direct<-safe_mean(v)
  stopifnot((is.na(direct) && is.na(p$similarity)) ||
    (is.finite(direct) && is.finite(p$similarity) && abs(direct-p$similarity)<1e-12))
}
checks<-c(checks,sprintf('%d sampled tissue-mean Jaccards reproduced by explicit set intersections/unions.',nrow(sample_pairs)))
for(k in seq_len(100)) {
  i<-sample(nrow(inp$means),1); t<-sample(ncol(inp$means),1)
  v<-inp$means[i,]; z<-(v[t]-mean(v[-t]))/sd(v[-t]); tau<-sum(1-v/max(v))/(length(v)-1)
  stopifnot(abs(z-inp$z[i,t])<1e-12,abs(tau-inp$tau[i])<1e-12)
}
checks<-c(checks,'100 sampled expression z-scores and tau values match direct formulas.')
cv<-fread(file.path(out6,'modality_coverage.csv'));ct<-fread(file.path(out6,'modality_coverage_per_tissue.csv'))
for(m in cv$modality) stopifnot(sum(ct[modality==m,observed])==cv[modality==m,observed_analysis],sum(ct[modality==m,n_analysis])==nrow(inp$cohort))
checks<-c(checks,'All modality tissue counts sum to the supplied cohort counts.')
sf<-fread(file.path(out4,'stable_features.csv'))
stopifnot(all(sf$frequency>=sf$threshold),all(sf$frequency<=1),uniqueN(inp$cohort$tissue)>=3L)
checks<-c(checks,sprintf('Stable features satisfy inclusive cutoffs; %d unique analysis lines and %d tissues.',nrow(inp$cohort),uniqueN(inp$cohort$tissue)))
files<-c(file.path(paths$clean,c('ccle.Rda','Sanger.Rdata')),
  e4_boot,e4_folds,file.path(root,c('data/rppa_gene_mapping.csv','data/gene_name_mapping.csv','data/drug_targets_curated.csv')),
  file.path(out4,'genesets.rds'))
put(data.table(file=files,bytes=file.info(files)$size,sha256=vapply(files,digest::digest,character(1),algo='sha256',file=TRUE)), 'input_sha256.csv')
writeLines(c('PASS',checks,capture.output(sessionInfo())),file.path(out4,'validation.txt'))
message(paste(checks,collapse='\n'))
