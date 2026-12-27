# Adversarial fixture: large high-base-rate tissue, with every gene selected
# uniformly. A pooled label-shuffle would confound size with base rate; the
# tissue-fixed statistic must remain exactly zero, with shared OR exactly one.
fixture<-file.path(out4,'validation_fixture');dir.create(fixture,recursive=TRUE,showWarnings=FALSE)
genes<-paste0('G',1:4);tissues<-c('HIGH_BASE','LOW_BASE')
z<-matrix(c(2,2,2,-2,2,-2,-2,-2),4,2,dimnames=list(genes,tissues))
inp<-list(z=z,means=z,top=z>1)
g<-rbindlist(lapply(1:10,function(i)rbindlist(lapply(c(.5,.3),function(th) {
  d<-paste0('D',i)
  rbind(data.table(threshold=th,drug=d,block='Tissue',tissue='HIGH_BASE',gene=genes),
    if(i==1)data.table(threshold=th,drug=d,block='Tissue',tissue='LOW_BASE',gene=genes),
    data.table(threshold=th,drug=d,block='Shared',tissue=NA_character_,gene=genes))
}))))
sel<-list(genes=g,inventory=g[,.(n_genes=.N),by=.(threshold,drug,block,tissue)])
saveRDS(inp,file.path(fixture,'inputs.rds'));saveRDS(sel,file.path(fixture,'selections.rds'))
fwrite(data.table(scenario='all',directory=fixture),file.path(fixture,'scenario_manifest.csv'))
run_e4_script('v2_tissue',fixture)
t<-fread(file.path(fixture,'tissue_specificity.csv'))
stopifnot(all(abs(t$observed_minus_expected)<1e-12),all(t[is.finite(permutation_p_vs_null),permutation_p_vs_null]==1),
  all(t[criterion%in%c('z_gt_1','z_lt_minus1','argmax'),odds_ratio_vs_shared]==1))
writeLines('PASS: 10:1 tissue-burden imbalance with different tissue base rates yields zero excess and p=1; identical shared selections yield OR=1.',file.path(out4,'v2_fixture_validation.txt'))
