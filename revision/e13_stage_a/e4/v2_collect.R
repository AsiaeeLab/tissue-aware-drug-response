m<-fread(file.path(out4,'scenario_manifest.csv'))
for(file in c('auroc.csv','pair_class_summary.csv','per_pathway_consistency.csv')) {
  rows<-rbindlist(lapply(seq_len(nrow(m)),function(i)fread(file.path(m$directory[i],file))[,scenario:=m$scenario[i]]))
  put(rows,sub('.csv$','_sensitivities.csv',file))
}
