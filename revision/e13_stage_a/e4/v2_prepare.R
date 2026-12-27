inp<-readRDS(file.path(out4,'inputs.rds'));sel<-readRDS(file.path(out4,'selections.rds'))
an<-fread(file.path(out4,'drug_annotations.csv'))
scenarios<-c('all','no_replicates','no_mapk','no_replicates_no_mapk','no_extreme','no_replicates_no_mapk_no_extreme')
rows<-list();removed<-list()
for(sc in scenarios) {
  keep<-sel$drugs
  if(grepl('no_replicates',sc))keep<-keep[!grepl('_repl_',keep)]
  if(grepl('no_mapk',sc))keep<-setdiff(keep,an[grepl('ERK MAPK',pathways,fixed=TRUE),drug])
  ss<-sel;ss$drugs<-keep;ss$tissues<-ss$tissues[keep]
  ss$genes<-copy(ss$genes[drug%in%keep]);ss$inventory<-copy(ss$inventory[drug%in%keep])
  if(grepl('no_extreme',sc)) {
    g<-ss$genes; ix<-which(g$block=='Tissue');ei<-match(g$gene[ix],rownames(inp$z));ti<-match(g$tissue[ix],colnames(inp$z))
    drop<-ix[which(abs(inp$z[cbind(ei,ti)])>1)]
    removed[[sc]]<-g[drop][,scenario:=sc]
    ss$genes<-if(length(drop)) g[-drop] else g
    # Inventory counts for filtered sets are recomputed; feature counts are NA
    # because filtering is on gene unions, not independently counted modalities.
    counts<-ss$genes[,.(n_genes=.N),by=.(threshold,drug,block,tissue)]
    ss$inventory[,c('n_genes','n_stable_features','n_mapped_features'):=NULL]
    ss$inventory<-merge(ss$inventory,counts,by=c('threshold','drug','block','tissue'),all.x=TRUE)
    ss$inventory[is.na(n_genes),n_genes:=0L]
  }
  directory<-if(sc=='all')out4 else file.path(out4,'sensitivities',sc)
  dir.create(directory,recursive=TRUE,showWarnings=FALSE)
  if(sc!='all') {
    saveRDS(ss,file.path(directory,'selections.rds'))
    file.copy(file.path(out4,c('inputs.rds','genesets.rds')),directory,overwrite=TRUE)
  }
  rows[[sc]]<-data.table(scenario=sc,directory=directory,n_drugs=length(keep),
    n_replicates=sum(grepl('_repl_',keep)),n_mapk=sum(keep%in%an[grepl('ERK MAPK',pathways,fixed=TRUE),drug]),
    expression_extremes_removed=grepl('no_extreme',sc))
}
put(rbindlist(rows),'scenario_manifest.csv')
put(rbindlist(removed),'removed_extreme_tissue_genes.csv')
