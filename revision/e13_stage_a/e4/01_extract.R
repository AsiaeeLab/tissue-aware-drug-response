message('Loading predictor matrix and cohort')
e <- new.env(); load(file.path(paths$clean,'ccle.Rda'), e)
load(file.path(paths$clean,'Sanger.Rdata'), e)
x <- e$x; sanger <- e$Sanger
folds <- readRDS(e4_folds)
cohort <- unique(rbindlist(lapply(folds,function(f) data.table(cell_line=f$cell_line_ids,tissue=f$tissue))))
# The expression reference always covers all eight tissues, including in smoke mode.
stopifnot(!anyDuplicated(cohort$cell_line),uniqueN(cohort$tissue)>=3)
stopifnot(nrow(cohort)==442L,uniqueN(cohort$tissue)==8L)
samples <- data.table(cell_line=rownames(x), tissue=as.character(sanger$tissue[match(rownames(x),rownames(sanger$dat))]),
  has_response=rowSums(!is.na(sanger$dat[match(rownames(x),rownames(sanger$dat)),]))>0,
  analysis=rownames(x)%in%cohort$cell_line)
stopifnot(nrow(x)==1462L,sum(samples$has_response)==990L)
rp <- fread(file.path(root,'data/rppa_gene_mapping.csv'))
fm <- data.table(feature=colnames(x))
fm[,modality:=fcase(grepl('_Expr$',feature),'Expression',grepl('_CN$',feature),'Copy number',
  grepl('_mut.hsrec$',feature),'Mutation hotspot-recurrent',grepl('_mut.hs$',feature),'Mutation hotspot',
  grepl('_mut.tr$',feature),'Mutation truncating',grepl('_mut.mis$',feature),'Mutation missense',default='RPPA unmapped')]
fm[,gene:=toupper(sub('_mut\\.hsrec$|_mut\\.hs$|_mut\\.tr$|_mut\\.mis$|_Expr$|_CN$','',feature))]
fm[modality=='RPPA unmapped',gene:=NA_character_]
fm[feature%in%rp$rppa_feature,`:=`(modality='RPPA mapped',gene=toupper(rp$hgnc_symbol[match(feature,rp$rppa_feature)]))]
put(fm,'feature_gene_map.csv')
uni <- sort(unique(na.omit(fm$gene)))
groups <- split(seq_len(nrow(fm)),fm$modality)
groups[['Mutation any subtype']] <- which(grepl('^Mutation',fm$modality))
groups[['RPPA all']] <- which(grepl('^RPPA',fm$modality))
coverage <- lapply(names(groups),function(m) {
  obs <- rowSums(!is.na(x[,groups[[m]],drop=FALSE]))>0
  samples[,(m):=obs]
  data.table(modality=m,features=length(groups[[m]]),n_total=1462L,observed_total=sum(obs),
    n_response=990L,observed_response=sum(obs & samples$has_response),n_analysis=nrow(cohort),observed_analysis=sum(obs & samples$analysis))
})
allfour <- samples[['Expression']] & samples[['Copy number']] & samples[['Mutation any subtype']] & samples[['RPPA all']]
samples[,`All four modalities`:=allfour]
coverage[[length(coverage)+1]] <- data.table(modality='All four modalities',features=NA_integer_,n_total=1462L,
  observed_total=sum(allfour),n_response=990L,observed_response=sum(allfour & samples$has_response),
  n_analysis=nrow(cohort),observed_analysis=sum(allfour & samples$analysis))
put(rbindlist(coverage),'modality_coverage.csv',out6)
put(rbindlist(lapply(c(names(groups),'All four modalities'),function(m)
  samples[analysis==TRUE,.(n_analysis=.N,observed=sum(get(m))),by=tissue][,modality:=m])), 'modality_coverage_per_tissue.csv',out6)
put(samples,'cell_line_coverage.csv',out6)
message('Computing eight-tissue expression reference')
ec <- which(fm$modality=='Expression'); tissues <- sort(unique(cohort$tissue))
em <- sapply(tissues,function(t) colMeans(as.matrix(x[samples$analysis & samples$tissue==t,ec,drop=FALSE]),na.rm=TRUE))
rownames(em) <- fm$gene[ec]
stopifnot(!anyDuplicated(rownames(em)), all(is.finite(em)))
z <- sapply(seq_along(tissues),function(k) (em[,k]-rowMeans(em[,-k,drop=FALSE]))/apply(em[,-k,drop=FALSE],1,sd))
dimnames(z) <- dimnames(em)
tau <- rowSums(1-em/apply(em,1,max))/(length(tissues)-1)
top <- em==apply(em,1,max)
expr_long <- data.table(gene=rep(rownames(em),ncol(em)),tissue=rep(tissues,each=nrow(em)),
  mean_expression=as.vector(em),z_other7=as.vector(z),argmax=as.vector(top),tau=rep(tau,ncol(em)))
put(expr_long,'expression_tissue_metrics.csv')
saveRDS(list(samples=samples,cohort=cohort,feature_map=fm,universe=uni,means=em,z=z,tau=tau,top=top),file.path(out4,'inputs.rds'))
rm(e,x,sanger); gc()
message('Loading Stage A bootstrap output')
ar <- load_boot(out,bfp,secondary)
stopifnot(identical(names(ar),drugs),identical(fm$feature,colnames(study$x)))
rows <- list(); inventories <- list(); k <- 0L; q <- 0L
for(d in names(ar)) {
  a <- ar[[d]]; stopifnot(a$status=='success', a$en_bootstrap$nboot==a$dsen_bootstrap$nboot)
  stopifnot(a$en_bootstrap$n_success==bfp$B,a$dsen_bootstrap$n_success==bfp$B,a$en_bootstrap$nboot==bfp$B)
  db <- a$dsen_bootstrap; eb <- a$en_bootstrap
  fn <- rownames(db$mean_coefs); stopifnot(identical(fn,fm$feature))
  ef <- names(eb$cnt); if(is.null(ef)) ef <- names(eb$mean_coef)
  stopifnot(identical(ef,fn),identical(rownames(db$tissue_cnt),fn))
  for(th in c(.5,.3)) {
    counts <- c(list(EN=eb$cnt,Shared=db$cnt),lapply(seq_len(ncol(db$tissue_cnt)),function(j) db$tissue_cnt[,j]))
    names(counts) <- c('EN','Shared',colnames(db$tissue_cnt))
    for(bl in names(counts)) {
      ix <- which(counts[[bl]]/a$dsen_bootstrap$nboot >= th)
      block <- if(bl%in%c('EN','Shared')) bl else 'Tissue'
      tissue <- if(block=='Tissue') bl else NA_character_
      q <- q+1L; inventories[[q]] <- data.table(threshold=th,drug=d,block=block,tissue=tissue,
        n_stable_features=length(ix),n_mapped_features=sum(!is.na(fm$gene[ix])),n_genes=uniqueN(na.omit(fm$gene[ix])))
      if(length(ix)) {k <- k+1L; rows[[k]] <- data.table(threshold=th,drug=d,block=block,tissue=tissue,
        feature=fn[ix],gene=fm$gene[ix],modality=fm$modality[ix],frequency=counts[[bl]][ix]/a$dsen_bootstrap$nboot)}
    }
  }
}
stable <- if (length(rows)) rbindlist(rows) else data.table(threshold=numeric(),drug=character(),
  block=character(),tissue=character(),feature=character(),gene=character(),modality=character(),frequency=numeric())
 inventory <- rbindlist(inventories)
put(stable,'stable_features.csv'); put(inventory,'selection_inventory.csv')
genes <- unique(stable[!is.na(gene),.(threshold,drug,block,tissue,gene)])
put(genes,'stable_genes.csv')
saveRDS(list(drugs=names(ar),genes=genes,inventory=inventory,tissues=lapply(ar,function(a) colnames(a$dsen_bootstrap$tissue_cnt))),file.path(out4,'selections.rds'))
writeLines(c(capture.output(sessionInfo()),'No model training or refitting was performed.'),file.path(out4,'extraction_session.txt'))
message('Extraction complete')
