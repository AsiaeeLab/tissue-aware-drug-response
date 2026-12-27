suppressPackageStartupMessages({library(data.table); library(ggplot2); library(patchwork)})
source("downstream/figures.R")

# Only the audited nested analysis supplies predictive outcomes. CSV rounding
# can make two different losses look identical, so use its stored signed gain.
read_performance <- function(drugs,study,tables) {
  files <- file.path(main,c("e13_per_drug.csv","e13_tissue_summary.csv","e13_predictions.csv"))
  per <- fread(files[1])[subgroup=="all"]
  tissue <- fread(files[2])
  pred <- fread(files[3])[drug %in% drugs]
  d <- per[arm=="dsen",.(drug,mse_dsen=outer_mse,pct_improvement=pct_vs_en)]
  stopifnot(nrow(d)==224L,sum(d$pct_improvement==0)==35L)
  perf <- merge(d,per[arm=="en",.(drug,mse_en=outer_mse)],by="drug")[drug %in% drugs]
  perf[,outcome:=factor(fcase(pct_improvement>0,"DSEN win",pct_improvement<0,"EN win",default="Exact tie"),
                        levels=c("EN win","Exact tie","DSEN win"))]
  stopifnot(nrow(perf)==length(drugs),setequal(perf$drug,drugs),all(is.finite(perf$pct_improvement)),
            !anyDuplicated(pred[,.(drug,cell_line)]))
  for (key in drugs) {
    dd <- study$meta[[key]]
    a <- pred[drug==key]
    stopifnot(identical(a$cell_line,names(dd$y)),identical(a$tissue,as.character(dd$tissue)),
              identical(as.integer(a$fold),as.integer(dd$foldid)),max(abs(a$y-dd$y))<1e-12)
    for(arm in c("dsen","en")) {
      m <- mean(tapply((a$y-a[[arm]])^2,a$fold,mean))
      stopifnot(abs(m-perf[drug==key][[paste0("mse_",arm)]])<1e-12)
    }
  }
  fwrite(perf,file.path(tables,"dsen_full_results.csv"))
  fwrite(perf[,.(n_drugs=.N),by=outcome],file.path(tables,"predictive_outcomes.csv"))
  # This reference has no drug column and always represents the full E13 population.
  fwrite(tissue,file.path(tables,"e13_tissue_summary_reference.csv"))
  list(perf=perf,pred=pred,files=files)
}
expression_reference <- function(study,fm) {
  ids <- unique(rbindlist(lapply(study$meta,function(d)
    data.table(id=names(d$y),tissue=as.character(d$tissue)))))
  stopifnot(nrow(ids)==442L,uniqueN(ids$tissue)==8L,!anyDuplicated(ids$id))
  j <- which(fm$modality=="Expression")
  means <- vapply(sort(unique(ids$tissue)),function(t) {
    apply(study$x[ids[tissue==t,id],j,drop=FALSE],2L,median,na.rm=TRUE)
  },numeric(length(j)))
  means[means<0] <- 0
  peak <- apply(means,1,max)
  peak[peak==0] <- NA_real_
  data.table(gene=fm$gene[j],expr_tau=rowSums(1-means/peak)/7,
             top_tissue=colnames(means)[max.col(means,ties.method="first")])
}
# Rebuild the curated target set from the same alias and RPPA mappings as E4.
target_sets <- function(root,fm,all_drugs) {
  targets <- fread(file.path(root,"data/drug_targets_curated.csv"))
  alias <- fread(file.path(root,"data/gene_name_mapping.csv"))
  targets[,gene:=toupper(target_gene)]
  j <- match(targets$gene,toupper(alias$alias))
  targets$gene[!is.na(j)] <- toupper(alias$hgnc_symbol[j[!is.na(j)]])
  targets <- targets[source!="not_found" & !is.na(gene) & gene %in% fm$gene & drug_name %in% all_drugs]
  sets <- lapply(split(targets$gene,targets$drug_name),unique)
  stopifnot(length(sets)==182L)
  sets
}
stable_tables <- function(ar,fm,targets,expr,cgc,tables) {
  thresholds <- c(.005,.05,.10,.25,.50,.75)
  recovery <- features <- balance <- details <- list()
  genes <- function(i) unique(na.omit(fm$gene[i]))
  for(key in names(ar)) {
    r <- ar[[key]]
    ds <- r$dsen_bootstrap
    en <- r$en_bootstrap
    stopifnot(identical(fm$feature,names(ds$cnt)),identical(fm$feature,names(en$cnt)),
              ds$nboot==en$nboot,ds$nboot==ds$n_success,en$nboot==en$n_success)
    if (!r$use_dsen) stopifnot(identical(ds,en),all(ds$tissue_cnt==0))
    freq <- ds$tissue_cnt/ds$nboot
    any_t <- Reduce(pmax,lapply(seq_len(ncol(freq)),function(k) freq[,k]))
    freqs <- list(EN=en$cnt/en$nboot,Shared=ds$cnt/ds$nboot,Tissue=any_t)
    tg <- targets[[key]]
    recovery[[key]] <- rbindlist(lapply(thresholds,function(th) {
      hit <- vapply(freqs,function(v) if(length(tg)) any(fm$gene[v>=th] %in% tg) else NA,logical(1))
      data.table(drug=key,threshold=th,n_targets=length(tg),en_any=hit[1],dsen_shared_any=hit[2],
                 dsen_tissue_any=hit[3],dsen_combined_any=hit[2] | hit[3])
    }))
    n <- vapply(freqs,function(v) sum(v>=.5),integer(1))
    features[[key]] <- data.table(drug=key,use_dsen=r$use_dsen,en_stable_features=n[1],
      dsen_shared_stable_features=n[2],dsen_tissue_stable_features=n[3],
      dsen_shared_sparser_than_en=n[2]<n[1],dsen_shared_zero=n[2]==0,structural_tissue_zero=!r$use_dsen)
    balance[[key]] <- data.table(drug=key,tissue=ds$tissues,use_dsen=r$use_dsen,
      n_lines=as.integer(table(r$tissue)[ds$tissues]),n_stable=colSums(freq>=.5),
      n_selected=colSums(freq>0),mean_selected=colSums(freq),n_shared=n[2])
    details[[key]] <- rbindlist(lapply(names(freqs),function(block_name) {
      g <- genes(freqs[[block_name]]>=.5)
      data.table(drug=rep(key,length(g)),block=rep(block_name,length(g)),gene=g,
                 direct_target=g %in% tg,cosmic=g %in% cgc)
    }))
  }
  tr <- rbindlist(recovery)
  summary <- tr[n_targets>0,.(n_drugs=.N,en_any_pct=100*mean(en_any),en_any_n=sum(en_any),
    dsen_shared_any_pct=100*mean(dsen_shared_any),dsen_shared_any_n=sum(dsen_shared_any),
    dsen_tissue_any_pct=100*mean(dsen_tissue_any),dsen_tissue_any_n=sum(dsen_tissue_any),
    dsen_combined_any_pct=100*mean(dsen_combined_any),dsen_combined_any_n=sum(dsen_combined_any)),by=threshold]
  stopifnot(nrow(summary)==6L,all(summary$n_drugs==sum(names(ar) %in% names(targets))))
  f <- rbindlist(features)
  b <- rbindlist(balance)
  g <- merge(rbindlist(details),expr,by="gene",all.x=TRUE)
  save_table <- function(x,name) fwrite(x,file.path(tables,paste0(name,".csv")),na="NA")
  save_table(tr,"target_recovery_extended")
  save_table(summary,"target_recovery_extended_summary")
  save_table(f,"feature_stability_summary")
  save_table(f[,.(n_drugs=.N,shared_sparser=sum(dsen_shared_sparser_than_en),zero_shared=sum(dsen_shared_zero),
                  median_shared=median(dsen_shared_stable_features),median_en=median(en_stable_features),
                  median_tissue=median(dsen_tissue_stable_features)),by=use_dsen],"shared_sparsity")
  save_table(b,"tissue_selection_per_drug")
  save_table(b[,.(n_drugs=.N,mean_lines=mean(n_lines),mean_stable=mean(n_stable),
                  mean_shared=mean(n_shared),nonempty=sum(n_stable>0),mean_selected=mean(mean_selected)),
               by=.(tissue,use_dsen)],"tissue_selection_balance")
  save_table(expr,"expression_tau_8_tissues")
  save_table(g,"stable_gene_metrics")
  save_table(g[,.(n_occurrences=.N,n_mapped=sum(is.finite(expr_tau)),median_tau=median(expr_tau,na.rm=TRUE),
                  mean_tau=mean(expr_tau,na.rm=TRUE)),by=block],"expression_breadth_summary")
  save_table(g[cosmic==TRUE],"cosmic_gene_overlap")
  save_table(g[,.(n_occurrences=.N,n_cosmic=sum(cosmic),fraction=mean(cosmic),
                  unique_genes=uniqueN(gene),unique_cosmic=uniqueN(gene[cosmic])),by=block],"cosmic_overlap")
  list(recovery=summary,features=f,balance=b)
}
run_downstream <- function(study,drugs,out,fp,bfp) {
  single_thread()
  root <- normalizePath(file.path(code_dir,"../../../../.."))
  tables <- file.path(out,"tables")
  figs <- file.path(out,"figures")
  durable("mkdir",tables)
  durable("mkdir",figs)
  metrics <- read_performance(drugs,study,tables)
  fm_path <- file.path(e8,"e4_moa","feature_gene_map.csv")
  fm <- fread(fm_path,na.strings=c("","NA"))
  stopifnot(identical(fm$feature,colnames(study$x)))
  tg <- target_sets(root,fm,names(study$meta))
  cgc <- toupper(fread(file.path(root,"data/cosmic_cgc.csv"))$gene_symbol)
  expr <- expression_reference(study,fm)
  ar <- load_boot(out,bfp)
  stopifnot(identical(names(ar),drugs))
  tab <- stable_tables(ar,fm,tg,expr,cgc,tables)
  hp <- rbindlist(lapply(study$meta[drugs],function(dd) tuning_row(dd,read_tuning(dd,out,fp))))
  read_candidate <- function(key) {
    dd <- study$meta[[key]]
    prefix <- restore(checkpoint(out,"bootstrap",key),identity_record(dd,bfp))
    check_prefix(prefix,dd,bfp)
    aggregate_arm(prefix,"finite",fm$feature,unique(as.character(dd$tissue)))
  }
  make_figures(figs,tables,metrics,tab,hp,ar,fm,tg,read_candidate)
  sources <- c(metrics$files,fm_path,boot_file(out),file.path(root,"data",c("gene_name_mapping.csv",
    "drug_targets_curated.csv","cosmic_cgc.csv")),list.files("downstream",full.names=TRUE))
  fwrite(data.table(path=sources,md5=unname(checked_md5(sources))),file.path(tables,"input_source_md5.csv"))
  writeLines(c("All predictive metrics use audited E13 nested held-out folds. Positive gain favors DSEN.",
    "Target recovery uses any measured curated target after alias mapping at each inclusive frequency.",
    "Feature tables count each feature once per drug in the union across tissue blocks at frequency >= 0.50.",
    "Tissue balance includes all eligible blocks, including structural EN fallback zeros.",
    "Expression breadth uses nonnegative tissue medians for the 442-line union across eight tissues.",
    "COSMIC overlap counts unique genes within each drug and block. The E4 expression reference uses tissue means.",
    capture.output(sessionInfo())),file.path(tables,"provenance.txt"))
}
