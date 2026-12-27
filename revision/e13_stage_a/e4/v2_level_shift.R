# The exact estimator includes every selected feature, even if opposite signs
# cancel in mean_coefs. The full-cohort projection is a separate diagnostic.
ar <- load_boot(out,bfp,secondary)
inp <- readRDS(file.path(out4,"inputs.rds"))
fm <- inp$feature_map
rows <- drugrows <- linerows <- cutoffrows <- list()
cor_safe <- function(a,b,method="pearson") {
  if(length(a)>2 && sd(a)>0 && sd(b)>0) cor(a,b,method=method) else NA_real_
}
for (d in names(ar)) {
  a <- ar[[d]]
  dd <- study$meta[[d]]
  ids <- a$cell_line_ids
  tis <- as.character(a$tissue)
  y <- dd$y
  stopifnot(identical(ids,names(y)),identical(tis,as.character(dd$tissue)),a$cohort=="cc")
  ds <- a$dsen_bootstrap
  cnt <- ds$tissue_cnt
  nb <- ds$nboot
  stopifnot(identical(rownames(cnt),fm$feature),identical(dimnames(cnt),dimnames(ds$A_tissue)),
            identical(dimnames(cnt),dimnames(ds$C_tissue)))
  for(th in c(.5,.3)) for(bl in c("Shared","Tissue","EN")) {
    v <- switch(bl,Shared=ds$cnt,Tissue=as.vector(cnt),EN=a$en_bootstrap$cnt)
    cutoffrows[[length(cutoffrows)+1L]] <- data.table(drug=d,threshold=th,block=bl,nboot=nb,
      inclusive=sum(v/nb>=th),strict=sum(v/nb>th),exact_boundary=sum(v/nb==th))
  }
  active <- which(ds$cnt>0 | rowSums(cnt)>0)
  x <- study$x[ids,active,drop=FALSE]
  x[is.na(x)] <- 0
  # Pooled population SD for all modalities including mutations.
  scaled <- sweep(x,2L,colMeans(x),"-")
  scale <- sqrt(colMeans(scaled^2))
  scale[scale==0] <- 1
  scaled <- sweep(scaled,2L,scale,"/")
  shared <- as.numeric(x %*% ds$A_shared[active])+sum(ds$C_shared[active])
  for(scope in c("all_mean_coefficients","stable_0.5","stable_0.3","stable_0.5_no_extreme")) {
    pred <- approx <- numeric(length(y))
    for(t in unique(tis)) {
      ix <- which(tis==t)
      keep <- rep(TRUE,length(active))
      if(scope!="all_mean_coefficients") {
        th <- if(scope=="stable_0.3") .3 else .5
        keep <- cnt[active,t]/nb >= th
      }
      if(grepl("no_extreme",scope)) {
        z <- inp$z[match(fm$gene[active],rownames(inp$z)),t]
        keep[which(abs(z)>1)] <- FALSE
      }
      j <- active[keep]
      if(length(j)) {
        pred[ix] <- as.numeric(x[ix,keep,drop=FALSE] %*% ds$A_tissue[j,t])+sum(ds$C_tissue[j,t])
        approx[ix] <- as.numeric(scaled[ix,keep,drop=FALSE] %*% ds$mean_coefs[j,t])
      }
    }
    stopifnot(all(is.finite(pred)),all(is.finite(approx)))
    mu <- tapply(pred,tis,mean)
    ym <- tapply(y,tis,mean)
    nn <- table(tis)
    ss_total <- sum((pred-mean(pred))^2)
    ss_between <- sum(as.numeric(nn[names(mu)])*(mu-mean(pred))^2)
    ss_within <- sum((pred-mu[tis])^2)
    stopifnot(abs(ss_total-ss_between-ss_within)<1e-9*max(1,ss_total))
    drugrows[[length(drugrows)+1L]] <- data.table(drug=d,scope=scope,n=length(y),n_tissues=length(mu),
      tissue_offset_correlation=cor_safe(mu,ym-mean(y)),tissue_offset_spearman=cor_safe(mu,ym-mean(y),"spearman"),
      between_ss=ss_between,within_ss=ss_within,total_ss=ss_total,
      between_fraction=if(ss_total>0) ss_between/ss_total else NA_real_,
      pooled_projection_rmse=sqrt(mean((pred-approx)^2)))
    for(t in names(mu)) rows[[length(rows)+1L]] <- data.table(drug=d,scope=scope,tissue=t,n=sum(tis==t),
      mean_contribution=mu[[t]],centered_mean_contribution=mu[[t]]-mean(pred),
      mean_response=ym[[t]],response_offset=ym[[t]]-mean(y),
      residual_offset=mean((y-shared)[tis==t])-mean(y-shared))
    linerows[[length(linerows)+1L]] <- data.table(drug=d,scope=scope,cell_line=ids,tissue=tis,
      response=y,tissue_contribution=pred,pooled_projection=approx)
  }
}
r<-rbindlist(rows);dr<-rbindlist(drugrows)
put(r,'level_shift_drug_tissue.csv');put(dr,'level_shift_per_drug.csv');put(rbindlist(linerows),'level_shift_per_line.csv.gz')
put(rbindlist(cutoffrows),'stability_cutoff_check.csv')
summary<-r[,.(n_drug_tissues=.N,pooled_centered_correlation=cor_safe(centered_mean_contribution,response_offset),
  residual_offset_correlation=cor_safe(centered_mean_contribution,residual_offset)),by=scope]
summary<-merge(summary,dr[,.(n_drugs=.N,n_nonzero=sum(total_ss>0),
  median_within_drug_correlation=median(tissue_offset_correlation,na.rm=TRUE),
  median_between_fraction=median(between_fraction,na.rm=TRUE),q1_between_fraction=quantile(between_fraction,.25,na.rm=TRUE),
  q3_between_fraction=quantile(between_fraction,.75,na.rm=TRUE),ss_weighted_between_fraction=sum(between_ss)/sum(total_ss)),by=scope],by='scope')
put(summary,'level_shift_summary.csv')
put(r[,.(n_drugs=.N,correlation_across_drugs=cor_safe(centered_mean_contribution,response_offset)),by=.(scope,tissue)],'level_shift_per_tissue.csv')
writeLines(c("Tissue contribution averages the bootstrap fits on their original feature scales, using x A + C.",
  "The pooled projection is a diagnostic using full drug-cohort means and population SD for every modality.",
  "Missing predictor values are zero before scaling. Stable scopes use inclusive frequency cutoffs.",
  "Offsets are relative to the sample-weighted drug mean. Residuals remove the exact shared block.",
  "Zero total tissue variance gives an undefined between-tissue fraction. Associations are descriptive."),
  file.path(out4,"level_shift_definitions.txt"))
