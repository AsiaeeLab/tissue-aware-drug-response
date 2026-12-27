# Scores use E8's equal weighting of nonempty held-out folds within each stratum.
bind_rows_base <- function(rows) do.call(rbind, unname(rows))
read_baselines <- function(dd) {
  pred <- vapply(bases, function(arm) {
    z <- readRDS(baseline_path(dd$drug, arm))
    check_reference(z, dd, arm)
    unname(z$pred)
  }, numeric(length(dd$y)))
  rownames(pred) <- names(dd$y)
  pred
}
heme_label <- "HAEMATOPOIETIC_AND_LYMPHOID_TISSUE"
strata <- function(tissue) {
  heme <- tissue == heme_label
  list(all=rep(TRUE,length(tissue)), solid_only=!heme, hematopoietic_only=heme)
}
read_annotations <- function(fs, features) {
  fm <- read.csv(annotation_files[1], colClasses="character", na.strings="")
  drugs <- read.csv(annotation_files[2], colClasses="character", na.strings="")
  stopifnot(!anyDuplicated(fm$feature), setequal(features, fm$feature),
            !anyDuplicated(drugs$drug), all(names(fs) %in% drugs$drug))
  targets <- strsplit(ifelse(is.na(drugs$targets),"",drugs$targets), ";", fixed=TRUE)
  stopifnot(all(lengths(targets) == as.integer(drugs$n_targets)))
  list(genes=setNames(fm$gene, fm$feature), targets=setNames(targets, drugs$drug))
}
pct_gain <- function(a, ref) ifelse(is.finite(ref) & ref>0, 100*(ref-a)/ref, NA_real_)
# E8 gives each nonempty held-out fold equal weight. Also retain pooled cell MSE.
score_drug <- function(dd, pred, groups=strata(dd$tissue)) {
  stopifnot(identical(rownames(pred),names(dd$y)), all(is.finite(pred)))
  err <- (pred-dd$y)^2
  arms <- colnames(pred)
  bind_rows_base(lapply(names(groups), function(group) {
    idx <- which(groups[[group]])
    folds <- split(idx, dd$foldid[idx])
    avg <- function(i) vapply(arms, function(a) mean(err[i,a]), numeric(1))
    empty <- setNames(rep(NA_real_, ncol(pred)), arms)
    mse <- if (length(folds)) apply(vapply(folds,avg,empty),1L,mean) else empty
    data.frame(drug=dd$drug, subgroup=group, arm=arms,
               n_test=length(idx), n_folds=length(folds), outer_mse=unname(mse),
               pooled_mse=if (length(idx)) unname(avg(idx)) else NA_real_,
               pct_vs_en=unname(pct_gain(mse,rep(mse["en"],length(arms)))), row.names=NULL)
  }))
}
summary_scores <- function(scores) {
  groups <- split(scores, list(scores$subgroup,scores$arm), drop=TRUE)
  avg <- function(x) if (any(is.finite(x))) mean(x[is.finite(x)]) else NA_real_
  bind_rows_base(lapply(groups, function(z)
    data.frame(subgroup=z$subgroup[1], arm=z$arm[1], n_drugs=sum(is.finite(z$outer_mse)),
               n_test=sum(z$n_test), mean_outer_mse=avg(z$outer_mse),
               mean_pooled_mse=avg(z$pooled_mse), mean_pct_vs_en=avg(z$pct_vs_en),
               wins_vs_en=sum(z$pct_vs_en>0,na.rm=TRUE))))
}
compare_legacy <- function(scores, legacy) {
  paired <- merge(scores, legacy[c("drug","subgroup","arm","outer_mse")],
                  by=c("drug","subgroup"), suffixes=c("","_legacy"), sort=FALSE)
  paired$legacy_experiment <- ifelse(paired$arm_legacy %in% e8_arms,"e8","e11")
  paired$mse_gain <- paired$outer_mse_legacy - paired$outer_mse
  paired$pct_gain <- pct_gain(paired$outer_mse, paired$outer_mse_legacy)
  paired
}

# Count nonzero slots and unique genes separately. A shared coefficient is
# counted once within a subgroup. Tissue-specific slots only enter their group.
biomarkers <- function(f, arm, tissues, genes, targets) {
  a <- f$fits[[arm]]
  shared <- a$shared$feature
  specific <- if (arm == "tglasso") {
    unlist(lapply(a$by_tissue[tissues], function(z) z$coefficients$feature), use.names=FALSE)
  } else {
    unlist(lapply(a$deviations[tissues], function(z) z$feature), use.names=FALSE)
  }
  selected <- unique(c(shared,specific))
  mapped <- unique(unname(genes[selected]))
  mapped <- mapped[!is.na(mapped)]
  available <- intersect(targets, genes)
  recovered <- intersect(targets, mapped)
  data.frame(shared_nonzero=length(shared), tissue_nonzero=length(specific),
             unique_features=length(selected), unique_genes=length(mapped),
             n_targets=length(targets), targets_in_screen=length(available),
             targets_recovered=length(recovered),
             target_recall=if (length(targets)) length(recovered)/length(targets) else NA_real_,
             target_genes=paste(targets,collapse=";"), recovered_genes=paste(recovered,collapse=";"))
}
fold_details <- function(dd,k,f,anno) {
  test <- which(dd$foldid == k)
  y <- dd$y[test]
  tis <- dd$tissue[test]
  lev <- colnames(f$eligible)
  genes <- anno$genes[names(f$mu)]
  targets <- anno$targets[[dd$drug]]
  groups <- strata(tis)
  arms <- colnames(f$pred)
  dec <- f$decisions
  finite <- f$finite
  rf <- f$fits$rf
  losses <- function(v,prefix) as.data.frame(as.list(setNames(v,paste0(prefix,seq_along(v)))))
  paired <- cbind(data.frame(L_EN=f$best$en$inner_mse, L_DSEN=f$best$dsen$inner_mse,
                             L_EN_TI=f$best$en_ti$inner_mse, d_bar=dec$d_bar, se_d=dec$se_d,
                             t_stat=dec$t_stat, finite_alpha=finite$alpha, finite_tau=finite$tau,
                             finite_frac_idx=finite$frac_idx, finite_lambda=finite$lambda),
                  losses(f$best$en$inner_fold_mse,"L_EN_"), losses(f$best$dsen$inner_fold_mse,"L_DSEN_"),
                  losses(f$best$en_ti$inner_fold_mse,"L_EN_TI_"), losses(dec$d,"d_"))
  value <- function(nm) vapply(f$fits,function(a) if (is.null(a[[nm]])) NA_real_ else a[[nm]],0.0)
  common <- data.frame(arm=arms, p_screen=length(f$mu), p_genomic=ifelse(arms=="tmean",0L,length(f$mu)),
                       mutations_dropped=f$mutations_dropped,
                       alpha=value("alpha"), tau=value("tau"), frac_idx=value("frac_idx"),
                       frac=value("frac"), lambda=value("lambda"), lambda_max=value("lambda_max"),
                       use_dsen=unname(dec$use_dsen[arms]), en_ti_reference=f$fits$en_ti$reference,
                       rf_mtry=rf$mtry, rf_min_node_size=rf$min.node.size, rf_oob_mse=rf$oob_mse,
                       arm_seconds=f$timing[arms], arm_peak_rss_kib=f$stage_peak_rss_kib[arms],
                       screen_seconds=unname(f$timing["screen_design"]),
                       screen_peak_rss_kib=unname(f$stage_peak_rss_kib["screen_design"]),
                       fold_seconds=unname(f$timing["total"]), worker_peak_rss_kib=f$peak_rss_kib,
                       row.names=NULL)
  details <- markers <- list()
  for (g in names(groups)) {
    j <- which(groups[[g]])
    key <- data.frame(drug=dd$drug, fold=k, subgroup=g, n_test=length(j))
    err <- if (length(j)) colMeans((f$pred[j,,drop=FALSE]-y[j])^2) else rep(NA_real_,length(arms))
    details[[g]] <- cbind(key[rep(1L,length(arms)),], common, fold_mse=unname(err),
                          paired[rep(1L,length(arms)),], row.names=NULL)
    linear <- setdiff(arms,c("rf","tmean"))
    bio <- bind_rows_base(lapply(linear, function(a)
      biomarkers(f,a,intersect(lev,tis[j]),genes,targets)))
    if (!length(j)) bio[] <- NA
    markers[[g]] <- cbind(key[rep(1L,length(linear)),], arm=linear,bio,row.names=NULL)
  }
  tg <- f$fits$tglasso
  tg_rows <- bind_rows_base(lapply(lev, function(t) {
    a <- tg$by_tissue[[t]]
    data.frame(drug=dd$drug, fold=k, tissue=t, n_fit=a$n_fit, n_val=a$n_val, p_fit=a$p_fit,
               best_frac=a$best_frac, frac_idx=a$frac_idx, best_lambda=a$best_lambda,
               val_mse=a$val_mse, outer_lambda_max=tg$lambda_max, lambda_used=a$lambda_used,
               path_idx=a$path_idx, clamped=a$best_lambda>tg$lambda_max,
               refit_nonzero=nrow(a$coefficients))
  }))
  list(fold_diagnostics=bind_rows_base(details), biomarker_summary=bind_rows_base(markers),
       tglasso_tuning=tg_rows)
}
drug_report <- function(dd, folds, baseline, anno) {
  pred <- matrix(NA_real_, length(dd$y), ncol(folds[[1]]$pred),
                 dimnames=list(names(dd$y), colnames(folds[[1]]$pred)))
  details <- lapply(seq_along(folds), function(k) {
    f <- folds[[k]]
    pred[f$test_ids,] <<- f$pred
    fold_details(dd,k,f,anno)
  })
  stopifnot(identical(rownames(baseline),rownames(pred)), identical(colnames(baseline),bases))
  scores <- score_drug(dd,pred)
  lev <- sort(unique(as.character(dd$tissue)))
  by_tissue <- score_drug(dd,pred,setNames(lapply(lev,function(t) dd$tissue==t),lev))
  result <- list(per_drug=scores, per_drug_tissue=by_tissue,
                 vs_legacy_e8_e11=compare_legacy(scores,score_drug(dd,baseline)),
                 predictions=data.frame(drug=dd$drug, cell_line=names(dd$y), tissue=dd$tissue,
                                        fold=dd$foldid, y=dd$y, pred, row.names=NULL))
  for (nm in names(details[[1]])) result[[nm]] <- bind_rows_base(lapply(details, "[[", nm))
  result
}
write_reports <- function(reports, out, prefix) {
  tables <- lapply(names(reports[[1]]), function(nm) bind_rows_base(lapply(reports, "[[", nm)))
  names(tables) <- names(reports[[1]])
  tables$summary <- summary_scores(tables$per_drug)
  tables$tissue_summary <- summary_scores(tables$per_drug_tissue)
  for (nm in c("per_drug_tissue","tissue_summary"))
    names(tables[[nm]])[names(tables[[nm]])=="subgroup"] <- "tissue"
  with_lock(file.path(out, "reports.lock"), {
    for (nm in names(tables)) atomic_csv(tables[[nm]], file.path(out,paste0(prefix,"_",nm,".csv")))
  }, timeout=Inf)
  invisible(tables)
}
collect_reports <- function(study, drugs, out, fp, prefix) {
  anno <- read_annotations(study$meta, colnames(study$x))
  reports <- lapply(drugs, function(drug) {
    dd <- study$meta[[drug]]
    folds <- read_drug(dd, out, fp)
    drug_report(dd, folds, read_baselines(dd), anno)
  })
  write_reports(reports, out, prefix)
}
