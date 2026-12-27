reference_folds <- function(dd) {
  z <- readRDS(audit_path(dd$drug))
  h <- z$header
  stopifnot(identical(z$status, "complete"), identical(z$checksum, checksum(z$folds)),
            identical(h$fingerprint, readRDS(file.path(main,"fingerprint.rds"))),
            identical(h$drug,dd$drug), identical(h$cohort,"cc"), identical(h$cell_line_ids,names(dd$y)),
            identical(h$tissue,dd$tissue), identical(h$y,dd$y), identical(h$foldid,dd$foldid),
            identical(h$inner_foldid,dd$inner_foldid), length(z$folds)==5L)
  z$folds
}
checked_fold <- function(dd, k, ref) {
  s <- screen_rows(dd, which(dd$foldid!=k), which(dd$foldid==k))
  designs <- make_designs(s)
  stopifnot(identical(ref$test_ids, names(s$yt)), identical(ref$mu,s$mu), identical(ref$sd,s$sd),
            identical(ref$mutations_dropped,s$mutations_dropped),
            identical(ref$eligible, designs$dsen$eligible))
  designs
}
tune <- function(dd) {
  start <- clock_sec()
  refs <- reference_folds(dd)
  tables <- lapply(1:5, function(k) {
    designs <- checked_fold(dd,k,refs[[k]])
    message(dd$drug," fold ",k,"/5 screen identical, p=",designs$en$p)
    list(en=loss_table(designs$en,"en",protocol), dsen=loss_table(designs$dsen,"dsen",protocol))
  })
  en <- winner(tables,"en",protocol)
  finite <- winner(tables,"dsen",protocol)
  rule <- paired_rule(en$inner_fold_mse,finite$inner_fold_mse)
  use <- unname(rule$use_dsen["dsen"])
  s <- screen_train_only(dd$x,dd$y,dd$tissue)
  d <- make_designs(s)
  fe <- refit(d$en,"en",en,protocol)
  fd <- refit(d$dsen,"dsen",finite,protocol)
  list(en=en, finite=finite, dsen=if(use) finite else en, use_dsen=use, rule=rule,
       fits=list(en=fe, finite=fd, dsen=if(use) fd else fe),
       p_screen=ncol(s$x), audited_folds=1:5, seconds=clock_sec()-start)
}
validate_tuning <- function(z) {
  rule <- paired_rule(z$en$inner_fold_mse,z$finite$inner_fold_mse)
  stopifnot(identical(z$audited_folds,1:5), identical(z$rule,rule),
            identical(z$use_dsen,unname(rule$use_dsen["dsen"])),
            identical(z$dsen,if(z$use_dsen) z$finite else z$en),
            identical(z$fits$dsen,if(z$use_dsen) z$fits$finite else z$fits$en))
  for (arm in c("en","finite")) {
    b <- z[[arm]]
    grid <- grid_for(if (arm=="en") "en" else "dsen",protocol)
    pos <- arrayInd(which.min(b$grid_mse),dim(b$grid_mse))
    f <- z$fits[[arm]]
    stopifnot(identical(dim(b$grid_mse),c(100L,nrow(grid))), all(is.finite(b$grid_mse)),
              b$inner_mse==min(b$grid_mse), b$inner_mse==colMeans(matrix(b$inner_fold_mse,ncol=1))[1],
              b$alpha==grid$alpha[pos[2]], b$tau==grid$tau[pos[2]], b$frac_idx==pos[1],
              b$frac==protocol$frac[pos[1]], f$alpha==b$alpha, f$tau==b$tau,
              f$frac_idx==b$frac_idx, is.finite(f$intercept),
              f$lambda_max>0, abs(f$lambda/f$lambda_max-b$frac)<1e-12)
  }
  z
}
read_tuning <- function(dd,out,fp) {
  validate_tuning(restore(checkpoint(out,"tuning",dd$drug),identity_record(dd,fp)))
}
run_tuning <- function(dd,out,fp) {
  path <- checkpoint(out,"tuning",dd$drug)
  with_lock(paste0(path,".lock"), {
    if (!file.exists(path)) commit(path,identity_record(dd,fp),validate_tuning(tune(dd)))
    z <- read_tuning(dd,out,fp)
    message(dd$drug," tuning complete, use_dsen=",z$use_dsen," seconds=",z$seconds)
    TRUE
  })
}
tuning_row <- function(dd,z) {
  row <- data.frame(drug=dd$drug,hex=drug_key(dd$drug),status="success",n_samples=length(dd$y),
                    n_tissues=length(unique(dd$tissue)),p_screen=z$p_screen,use_dsen=z$use_dsen,
                    L_EN=z$en$inner_mse,L_DSEN=z$finite$inner_mse,d_bar=z$rule$d_bar,
                    se_d=z$rule$se_d,t_stat=z$rule$t_stat,seconds=z$seconds)
  for (arm in c("en","dsen","finite")) for (field in c("alpha","tau","frac_idx","frac","lambda_max","lambda")) {
    nm <- if (arm=="finite") paste0("finite_",field) else paste(field,arm,sep="_")
    row[[nm]] <- z$fits[[arm]][[field]]
  }
  for (k in 1:5) {
    row[[paste0("L_EN_",k)]] <- z$en$inner_fold_mse[k]
    row[[paste0("L_DSEN_",k)]] <- z$finite$inner_fold_mse[k]
    row[[paste0("d_",k)]] <- z$rule$d[k]
  }
  row
}
collect_tuning <- function(study,drugs,out,fp) {
  dest <- file.path(out,"final_tuning")
  durable("mkdir",dest)
  rows <- lapply(study$meta[drugs],function(dd) tuning_row(dd,read_tuning(dd,out,fp)))
  atomic_csv(do.call(rbind,rows),file.path(dest,"final_hparams_cc.csv"))
}
