durable <- function(op, ...) {
  args <- c(file.path(code_dir, "durable.py"), op, ...)
  status <- system2("python3", shQuote(args))
  if (status != 0L) stop("Durability operation failed: ", op)
}
publish <- function(path, writer) {
  tmp <- tempfile(pattern=".e13-", tmpdir=dirname(path))
  on.exit(unlink(tmp), add=TRUE)
  writer(tmp)
  durable("fsync-file", tmp)
  # Only the R process holding the lock can publish. A surviving fsync helper
  # cannot rename an old checkpoint after a killed worker loses its lock.
  if (!file.rename(tmp, path)) stop("Atomic rename failed: ", path)
  durable("fsync-dir", dirname(path))
}
atomic_rds <- function(x, path) publish(path, function(tmp) saveRDS(x, tmp))
atomic_csv <- function(x, path) publish(path, function(tmp) write.csv(x, tmp, row.names=FALSE))

with_lock <- function(path, expr, timeout=0) {
  lock <- filelock::lock(path, timeout=timeout)
  if (is.null(lock)) stop("Another live process holds ", path)
  on.exit(filelock::unlock(lock), add=TRUE)
  force(expr)
}
bind_manifest <- function(out, fp) {
  durable("mkdir", out)
  with_lock(file.path(out, "fingerprint.lock"), {
    path <- file.path(out, "fingerprint.rds")
    if (!file.exists(path)) atomic_rds(fp, path)
    if (!identical(readRDS(path), fp)) stop("Run fingerprint mismatch: ", path)
  }, timeout=Inf)
}
log_line <- function(log, ...) {
  line <- paste(format(Sys.time(), "%FT%T%z"), Sys.getpid(), paste(..., collapse=" "))
  cat(line, "\n", file=log, append=TRUE, sep="")
}
peak_rss_kib <- function() {
  hwm <- grep("^VmHWM:", readLines("/proc/self/status"), value=TRUE)
  rss <- as.numeric(strsplit(trimws(hwm), "[[:space:]]+")[[1L]][2L])
  stopifnot(is.finite(rss), rss > 0)
  rss
}

# Each rewrite publishes the entire completed prefix under a single drug lock.
drug_path <- function(out, drug) file.path(out, "checkpoints", "cc", paste0(drug_key(drug), ".rds"))
lock_path <- function(out, drug) paste0(drug_path(out, drug), ".lock")
header <- function(dd, fp) {
  list(drug=dd$drug, cohort="cc", fingerprint=fp, cell_line_ids=names(dd$y),
       y=dd$y, tissue=dd$tissue, foldid=dd$foldid, inner_foldid=dd$inner_foldid)
}
check_pairs <- function(z, allowed) {
  stopifnot(is.data.frame(z), identical(names(z), c("feature","coef")),
            !anyDuplicated(z$feature), all(z$feature %in% allowed),
            all(is.finite(z$coef) & z$coef != 0))
}
check_tg <- function(tg, s_train, features, lev, cfg) {
  choices <- tg$by_tissue
  stopifnot(identical(names(choices), lev), tg$alpha == 1, tg$lambda_max > 0)
  path <- tg_path(tg$lambda_max, vapply(choices, "[[", 0.0, "best_lambda"), cfg$frac)
  stopifnot(length(tg$lambda_path) == length(path$lambda),
            all(abs(tg$lambda_path/path$lambda-1) <= 1e-12))
  for (t in seq_along(lev)) {
    a <- choices[[t]]
    stopifnot(a$n_val == sum(s_train == lev[t]), a$n_fit+a$n_val == length(s_train),
              a$p_fit >= 2L, is.finite(a$intercept), length(a$mse_path) == length(cfg$frac),
              all(is.finite(a$mse_path)), a$frac_idx == which.min(a$mse_path),
              a$val_mse == min(a$mse_path), a$best_frac == cfg$frac[a$frac_idx],
              abs(a$best_lambda/a$lambda_max - a$best_frac) <= 1e-12,
              a$lambda_used == path$used[t], a$path_idx == path$index[t],
              abs(tg$lambda_path[a$path_idx] - a$lambda_used) <= 1e-12)
    check_pairs(a$coefficients, features)
  }
}
check_fold <- function(f, dd, k, cfg) {
  test <- which(dd$foldid == k)
  ids <- names(dd$y)[test]
  features <- names(f$mu)
  lev <- unique(as.character(dd$tissue[-test]))
  stages <- c("screen_design", cfg$arms)
  stopifnot(identical(f$test_ids, ids), identical(dimnames(f$pred), list(ids, cfg$arms)),
            all(is.finite(f$pred)), identical(f$fold_mse, colMeans((f$pred-dd$y[test])^2)),
            identical(dimnames(f$eligible), list(features, lev)), length(features) >= 2L,
            !anyDuplicated(features), identical(names(f$sd), features), all(is.finite(f$mu)),
            all(is.finite(f$sd) & f$sd > 0), is.logical(f$eligible), !anyNA(f$eligible),
            identical(names(f$fits), cfg$arms), identical(names(f$best), cfg$families),
            identical(names(f$timing), c(stages, "total")), all(is.finite(f$timing) & f$timing >= 0),
            identical(names(f$stage_peak_rss_kib), stages), all(f$stage_peak_rss_kib > 0),
            is.finite(f$peak_rss_kib), f$peak_rss_kib > 0)
  for (arm in cfg$arms) stopifnot(identical(f$fits[[arm]]$pred, f$pred[,arm]))
  for (family in cfg$families) {
    best <- f$best[[family]]
    fit <- if (family=="dsen") f$finite else f$fits[[family]]
    grid <- grid_for(family, cfg)
    pos <- arrayInd(which.min(best$grid_mse), dim(best$grid_mse))
    stopifnot(identical(dim(best$grid_mse), c(length(cfg$frac), nrow(grid))),
              all(is.finite(best$grid_mse)), identical(best$alpha, grid$alpha[pos[2]]),
              identical(best$tau, grid$tau[pos[2]]), identical(best$frac_idx, pos[1]),
              identical(best$frac, cfg$frac[pos[1]]), length(best$inner_fold_mse) == cfg$k,
              identical(best$inner_mse, min(best$grid_mse)),
              identical(colMeans(matrix(best$inner_fold_mse,ncol=1))[1], best$inner_mse),
              fit$alpha == best$alpha, fit$tau == best$tau, fit$frac_idx == best$frac_idx,
              fit$frac == best$frac, is.finite(fit$lambda_max), fit$lambda_max > 0,
              abs(fit$lambda/fit$lambda_max-best$frac) <= 1e-12,
              identical(names(fit$pred), ids), all(is.finite(fit$pred)), is.finite(fit$intercept))
    check_pairs(fit$shared, features)
  }
  stopifnot(identical(names(f$finite$deviations), lev), f$fits$en_ti$reference == lev[1L])
  check_pairs(f$fits$en_ti$dummies, colnames(onehot(lev,lev))[-1L])
  for (tis in lev) check_pairs(f$finite$deviations[[tis]], features[f$eligible[,tis]])
  rule <- paired_rule(f$best$en$inner_fold_mse, f$best$dsen$inner_fold_mse, cfg)
  stopifnot(identical(rule, f$decisions))
  for (arm in names(cfg$rules))
    stopifnot(identical(f$fits[[arm]], if (rule$use_dsen[arm]) f$finite else f$fits$en))
  rf <- f$fits$rf
  i <- which.min(rf$grid$oob_mse)
  stopifnot(identical(rf$grid[1:2], rf_grid(length(features)+length(lev), cfg)),
            all(is.finite(rf$grid$oob_mse)), rf$winner == i, rf$oob_mse == rf$grid$oob_mse[i],
            rf$mtry == rf$grid$mtry[i], rf$min.node.size == rf$grid$min.node.size[i],
            rf$num.trees == cfg$rf_trees, rf$seed == cfg$rf_seed+k, nzchar(rf$forest_md5))
  check_tg(f$fits$tglasso, dd$tissue[-test], features, lev, cfg)
  stopifnot(identical(f$fits$tmean, tmean_fit(list(tissue=dd$tissue[-test], tissuet=dd$tissue[test],
                                                  y=dd$y[-test], yt=dd$y[test]))))
  invisible(TRUE)
}
checksum <- function(x) digest::digest(x, algo="md5", serializeVersion=2L)
read_drug <- function(dd, out, fp, complete=TRUE) {
  path <- drug_path(out, dd$drug)
  z <- readRDS(path)
  if (!identical(z$header, header(dd, fp))) stop("Checkpoint fingerprint or cohort mismatch: ", path)
  n <- length(z$folds)
  stopifnot(n > 0L, n <= fp$config$k, !complete || n == fp$config$k,
            identical(z$status, if (n == fp$config$k) "complete" else "partial"),
            identical(z$checksum, checksum(z$folds)))
  for (k in seq_len(n)) check_fold(z$folds[[k]], dd, k, fp$config)
  z$folds
}
run_drug <- function(dd, out, fp, log) {
  single_thread()
  durable("mkdir", dirname(drug_path(out, dd$drug)))
  with_lock(lock_path(out, dd$drug), fit_locked(dd, out, fp, log))
}
fit_locked <- function(dd, out, fp, log) {
  path <- drug_path(out, dd$drug)
  if (!identical(readRDS(file.path(out, "fingerprint.rds")), fp)) stop("Run fingerprint mismatch")
  folds <- if (file.exists(path)) read_drug(dd, out, fp, complete=FALSE) else list()
  for (k in seq_len(fp$config$k)) {
    if (k <= length(folds)) {
      log_line(log, dd$drug, "skip fold", k, "validated")
      next
    }
    f <- fit_fold(dd, k, fp$config)
    check_fold(f, dd, k, fp$config)
    folds[[k]] <- f
    z <- list(header=header(dd, fp), status=if (k == fp$config$k) "complete" else "partial",
              folds=folds, checksum=checksum(folds))
    atomic_rds(z, path)
    log_line(log, dd$drug, "commit fold", k, "seconds", round(f$timing["total"], 2),
             "mse", paste(format(f$fold_mse, digits=9), collapse=","))
    rm(z, f)
    gc(verbose=FALSE)
  }
  TRUE
}
