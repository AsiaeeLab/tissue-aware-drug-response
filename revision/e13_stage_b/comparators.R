tmean_fit <- function(s) {
  means <- tapply(s$y, s$tissue, mean)
  list(pred=setNames(as.numeric(means[as.character(s$tissuet)]), names(s$yt)), means=means)
}

# E8/E10 RF uses the full one-hot basis and retains the first OOB minimum.
rf_grid <- function(p, cfg) {
  expand.grid(mtry=unique(pmax(1L, floor(c(sqrt(p), p/10, p/3)))),
              min.node.size=cfg$rf_nodes, KEEP.OUT.ATTRS=FALSE)
}
rf_fit <- function(s, k, cfg) {
  lev <- unique(as.character(s$tissue))
  x <- as.data.frame(cbind(s$x, onehot(s$tissue, lev)))
  xt <- as.data.frame(cbind(s$xt, onehot(s$tissuet, lev)))
  grid <- rf_grid(ncol(x), cfg)
  grid$oob_mse <- NA_real_
  seed <- cfg$rf_seed+k
  best <- NULL
  for (i in seq_len(nrow(grid))) {
    fit <- ranger::ranger(x=x, y=as.numeric(s$y), num.trees=cfg$rf_trees,
                          num.threads=1L, mtry=grid$mtry[i], min.node.size=grid$min.node.size[i],
                          seed=seed, write.forest=TRUE)
    grid$oob_mse[i] <- fit$prediction.error
    stopifnot(is.finite(grid$oob_mse[i]))
    if (is.null(best) || fit$prediction.error < best$prediction.error) best <- fit
  }
  i <- which.min(grid$oob_mse)
  list(pred=setNames(predict(best, data=xt, num.threads=1L)$predictions, names(s$yt)),
       grid=grid, winner=i, mtry=grid$mtry[i], min.node.size=grid$min.node.size[i],
       oob_mse=grid$oob_mse[i], num.trees=cfg$rf_trees, seed=seed,
       forest_md5=digest::digest(best$forest, algo="md5", serializeVersion=2L))
}

# Each tissue chooses an absolute lambda on a screen that has never seen that tissue.
tune_tissue <- function(dd, train, tis, cfg) {
  val <- dd$tissue[train] == tis
  s <- screen_rows(dd, train[!val], train[val], cfg)
  d <- design(s$x, s$xt, s$y, s$yt, ncol(s$x))
  path <- fit_path(d, 1, rep(1, d$p), cfg$frac, cfg)
  pred <- sweep(as.matrix(d$xt %*% path$beta), 2L, path$a0, "+")
  mse <- colMeans((pred-d$yt)^2)
  stopifnot(all(is.finite(mse)))
  i <- which.min(mse)
  list(n_fit=length(s$y), n_val=length(s$yt), p_fit=d$p,
       lambda_max=path$lambda[1], best_lambda=path$lambda[i], best_frac=cfg$frac[i],
       frac_idx=i, val_mse=unname(mse[i]), mse_path=unname(mse))
}
tg_path <- function(mx, selected, frac) {
  used <- pmin(selected, mx)
  path <- sort(unique(c(mx * frac, unname(used))), decreasing=TRUE)
  list(lambda=path, used=used, index=match(used, path))
}
tglasso_fit <- function(dd, train, s, cfg) {
  lev <- unique(as.character(s$tissue))
  stopifnot(identical(names(dd$y)[train], names(s$y)), all(s$tissuet %in% lev))
  choices <- setNames(lapply(lev, function(tis) tune_tissue(dd, train, tis, cfg)), lev)
  # Refit once on the common all-training screen. Keep penalties below the base path.
  d <- design(s$x, s$xt, s$y, s$yt, ncol(s$x))
  pf <- rep(1, d$p)
  mx <- lambda_max(d, 1, pf)
  path <- tg_path(mx, vapply(choices, "[[", 0.0, "best_lambda"), cfg$frac)
  fit <- fit_lambdas(d, 1, pf, path$lambda, cfg)
  actual <- fit$lambda[path$index]
  stopifnot(all(abs(actual/path$used-1) <= 1e-12), all(abs(actual-path$used) <= 1e-12))
  pred <- setNames(rep(NA_real_, length(s$yt)), names(s$yt))
  for (t in seq_along(lev)) {
    i <- path$index[t]
    beta <- as.numeric(fit$beta[,i])
    intercept <- unname(fit$a0[i])
    choices[[t]] <- c(choices[[t]], list(lambda_used=unname(path$used[t]), path_idx=i,
                       intercept=intercept, coefficients=sparse_pairs(colnames(s$x), beta)))
    j <- which(s$tissuet == lev[t])
    pred[j] <- as.numeric(s$xt[j,,drop=FALSE] %*% beta) + intercept
  }
  list(pred=pred, alpha=1, lambda_max=mx, lambda_path=fit$lambda, by_tissue=choices)
}
