# All preprocessing and all design weights are estimated anew for each training set.
numeric_zero <- function(x) {
  x <- as_numeric_matrix(x)
  x[is.na(x)] <- 0
  x
}
minority_filter <- function(x, rate) {
  mut <- mutation_flag(colnames(x))
  xm <- x[, mut, drop=FALSE]
  check_binary(xm)
  carriers <- colSums(xm != 0)
  keep <- !mut
  keep[mut] <- pmin(carriers, nrow(x)-carriers) >= ceiling(rate*nrow(x))
  keep
}
# This API takes only training outcomes. Held-out outcomes are attached by
# screen_rows after the transform, for scoring and cell-line bookkeeping.
screen_train_only <- function(X_tr, y_tr, tissue_tr, cfg=protocol) {
  x <- numeric_zero(X_tr)
  stopifnot(nrow(x) == length(y_tr), nrow(x) > 1L, all(is.finite(y_tr)),
            !is.null(colnames(x)), !anyDuplicated(colnames(x)))
  keep <- minority_filter(x, cfg$minority)
  pp <- preprocess_features(x[, keep, drop=FALSE], y_tr, var_thresh=cfg$var_thresh,
                            cor_thresh=cfg$cor_thresh, scale_features=FALSE)
  if (pp$n_features < 2L) stop("Fewer than two retained features in training split")
  mu <- colMeans(pp$x)
  centered <- sweep(pp$x, 2L, mu, "-")
  sd <- sqrt(colMeans(centered^2))
  stopifnot(all(is.finite(sd) & sd > 0), is.null(tissue_tr) || length(tissue_tr)==nrow(x))
  list(raw=pp$x, x=sweep(centered, 2L, sd, "/"), mu=mu, sd=sd,
       mutations_dropped=sum(!keep), y=y_tr, tissue=tissue_tr)
}
screen_split <- function(X_tr, y_tr, X_te, cfg=protocol) {
  s <- screen_train_only(X_tr, y_tr, NULL, cfg)
  xt <- numeric_zero(X_te[, names(s$mu), drop=FALSE])
  stopifnot(nrow(xt)>0L, identical(colnames(xt), colnames(s$x)))
  s$xt <- sweep(sweep(xt, 2L, s$mu, "-"), 2L, s$sd, "/")
  s
}
screen_rows <- function(dd, train, test, cfg=protocol) {
  stopifnot(!any(train %in% test))
  s <- screen_split(dd$x[train,,drop=FALSE], dd$y[train], dd$x[test,,drop=FALSE], cfg)
  s$yt <- dd$y[test]
  s$tissue <- dd$tissue[train]
  s$tissuet <- dd$tissue[test]
  stopifnot(identical(rownames(s$x), names(s$y)), identical(rownames(s$xt), names(s$yt)))
  s
}
split_indices <- function(dd, k) {
  train <- which(dd$foldid != k)
  inner <- dd$inner_foldid[[k]]
  stopifnot(identical(names(inner), names(dd$y)[train]))
  list(train=train, test=which(dd$foldid == k), inner=inner)
}

# One shared block and one block per tissue. Rows stay in the original cell-line order.
deviations <- function(z, rows, eligible) {
  blocks <- lapply(seq_along(rows), function(t) {
    block <- z[rows[[t]],, drop=FALSE]
    block[, !eligible[,t]] <- 0
    block
  })
  mat <- Matrix::bdiag(blocks)
  mat[order(unlist(rows, use.names=FALSE)),, drop=FALSE]
}
onehot <- function(tissue, lev) {
  z <- outer(as.character(tissue), lev, "==") * 1
  colnames(z) <- paste0("tissue_", make.names(lev, unique=TRUE))
  z
}
design <- function(x, xt, y, yt, p, residual=y-mean(y)) {
  # glmnet rescales its internal standardized-y lambdas by sd_y on return.
  # On the public path scale sd_y cancels. Cache the null scores once per split.
  score <- abs(as.numeric(crossprod(x, residual))) / length(y)
  list(x=x, xt=xt, y=y, yt=yt, p=p, score=score)
}
make_designs <- function(s, cfg=protocol) {
  lev <- unique(as.character(s$tissue))
  stopifnot(length(lev) >= 2L, all(s$tissuet %in% lev))
  rows <- lapply(lev, function(t) which(s$tissue == t))
  held <- lapply(lev, function(t) which(s$tissuet == t))
  n <- nrow(s$x)
  p <- ncol(s$x)
  mut <- mutation_flag(colnames(s$x))
  eligible <- matrix(TRUE, p, length(lev), dimnames=list(colnames(s$x), lev))
  for (t in seq_along(rows)) {
    i <- rows[[t]]
    nt <- length(i)
    carriers <- colSums(s$raw[i, mut, drop=FALSE] != 0)
    eligible[mut,t] <- pmin(carriers, nt-carriers) >= cfg$local_min
    # Center over all n rows, including the n-nt implicit zeros outside this block.
    z <- s$x[i,, drop=FALSE]
    m <- colSums(z)/n
    q <- (colSums(sweep(z, 2L, m, "-")^2) + (n-nt)*m^2)/n
    eligible[,t] <- eligible[,t] & q > 0
  }
  augmented <- function(z, idx)
    cbind(Matrix::Matrix(z, sparse=TRUE), deviations(z, idx, eligible))
  ds <- design(augmented(s$x, rows), if (!is.null(s$xt)) augmented(s$xt, held), s$y, s$yt, p)
  ds$eligible <- eligible
  ds$weights <- rep(sqrt(lengths(rows)/n), each=p)
  if (is.null(s$xt)) return(list(en=design(s$x, NULL, s$y, NULL, p), dsen=ds))
  # First training tissue is the reference. The null model fits each tissue mean.
  ti <- design(cbind(s$x, onehot(s$tissue, lev)[,-1L,drop=FALSE]),
               cbind(s$xt, onehot(s$tissuet, lev)[,-1L,drop=FALSE]),
               s$y, s$yt, p, s$y - ave(s$y, s$tissue))
  ti$reference <- lev[1]
  list(en=design(s$x, s$xt, s$y, s$yt, p), en_ti=ti, dsen=ds)
}
penalties <- function(d, family, tau=Inf) {
  if (family == "en") return(rep(1, d$p))
  if (family == "en_ti") return(c(rep(1, d$p), rep(0, ncol(d$x)-d$p)))
  stopifnot(family == "dsen", is.finite(tau))
  v <- tau*d$weights
  # Retain the E12 slots and their unit weights even for forced zeros.
  v[!as.vector(d$eligible)] <- 1
  c(rep(1, d$p), v)
}
lambda_max <- function(d, alpha, pf) {
  penalized <- pf > 0
  stopifnot(alpha >= .001, length(d$score) == length(pf), all(is.finite(pf) & pf >= 0),
            any(penalized))
  # glmnet normalizes over ALL slots (including unpenalized dummies).
  mx <- max(d$score[penalized] / (pf[penalized]/mean(pf))) / alpha
  stopifnot(is.finite(mx), mx > 0)
  mx
}
fit_path <- function(d, alpha, pf, frac, cfg=protocol) {
  fit_lambdas(d, alpha, pf, lambda_max(d, alpha, pf)*frac, cfg)
}
fit_lambdas <- function(d, alpha, pf, lambda, cfg) {
  stopifnot(length(lambda) > 0L, all(is.finite(lambda) & lambda > 0), all(diff(lambda) < 0))
  fit <- glmnet::glmnet(d$x, d$y, alpha=alpha, penalty.factor=pf, lambda=lambda,
                        standardize=cfg$standardize, intercept=cfg$intercept)
  # Never interpolate a truncated path or silently select its endpoint.
  if (fit$jerr != 0 || length(fit$lambda) != length(lambda) ||
      ncol(fit$beta) != length(lambda) || length(fit$a0) != length(lambda) ||
      any(!is.finite(fit$lambda)) || any(abs(fit$lambda/lambda-1) > 1e-12)) stop("Incomplete or misaligned glmnet path")
  fit
}
grid_for <- function(family, cfg) {
  expand.grid(alpha=cfg$alpha, tau=if (family == "dsen") cfg$tau else Inf,
              KEEP.OUT.ATTRS=FALSE)
}
loss_table <- function(d, family, cfg) {
  grid <- grid_for(family, cfg)
  mse <- matrix(NA_real_, length(cfg$frac), nrow(grid))
  for (g in seq_len(nrow(grid))) {
    pf <- penalties(d, family, grid$tau[g])
    fit <- fit_path(d, grid$alpha[g], pf, cfg$frac, cfg)
    # No 's' lookup. These are the actual fitted columns of the explicit path.
    pred <- sweep(as.matrix(d$xt %*% fit$beta), 2L, fit$a0, "+")
    mse[,g] <- colMeans((pred-d$yt)^2)
  }
  stopifnot(all(is.finite(mse)))
  mse
}
winner <- function(tables, family, cfg) {
  grid <- grid_for(family, cfg)
  # Column-major order breaks exact ties by tau, then alpha, then fraction index.
  losses <- do.call(rbind, lapply(tables, function(tab) as.vector(tab[[family]])))
  stopifnot(nrow(losses) == cfg$k, ncol(losses) == length(cfg$frac)*nrow(grid))
  mses <- colMeans(losses)
  best <- which.min(mses)
  pos <- arrayInd(best, c(length(cfg$frac), nrow(grid)))
  i <- pos[1L]
  g <- pos[2L]
  list(alpha=grid$alpha[g], tau=grid$tau[g], frac_idx=i, frac=cfg$frac[i],
       inner_mse=mses[best], inner_fold_mse=losses[,best],
       grid_mse=matrix(mses, length(cfg$frac), nrow(grid)))
}
paired_rule <- function(en, ds, cfg=protocol) {
  stopifnot(length(en) == cfg$k, length(ds) == cfg$k)
  d <- en-ds
  delta <- mean(d)
  se <- sd(d)/sqrt(cfg$k)
  list(d=d, d_bar=delta, se_d=se, t_stat=if (!se && !delta) NA_real_ else delta/se,
       use_dsen=delta > cfg$rules*se)
}
sparse_pairs <- function(features, beta) {
  stopifnot(length(features) == length(beta), all(is.finite(beta)))
  nz <- which(beta != 0)
  data.frame(feature=features[nz], coef=beta[nz], row.names=NULL, stringsAsFactors=FALSE)
}
refit <- function(d, family, best, cfg) {
  pf <- penalties(d, family, best$tau)
  i <- best$frac_idx
  # Follow the same warm-start path up to and including the selected fraction.
  fit <- fit_path(d, best$alpha, pf, cfg$frac[seq_len(i)], cfg)
  beta <- as.numeric(fit$beta[,i])
  intercept <- unname(fit$a0[i])
  pr <- if (is.null(d$xt)) numeric() else as.numeric(d$xt %*% beta) + intercept
  stopifnot(length(pr) == length(d$yt), all(is.finite(pr)), all(is.finite(beta)))
  p <- d$p
  features <- if (family=="dsen") rownames(d$eligible) else colnames(d$x)[seq_len(p)]
  a <- list(pred=setNames(pr, names(d$yt)), intercept=intercept,
            shared=sparse_pairs(features, beta[seq_len(p)]),
            alpha=best$alpha, tau=best$tau, frac_idx=i, frac=best$frac,
            lambda_max=fit$lambda[1], lambda=fit$lambda[i])
  if (family == "dsen") {
    lev <- colnames(d$eligible)
    a$deviations <- setNames(lapply(seq_along(lev), function(t)
      sparse_pairs(features, beta[t*p + seq_len(p)])), lev)
  }
  if (family == "en_ti") {
    a$reference <- d$reference
    a$dummies <- sparse_pairs(colnames(d$x)[-seq_len(p)], beta[-seq_len(p)])
  }
  a
}
