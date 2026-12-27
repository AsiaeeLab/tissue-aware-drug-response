# No external outcomes in this API. Test IDs are dataset-qualified because the
# same cell can have observations on both external platforms.
test_ids <- function(v) paste(v$dataset,v$cell_line,sep="/")
training_designs <- function(s,cfg) {
  # Satisfy E13's held-out design contract using one training row per tissue.
  # Only x, y and training-design statistics are used in solving the paths.
  i <- which(!duplicated(s$tissue))
  s$xt <- s$x[i,,drop=FALSE]
  s$yt <- s$y[i]
  s$tissuet <- s$tissue[i]
  make_designs(s,cfg)
}
block_prediction <- function(x,b) {
  if (!nrow(b)) return(numeric(nrow(x)))
  as.numeric(x[,b$feature,drop=FALSE] %*% b$coef)
}
external_linear <- function(fit,xt,tissuet,lev) {
  pred <- fit$intercept + block_prediction(xt,fit$shared)
  if (!is.null(fit$deviations)) {
    stopifnot(identical(names(fit$deviations),lev))
    for (tis in lev) {
      j <- which(tissuet==tis)
      if (length(j)) pred[j] <- pred[j] + block_prediction(xt[j,,drop=FALSE],fit$deviations[[tis]])
    }
  }
  if (!is.null(fit$dummies)) {
    stopifnot(identical(fit$reference,lev[1L]))
    pred <- pred + block_prediction(onehot(tissuet,lev)[,-1L,drop=FALSE],fit$dummies)
  }
  setNames(pred,rownames(xt))
}
external_tg <- function(dd,s,cfg) {
  seen <- which(s$tissuet %in% s$tissue)
  pred <- setNames(rep(NA_real_,nrow(s$xt)),rownames(s$xt))
  s$tissuet <- s$tissuet[seen]
  s$xt <- s$xt[seen,,drop=FALSE]
  s$yt <- s$yt[seen]
  tg <- tglasso_fit(dd,seq_along(dd$y),s,cfg)
  pred[seen] <- tg$pred
  tg$pred <- pred
  tg
}
external_mean <- function(s) {
  tm <- tmean_fit(s)
  tm$overall <- mean(s$y)
  tm$pred[!s$tissuet %in% s$tissue] <- tm$overall
  tm
}
select_rules <- function(fits,decision) {
  fits$dsen_finite <- fits$dsen
  for (arm in names(decision$use_dsen))
    fits[[arm]] <- if (decision$use_dsen[arm]) fits$dsen_finite else fits$en
  fits
}
fit_external <- function(dd,xt,tissuet,cfg=protocol,progress=function(...) NULL) {
  start <- clock_sec()
  stopifnot(identical(rownames(dd$x),names(dd$y)),nrow(xt)==length(tissuet),
            !anyDuplicated(rownames(xt)),!anyNA(tissuet))
  times <- setNames(numeric(6),c("screen","en","en_ti","dsen","rf","tglasso"))
  timed <- function(name,expr) {
    t0 <- clock_sec()
    ans <- force(expr)
    times[name] <<- times[name]+clock_sec()-t0
    ans
  }
  # Exactly one fold-wise screen for the three penalized families.
  tables <- vector("list",cfg$k)
  for (k in seq_len(cfg$k)) {
    ds <- timed("screen",{
      split <- screen_rows(dd,which(dd$foldid!=k),which(dd$foldid==k),cfg)
      make_designs(split,cfg)
    })
    for (family in cfg$families)
      tables[[k]][[family]] <- timed(family,loss_table(ds[[family]],family,cfg))
    progress("CV ",k,"/",cfg$k," p=",ds$en$p)
    rm(ds,split)
  }
  best <- setNames(lapply(cfg$families,function(f) winner(tables,f,cfg)),cfg$families)
  rule <- paired_rule(best$en$inner_fold_mse,best$dsen$inner_fold_mse,cfg)
  s <- timed("screen",screen_split(dd$x,dd$y,xt,cfg))
  s$tissue <- dd$tissue
  s$tissuet <- tissuet
  s$yt <- setNames(rep(NA_real_,nrow(xt)),rownames(xt))
  lev <- unique(as.character(dd$tissue))
  ds <- timed("screen",training_designs(s,cfg))
  eligible <- ds$dsen$eligible
  fits <- list()
  for (family in cfg$families) {
    fits[[family]] <- timed(family,{
      a <- refit(ds[[family]],family,best[[family]],cfg)
      a$pred <- external_linear(a,s$xt,tissuet,lev)
      a
    })
  }
  rm(ds)
  fits <- select_rules(fits,rule)
  fits$tmean <- external_mean(s)
  progress("full screen p=",ncol(s$x)," use_dsen=",rule$use_dsen["dsen"],", starting RF")
  fits$rf <- timed("rf",rf_fit(s,1L,cfg))
  progress("RF done, starting TG-LASSO")
  fits$tglasso <- timed("tglasso",external_tg(dd,s,cfg))
  fits <- fits[all_arms]
  pred <- do.call(cbind,lapply(fits,"[[","pred"))
  list(fits=fits,pred=pred,best=best,decisions=rule,eligible=eligible,
       mu=s$mu,sd=s$sd,mutations_dropped=s$mutations_dropped,
       timing=c(times,total=clock_sec()-start),peak_rss_kib=peak_rss_kib())
}
fit_unit <- function(u,x,cfg,progress) {
  dd <- u[c("drug","y","tissue","foldid")]
  dd$x <- x[names(dd$y),,drop=FALSE]
  xt <- x[u$validation$cell_line,,drop=FALSE]
  rownames(xt) <- test_ids(u$validation)
  fit_external(dd,xt,u$validation$tissue,cfg,progress)
}
