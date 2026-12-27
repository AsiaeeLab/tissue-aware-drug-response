# A unit's rows are indexed by cell-line ID throughout. No E8 fold ID enters CV.
unit_split <- function(dd,heldout,cfg=config) {
  lev <- sort(unique(as.character(dd$tissue)))
  h <- match(heldout,lev)
  stopifnot(!is.na(h),length(lev)>=3L,identical(names(dd$y),names(dd$tissue)))
  test <- dd$tissue==heldout
  tissue_train <- dd$tissue[!test]
  y <- dd$y[!test]
  stopifnot(!heldout %in% tissue_train,length(unique(tissue_train))==length(lev)-1L)
  set.seed(cfg$inner_seed+h)
  fold <- as.integer(caret::createFolds(tissue_train,k=cfg$k,list=FALSE))
  stopifnot(identical(sort(unique(fold)),seq_len(cfg$k)),
            all(table(as.character(tissue_train),fold)>0L))
  list(drug=dd$drug,heldout_tissue=heldout,h=h,tissue=tissue_train,y=y,
       foldid=setNames(fold,names(y)),test_y=dd$y[test])
}
training_designs <- function(s,cfg) {
  # E13 expects an in-domain validation matrix. Use one training row per tissue
  # for that argument only. Discard those predictions before scoring unseen X.
  i <- which(!duplicated(s$tissue))
  s$xt <- s$x[i,,drop=FALSE]
  s$yt <- s$y[i]
  s$tissuet <- s$tissue[i]
  make_designs(s,cfg)
}
predict_unseen <- function(fit,z) {
  b <- fit$shared
  effect <- if (nrow(b)) as.numeric(z[,b$feature,drop=FALSE] %*% b$coef) else numeric(nrow(z))
  setNames(fit$intercept+effect,rownames(z))
}
select_fits <- function(en,finite,decisions) {
  fits <- list(en=en,dsen_finite=finite)
  for (arm in names(decisions$use_dsen))
    fits[[arm]] <- if (decisions$use_dsen[[arm]]) finite else en
  fits
}
mean_fit <- function(y,ids) {
  m <- mean(y)
  list(intercept=m,shared=sparse_pairs(character(),numeric()),pred=setNames(rep(m,length(ids)),ids))
}
screen_counts <- function(s,j)
  data.frame(inner_fold=j,n_train=length(s$y),p_screen=ncol(s$x),mutations_dropped=s$mutations_dropped)

# No outer-test outcomes in this API. The caller scores only after both refits.
fit_training <- function(dd,xt,cfg,progress) {
  stopifnot(identical(rownames(dd$x),names(dd$y)),identical(names(dd$foldid),names(dd$y)),
            !any(rownames(xt) %in% names(dd$y)))
  times <- c(screen_design=0,en=0,dsen=0)
  timed <- function(stage,expr) {
    t0 <- clock_sec()
    value <- force(expr)
    times[stage] <<- times[stage]+(clock_sec()-t0)
    value
  }
  tables <- vector("list",cfg$k)
  screens <- vector("list",cfg$k)
  for (j in seq_len(cfg$k)) {
    designs <- timed("screen_design",{
      s <- screen_rows(dd,which(dd$foldid!=j),which(dd$foldid==j),cfg)
      screens[[j]] <- screen_counts(s,j)
      make_designs(s,cfg)
    })
    for (family in cfg$families)
      tables[[j]][[family]] <- timed(family,loss_table(designs[[family]],family,cfg))
    progress("CV ",j,"/",cfg$k," p=",designs$en$p)
    rm(s,designs)
  }
  best <- setNames(lapply(cfg$families,function(f) winner(tables,f,cfg)),cfg$families)
  decisions <- paired_rule(best$en$inner_fold_mse,best$dsen$inner_fold_mse,cfg)
  designs <- timed("screen_design",{
    s <- screen_split(dd$x,dd$y,xt,cfg)
    s$tissue <- dd$tissue
    training_designs(s,cfg)
  })
  refit_unseen <- function(family) timed(family,{
    fit <- refit(designs[[family]],family,best[[family]],cfg)
    fit$pred <- predict_unseen(fit,s$xt)
    fit
  })
  en <- refit_unseen("en")
  finite <- refit_unseen("dsen")
  fits <- select_fits(en,finite,decisions)
  fits$train_mean <- mean_fit(dd$y,rownames(xt))
  pred <- do.call(cbind,lapply(fits,"[[","pred"))
  stopifnot(identical(dimnames(pred),list(rownames(xt),cfg$arms)),all(is.finite(pred)))
  list(pred=pred,fits=fits,best=best,decisions=decisions,
       shared_nonzero=vapply(fits,function(f) nrow(f$shared),0L),
       const_pred=vapply(fits,function(f) sd(f$pred)==0,TRUE),
       mu=s$mu,sd=s$sd,eligible=designs$dsen$eligible,
       screen=rbind(do.call(rbind,screens),screen_counts(s,0L)),timing=times)
}
fit_unit <- function(u,x,cfg=config,progress=function(...) NULL) {
  start <- clock_sec()
  dd <- u[c("drug","y","tissue","foldid")]
  dd$x <- x[names(dd$y),,drop=FALSE]
  xt <- x[names(u$test_y),,drop=FALSE]
  f <- fit_training(dd,xt,cfg,progress)
  f$mse <- colMeans((f$pred-u$test_y)^2)
  f$timing <- c(f$timing,total=clock_sec()-start)
  f
}
