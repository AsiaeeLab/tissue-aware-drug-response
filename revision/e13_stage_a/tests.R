# Compare a direct glmnet call, reconstructed without the fitting or sparse
# extraction wrappers, against the complete, published-shape single-draw result.
replay_one <- function(dd,z,seed) {
  r <- one_boot(dd,z,seed,1L)
  set.seed(seed)
  i <- seq_along(dd$y)
  for(t in unique(as.character(dd$tissue))) {
    j <- which(dd$tissue==t)
    i[j] <- sample(j,length(j),replace=TRUE)
  }
  stopifnot(identical(checksum(i),r$audit$index_hash),
            identical(i,draw_indices(dd$tissue,seed)),identical(unname(dd$tissue[i]),unname(dd$tissue)))
  s <- screen_train_only(dd$x[i,,drop=FALSE],dd$y[i],dd$tissue[i])
  d <- make_designs(s)
  features <- colnames(dd$x)
  j <- match(colnames(s$x),features)
  lev <- unique(as.character(dd$tissue))
  on <- materialize(dd,list(use_dsen=TRUE),list(r),features)
  off <- materialize(dd,list(use_dsen=FALSE),list(r),features)
  alt <- materialize(dd,list(use_dsen=FALSE),list(r),features,TRUE)
  stopifnot(identical(on$dsen_bootstrap,alt$dsen_bootstrap),identical(off$dsen_bootstrap,off$en_bootstrap),
            identical(off$en_bootstrap,alt$en_bootstrap),all(off$dsen_bootstrap$tissue_cnt==0),
            all(off$dsen_bootstrap$mean_coefs[,-1]==0),all(off$dsen_bootstrap$A_tissue==0),
            all(off$dsen_bootstrap$C_tissue==0),sum(on$dsen_bootstrap$tissue_cnt)>0)
  errors <- numeric()
  for(arm in c("en","dsen")) {
    b <- if(arm=="en") z$en else z$finite
    a <- on[[paste0(arm,"_bootstrap")]]
    x <- d[[arm]]$x
    pf <- rep(1,ncol(x))
    if(arm=="dsen") {
      for(t in seq_along(lev)) {
        eligible <- which(d$dsen$eligible[,t])
        pf[t*length(j)+eligible] <- b$tau*sqrt(mean(s$tissue==lev[t]))
      }
    }
    mx <- max(abs(as.numeric(crossprod(x,s$y-mean(s$y))))/length(i)/(pf/mean(pf)))/b$alpha
    lambda <- mx*protocol$frac[seq_len(b$frac_idx)]
    f <- glmnet::glmnet(x,s$y,alpha=b$alpha,lambda=lambda,penalty.factor=pf,intercept=TRUE,standardize=FALSE)
    stopifnot(f$jerr==0,ncol(f$beta)==length(lambda))
    beta <- matrix(as.numeric(f$beta[,length(lambda)]),nrow=length(j))
    expected <- matrix(0,nrow=length(features),ncol=length(lev)+1L)
    expected[j,seq_len(ncol(beta))] <- beta
    stopifnot(all(cbind(a$cnt,a$tissue_cnt)==(expected!=0)))
    errors <- c(errors,max(abs(a$mean_coefs-expected)))
    if(arm=="dsen") for(t in seq_along(lev)) {
      rows <- which(dd$tissue==lev[t])
      raw <- dd$x[rows,j,drop=FALSE]
      raw[is.na(raw)] <- 0
      coef <- beta[,t+1L]
      direct <- sweep(sweep(raw,2L,s$mu,"-"),2L,s$sd,"/") %*% coef
      exact <- raw %*% a$A_tissue[j,t]+sum(a$C_tissue[,t])
      errors <- c(errors,max(abs(direct-exact)),max(abs(coef/s$sd-a$A_tissue[j,t])),
                  max(abs(-s$mu*coef/s$sd-a$C_tissue[j,t])))
    }
  }
  stopifnot(max(errors)<=1e-12)
  message("PASS paired indices, fallback, finite copy, independent EN/DSEN coefficients and exact A/C maxerr=",
          format(max(errors),digits=6))
}
crash_test <- function(out,z) {
  # Exercise the normal 20-replicate commit with real glmnet fits on a small,
  # synthetic two-tissue problem. Kill after uncommitted work on replicate 21.
  set.seed(132)
  x <- matrix(rnorm(80*16),80,16,dimnames=list(paste0("L",1:80),paste0("x",1:16)))
  ti <- rep(c("A","B"),40)
  y <- x[,1]+x[,2]*ifelse(ti=="A",2,-2)+rnorm(80)
  dd <- list(drug=smoke_drugs[1],x=x,y=y,tissue=ti,foldid=rep(1:5,16))
  bfp <- list(B=23L,seed=13000000L,stride=1000L)
  scratch <- tempfile("kill-",out)
  durable("mkdir",scratch)
  run <- function(name,hook=NULL) {
    single_thread()
    path <- file.path(scratch,name)
    with_lock(paste0(path,".lock"),bootstrap_locked(dd,z,path,bfp,hook))
    restore(path,identity_record(dd,bfp))
  }
  truth <- run("truth.rds")
  child <- parallel::mcparallel(run("resume.rds",function(b) {
    if (b==21L) {
      writeLines("21",file.path(scratch,"killed_at"))
      tools::pskill(Sys.getpid(),signal=9L)
    }
  }),mc.set.seed=FALSE)
  result <- suppressWarnings(parallel::mccollect(child))
  path <- file.path(scratch,"resume.rds")
  partial <- restore(path,identity_record(dd,bfp))
  stopifnot(is.null(result[[1]]),identical(readLines(file.path(scratch,"killed_at")),"21"),length(partial)==20L)
  resumed <- run("resume.rds")
  stopifnot(identical(partial,resumed[1:20]))
  # Runtime measurements cannot be deterministic. Compare every other bit.
  scientific <- function(p) lapply(p,function(r) {
    r$audit <- r$audit[,!startsWith(names(r$audit),"sec_"),drop=FALSE]
    r
  })
  stopifnot(identical(serialize(scientific(truth),NULL),serialize(scientific(resumed),NULL)),
            identical(materialize(dd,list(use_dsen=TRUE),truth,colnames(x)),
                      materialize(dd,list(use_dsen=TRUE),resumed,colnames(x))))
  h <- identity_record(dd,bfp)
  bad <- readRDS(path)
  bad$value[[1]]$audit$status <- "corrupt"
  atomic_rds(bad,file.path(scratch,"bad.rds"))
  stopifnot(inherits(try(restore(file.path(scratch,"bad.rds"),h),silent=TRUE),"try-error"),
            inherits(try(restore(path,list()),silent=TRUE),"try-error"))
  message("PASS SIGKILL after draw 21, prefix 20/23, resumed indices and scientific results bit-identical",
          " (elapsed times excluded), checksum and fingerprint rejection")
}
run_tests <- function(study,out,fp) {
  stopifnot(identical(protocol$frac,exp(seq(0,log(.01),length.out=100L))),
            nrow(grid_for("en",protocol))==12L,nrow(grid_for("dsen",protocol))==60L,
            !paired_rule(rep(1,5),rep(1,5))$use_dsen["dsen"],
            paired_rule(rep(2,5),rep(1,5))$use_dsen["dsen"])
  for(drug in smoke_drugs) {
    dd <- study$meta[[drug]]
    dd$x <- study$x[names(dd$y),,drop=FALSE]
    refs <- reference_folds(dd)
    for(k in 1:5) invisible(checked_fold(dd,k,refs[[k]]))
    message("PASS ",drug," 5/5 E13 screens (mu, sd, mutations_dropped, eligible)")
  }
  best <- function(tau) list(alpha=.5,tau=tau,frac_idx=60L,frac=protocol$frac[60L])
  z <- list(en=best(Inf),finite=best(1))
  replay_one(dd,z,13000801L)
  crash_test(out,z)
  message("PASS Stage A unit tests")
}
