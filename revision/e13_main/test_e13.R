#!/usr/bin/env Rscript
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE)[1L])
code_dir <- dirname(normalizePath(script))
source(file.path(code_dir, "init.R"))
source(file.path(code_dir, "fixture.R"))
bytes <- function(x) serialize(x, NULL, version=2L)
fails <- function(expr) inherits(try(force(expr), silent=TRUE), "try-error")

filter_test <- function(study) {
  stopifnot(study$n_mut == 44039L, length(study$meta)==224L,
            !any(mutation_flag(c("MUT_Expr","MUT_CN"))),
            all(mutation_flag(c("mUt_x","BRAF_mut.hs","KRAS_MUT"))))
  # ceiling(.05 * 41) = 3. Test both tails, missingness and exact deduplication.
  n <- 41L
  j <- seq_len(n+10L)
  train <- seq_len(n)
  test <- j[-train]
  ids <- sprintf("id%02d", j)
  x <- cbind(rare_mut.hs=1*(j<=2), common_mut.hs=1*(j<=3), almost_mut.hs=1*(j>2),
             reverse_mut.hs=1*(j>3), duplicate_mut.hs=1*(j<=3),
             MUT_Expr=sin(j), MUT_CN=cos(j), const=1, x_Expr=j)
  x[4L,"common_mut.hs"] <- NA
  x[test[1],"common_mut.hs"] <- NA
  rownames(x) <- ids
  dd <- list(drug="filter", x=x, y=setNames(10*(j<=3)+j/3,ids), tissue=setNames(rep("A",length(j)),ids))
  a <- screen_rows(dd, train, test)
  direct <- screen_split(X_tr=x[train,], y_tr=dd$y[train], X_te=x[test,rev(colnames(x))])
  stopifnot(identical(direct,a[names(direct)]))
  dd$x[test,1:5] <- 1-dd$x[test,1:5]
  dd$y[test] <- 1e4
  b <- screen_rows(dd, train, test)
  stopifnot(identical(minority_filter(numeric_zero(x[train,]), .05),
                      c(FALSE,TRUE,FALSE,TRUE,TRUE,TRUE,TRUE,TRUE,TRUE)),
            identical(bytes(a[setdiff(names(a),c("xt","yt"))]), bytes(b[setdiff(names(b),c("xt","yt"))])),
            !identical(a$xt,b$xt), a$mutations_dropped==2L,
            all(c("common_mut.hs","reverse_mut.hs","x_Expr") %in% colnames(a$x)),
            !any(c("rare_mut.hs","almost_mut.hs","duplicate_mut.hs","const") %in% colnames(a$x)),
            identical(colnames(a$x), colnames(a$xt)), max(abs(colMeans(a$x))) < 1e-12,
            max(abs(colMeans(a$x^2)-1)) < 1e-12,
            a$xt[1,"common_mut.hs"] == -a$mu["common_mut.hs"]/a$sd["common_mut.hs"])
  dd$x[1,1] <- 2
  stopifnot(fails(screen_rows(dd, train, test)))
}
carrier_split <- function() {
  # First mutation has no carriers in A, two in B, exactly three in C.
  # Second has only two noncarriers in A. All three tissues have held-out rows.
  set.seed(73)
  tissue <- c(rep(c("A","B","C"), each=12L), "A","A","C","B")
  n <- length(tissue)
  ids <- sprintf("line_%02d",seq_len(n))
  x <- cbind(BRAF_mut.hs=as.numeric(seq_len(n) %in% c(13,14,25,26,27,38,40)),
             KRAS_mut.mis=c(rep(1,10),0,0,rep(0:1,12),1,1,0,0), x_Expr=rnorm(n))
  rownames(x) <- ids
  x[38,2:3] <- x[37,2:3]
  y <- 6*x[,1] + 4*x[,2] + 2*x[,3] + 7
  dd <- list(drug="carrier", x=x, y=y, tissue=setNames(tissue, ids))
  s <- screen_rows(dd, 1:36, 37:40)
  stopifnot(identical(colnames(s$x), colnames(x)))
  s
}
support_test <- function(s) {
  d <- make_designs(s)$dsen
  p <- d$p
  stopifnot(identical(unname(d$eligible[1,]), c(FALSE,FALSE,TRUE)),
            identical(unname(d$eligible[2,]), c(FALSE,TRUE,TRUE)),
            identical(as.numeric(d$x[,1]), as.numeric(s$x[,1])),
            d$xt[2,1] > d$xt[1,1], d$xt[3,3*p+1] != 0)
  for (t in seq_len(ncol(d$eligible))) {
    j <- t*p+seq_len(p)
    lev <- colnames(d$eligible)[t]
    train <- s$x
    held <- s$xt
    train[s$tissue!=lev,] <- 0
    held[s$tissuet!=lev,] <- 0
    train[,!d$eligible[,t]] <- held[,!d$eligible[,t]] <- 0
    stopifnot(identical(unname(as.matrix(d$x[,j])), unname(train)),
              identical(unname(as.matrix(d$xt[,j])), unname(held)))
  }
  pf <- penalties(d,"dsen",sqrt(2))
  active <- as.vector(d$eligible)
  stopifnot(all(pf[1:p]==1), all(pf[-(1:p)][!active]==1),
            all(abs(pf[-(1:p)][active]-sqrt(2/3))<1e-13))
  fit <- fit_path(d,.8,pf,protocol$frac)
  beta <- as.numeric(fit$beta[,100])
  pr <- as.numeric(predict(fit,newx=d$xt)[,100])
  stopifnot(beta[1] > 0, all(beta[-(1:p)][!active]==0),
            abs(pr[2]-pr[1]-(d$xt[2,1]-d$xt[1,1])*beta[1]) < 1e-10)
}
lambda_test <- function(dd, k) {
  support_test(carrier_split())
  idx <- split_indices(dd,k)
  train <- idx$train[idx$inner!=1L]
  val <- idx$train[idx$inner==1L]
  tissues <- unique(dd$tissue[train])
  stopifnot(length(tissues)==8L)
  error <- c(en=0, dsen=0, en_ti=0)
  check <- function(s, alphas, tight=FALSE) {
    ds <- make_designs(s)
    lev <- unique(as.character(s$tissue))
    p <- ncol(s$x)
    for (family in names(error)) {
      d <- ds[[family]]
      pf <- penalties(d,family,2)
      if (family == "en_ti") {
        stopifnot(identical(pf, c(rep(1,p),rep(0,length(lev)-1L))),
                  identical(d$reference,lev[1]), identical(d$x[,1:p],s$x),
                  all(d$x[,-(1:p)] == outer(s$tissue,lev[-1],"==")),
                  all(d$xt[,-(1:p)] == outer(s$tissuet,lev[-1],"==")))
      }
      for (alpha in alphas) {
        mx <- lambda_max(d,alpha,pf)
        if (family == "en_ti") {
          r <- s$y - ave(s$y, s$tissue)
          expected <- max(abs(crossprod(s$x,r))) * (p/(p+length(lev)-1)) / (length(r)*alpha)
          stopifnot(abs(mx-expected)<=1e-12)
        }
        # With several correlated, centered dummies glmnet's default stopping
        # criterion approximates the null fit. Converge it for this independent
        # multi-tissue check. Also check the unmodified call on two real tissues.
        auto <- if (tight && family == "en_ti") {
          default <- glmnet::glmnet(d$x,d$y,alpha=alpha,penalty.factor=pf,standardize=FALSE,intercept=TRUE)
          message(sprintf("Eight-tissue en_ti automatic path at default tolerance differs by %.4g. Checking the converged null fit.",abs(default$lambda[1]-mx)))
          glmnet::glmnet(d$x,d$y,alpha=alpha,penalty.factor=pf,standardize=FALSE,
                         intercept=TRUE,control=list(thresh=1e-28),nlambda=5L,lambda.min.ratio=.98)
        } else {
          glmnet::glmnet(d$x,d$y,alpha=alpha,penalty.factor=pf,standardize=FALSE,intercept=TRUE)
        }
        stopifnot(auto$jerr==0L, length(auto$lambda)>=3L)
        error[family] <<- max(error[family],abs(mx-auto$lambda[1]))
        stopifnot(error[family] <= 1e-12, abs(mx/auto$lambda[1]-1) <= 1e-12)
      }
    }
  }
  # The two-tissue split has an intercept and one unpenalized, nonconstant dummy.
  two <- which(dd$tissue %in% tissues[1:2])
  check(screen_rows(dd, intersect(train,two), intersect(val,two)), c(.05,.5,1))
  check(screen_rows(dd, train, val), .5, tight=TRUE)
  path <- tg_path(10, c(high=11, same=10, interior=1.2, low=.03), protocol$frac)
  stopifnot(identical(unname(path$used),c(10,10,1.2,.03)),
            identical(path$lambda[path$index],unname(path$used)), length(path$lambda)==102L)
  error
}

# Independently reconstruct held-out predictions from the saved sparse slots.
replay <- function(dd, k, f) {
  test <- which(dd$foldid == k)
  tissue <- dd$tissue[test]
  x <- numeric_zero(dd$x[test,names(f$mu),drop=FALSE])
  x <- sweep(sweep(x,2L,f$mu,"-"),2L,f$sd,"/")
  lev <- colnames(f$eligible)
  apply_pairs <- function(z,b) as.numeric(z[,b$feature,drop=FALSE] %*% b$coef)
  for (arm in setdiff(names(f$fits),c("rf","tmean"))) {
    a <- f$fits[[arm]]
    if (arm == "tglasso") {
      pred <- rep(NA_real_,nrow(x))
      for (t in lev) {
        j <- which(tissue==t)
        m <- a$by_tissue[[t]]
        pred[j] <- m$intercept + apply_pairs(x[j,,drop=FALSE],m$coefficients)
      }
    } else {
      pred <- a$intercept + apply_pairs(x,a$shared)
      if (arm=="en_ti") pred <- pred + apply_pairs(onehot(tissue,lev),a$dummies)
      for (t in names(a$deviations)) {
        j <- which(tissue==t)
        pred[j] <- pred[j] + apply_pairs(x[j,,drop=FALSE],a$deviations[[t]])
      }
    }
    stopifnot(max(abs(f$pred[,arm]-pred)) < 1e-12)
  }
}
regression_test <- function(dd, k, fp, log) {
  path <- file.path(dirname(bulk),"e12_reg","checkpoints","cc",drug_key(dd$drug),
                    sprintf("fold_%02d.rds",k))
  z <- readRDS(path)
  old_fp <- readRDS(file.path(dirname(bulk),"e12_reg","fingerprint.rds"))
  stopifnot(identical(z$header$fingerprint,old_fp), identical(fp$input_md5,old_fp$input_md5),
            identical(z$header$drug,dd$drug), identical(z$header$k,k), z$status=="complete",
            identical(z$header$cell_line_ids,names(dd$y)), identical(z$header$y,dd$y),
            identical(z$header$tissue,dd$tissue), identical(z$header$foldid,dd$foldid),
            identical(z$header$inner_foldid,dd$inner_foldid[[k]]),
            identical(z$checksum,checksum(z$fold)))
  old <- z$fold
  f <- fit_fold(dd,k,protocol)
  log_line(log,"Regression fold seconds",paste(names(f$timing),round(f$timing,3),collapse=", "),
           "worker peak KiB",f$peak_rss_kib)
  check_fold(f,dd,k,protocol)
  replay(dd,k,f)
  map <- c(en="en_reg",dsen="dsen_size_p1se",dsen_p05se="dsen_size_p05se",
           dsen_argmin="dsen_size_argmin")
  reference <- old$pred[,map,drop=FALSE]
  colnames(reference) <- names(map)
  maxerr <- max(abs(f$pred[,names(map)]-reference))
  stopifnot(maxerr==0, identical(bytes(f$pred[,names(map)]),bytes(reference)),
            identical(f$test_ids,old$test_ids), identical(f$mu,old$mu), identical(f$sd,old$sd),
            identical(f$eligible,old$eligible), identical(f$best$en,old$best$en),
            identical(f$best$dsen,old$best$size), identical(f$decisions$d,old$decisions$size$d),
            identical(unname(f$decisions$use_dsen),unname(old$decisions$size$use_dsen)),
            any(f$decisions$use_dsen), !all(f$decisions$use_dsen))
  for (family in c("en","size")) {
    a <- if (family=="en") f$fits$en else f$finite
    b <- old$fits[[family]]
    unpack <- function(pairs) {
      beta <- numeric(length(f$mu))
      beta[match(pairs$feature,names(f$mu))] <- pairs$coef
      beta
    }
    beta <- c(unpack(a$shared),unlist(lapply(a$deviations,unpack),use.names=FALSE))
    stopifnot(identical(bytes(beta),bytes(b$beta)), identical(a$intercept,b$intercept),
              identical(a$lambda,b$lambda), identical(bytes(a$pred),bytes(b$pred)))
  }
  maxerr
}

# Instrument production routines only in this local scope. Compare the actual
# forest, every inner loss, training screens (including TG) and fitted parameters.
capture_fold <- function(dd, cfg) {
  screens <- losses <- list()
  forest <- NULL
  screen <- screen_rows
  score <- loss_table
  screen_rows <- function(dd, train, test, cfg) {
    s <- screen(dd, train, test, cfg)
    screens[[length(screens)+1L]] <<- s[setdiff(names(s),c("xt","yt","tissuet"))]
    s
  }
  loss_table <- function(d, family, cfg) {
    result <- score(d,family,cfg)
    losses[[length(losses)+1L]] <<- result
    result
  }
  predict <- function(object, ...) {
    forest <<- object$forest
    stats::predict(object,...)
  }
  environment(rf_fit) <- environment()
  environment(tune_tissue) <- environment()
  environment(tglasso_fit) <- environment()
  environment(fit_fold) <- environment()
  f <- fit_fold(dd,1L,cfg)
  check_fold(f,dd,1L,cfg)
  replay(dd,1L,f)
  lev <- colnames(f$eligible)
  stopifnot(length(screens)==6L+length(lev), length(losses)==15L, !is.null(forest),
            sum(lengths(losses))==5L*length(cfg$frac)*length(cfg$alpha)*(2L+length(cfg$tau)))
  for (t in seq_along(lev)) {
    train <- which(dd$foldid!=1L & dd$tissue!=lev[t])
    stopifnot(identical(names(screens[[6L+t]]$y),names(dd$y)[train]))
  }
  params <- function(a) a[setdiff(names(a),"pred")]
  list(screens=screens, losses=losses, best=f$best, decisions=f$decisions, eligible=f$eligible,
       fits=lapply(f$fits,params), finite=params(f$finite), forest=forest, pred=f$pred)
}
scramble_test <- function(dd) {
  idx <- which(dd$foldid==1L)
  a <- capture_fold(dd,protocol)
  dd$x[idx,1] <- 1-dd$x[rev(idx),1]
  dd$x[idx,-1] <- 37+dd$x[rev(idx),-1]
  dd$y[idx] <- -dd$y[rev(idx)]
  b <- capture_fold(dd,protocol)
  for (nm in setdiff(names(a),"pred")) stopifnot(identical(bytes(a[[nm]]),bytes(b[[nm]])))
  stopifnot(!identical(a$pred,b$pred), all(a$decisions$use_dsen),
            identical(a$pred[,"tmean"],b$pred[,"tmean"]))
  fallback <- capture_fold(make_fixture(FALSE),fixture_config())
  stopifnot(!any(fallback$decisions$use_dsen),
            all(fallback$pred[,names(protocol$rules)]==fallback$pred[,"en"]))
  choose <- function(d) unname(paired_rule(2+d,rep(2,5))$use_dsen)
  stopifnot(identical(choose(rep(0,5)),rep(FALSE,3)), identical(choose(rep(1,5)),rep(TRUE,3)),
            identical(choose(c(0,0,0,0,5)),c(FALSE,TRUE,TRUE)),
            identical(choose(c(-1,-1,-1,-1,5)),c(FALSE,FALSE,TRUE)))
}
report_test <- function(dd,folds,root) {
  baseline <- matrix(0,length(dd$y),length(bases),dimnames=list(names(dd$y),bases))
  anno <- list(genes=setNames(sub("_.*","",colnames(dd$x)),colnames(dd$x)),targets=list(fixture="BRAF"))
  r <- drug_report(dd,folds,baseline,anno)
  tables <- write_reports(list(r),root,"fixture")
  scores <- tables$per_drug
  stopifnot(nrow(scores)==24L, nrow(tables$summary)==24L, nrow(tables$tissue_summary)==24L,
            nrow(tables$fold_diagnostics)==120L, nrow(tables$biomarker_summary)==90L,
            nrow(tables$vs_legacy_e8_e11)==240L, nrow(tables$tglasso_tuning)==15L,
            nrow(tables$predictions)==length(dd$y), all(scores$n_folds==5L),
            all(scores$pct_vs_en[scores$arm=="en"]==0),
            all(tables$biomarker_summary$targets_recovered %in% 0:1),
            any(tables$biomarker_summary$targets_recovered==1))
  for (nm in names(tables)) {
    saved <- read.csv(file.path(root,paste0("fixture_",nm,".csv")))
    stopifnot(identical(dim(saved),dim(tables[[nm]])), identical(names(saved),names(tables[[nm]])))
  }
  for (group in unique(scores$subgroup)) {
    keep <- strata(dd$tissue)[[group]]
    for (arm in protocol$arms) {
      obs <- scores[scores$arm==arm & scores$subgroup==group,]
      err <- (dd$y-tables$predictions[[arm]])^2
      expected <- mean(vapply(1:5,function(k) mean(err[keep & dd$foldid==k]),0.0))
      stopifnot(obs$outer_mse==expected, obs$n_test==sum(keep))
    }
  }
  dd$tissue[] <- "SKIN"
  empty <- score_drug(dd,baseline)
  stopifnot(all(is.na(empty$outer_mse[empty$subgroup=="hematopoietic_only"])))
}
resume_test <- function(dd,cfg,root,log) {
  resumed <- file.path(root,"resumed")
  control <- file.path(root,"control")
  fp <- list(config=cfg,fixture=TRUE)
  bind_manifest(resumed,fp)
  bind_manifest(control,fp)
  ready <- file.path(root,"at-fold-3")
  child <- parallel::mcparallel({
    normal <- fit_fold
    fit_fold <- function(dd,k,cfg) {
      if (k==3L) {
        stopifnot(file.create(ready))
        repeat Sys.sleep(.05)
      }
      normal(dd,k,cfg)
    }
    environment(fit_locked) <- environment()
    environment(run_drug) <- environment()
    run_drug(dd,resumed,fp,log)
  }, mc.set.seed=FALSE)
  on.exit(if (!is.null(child)) {
    tools::pskill(child$pid, tools::SIGKILL)
    suppressWarnings(parallel::mccollect(child))
  }, add=TRUE)
  deadline <- clock_sec()+90
  while (!file.exists(ready)) {
    if (clock_sec()>deadline || length(parallel::mccollect(child,wait=FALSE)))
      stop("Worker did not reach fold 3")
    Sys.sleep(.05)
  }
  blocked <- filelock::lock(lock_path(resumed,dd$drug),timeout=0)
  before <- read_drug(dd,resumed,fp,complete=FALSE)
  stopifnot(is.null(blocked),length(before)==2L,fails(read_drug(dd,resumed,fp)))
  tools::pskill(child$pid, tools::SIGKILL)
  suppressWarnings(parallel::mccollect(child))
  child <- NULL

  restart_log <- file.path(root,"restart.log")
  restarted <- parallel::mcparallel(run_drug(dd,resumed,fp,restart_log), mc.set.seed=FALSE)
  status <- parallel::mccollect(restarted)
  if (!identical(unname(status),list(TRUE))) stop("Restart failed: ",status[[1]])
  run_drug(dd,control,fp,log)
  trace <- readLines(restart_log)
  stopifnot(sum(grepl("skip fold [12] ",trace))==2L,!any(grepl("commit fold [12] ",trace)),
            sum(grepl("commit fold [345] ",trace))==3L)
  actual <- read_drug(dd,resumed,fp)
  reference <- read_drug(dd,control,fp)
  stopifnot(identical(bytes(before),bytes(actual[1:2])))
  for (k in 1:5) {
    for (nm in c("pred","fold_mse","fits","best","decisions","finite"))
      stopifnot(identical(bytes(actual[[k]][[nm]]),bytes(reference[[k]][[nm]])))
  }
  changed <- fp
  changed$config$alpha <- .9
  bad <- actual[[1]]
  bad$pred[1,1] <- bad$pred[1,1]+1
  stopifnot(fails(bind_manifest(resumed,changed)), fails(run_drug(dd,resumed,changed,log)),
            fails(read_drug(dd,resumed,changed)), fails(check_fold(bad,dd,1L,cfg)))
  path <- drug_path(control,dd$drug)
  damaged <- readRDS(path)
  damaged$folds[[1]] <- bad
  atomic_rds(damaged,path)
  stopifnot(fails(read_drug(dd,control,fp)))
  report_test(dd,actual,root)
}
run_tests <- function(log) {
  pass <- function(n, what) {
    message("PASS ",n,"/5  ",what)
    log_line(log,"PASS",n,what)
  }
  cap <- c("OMP_NUM_THREADS","MKL_NUM_THREADS","OPENBLAS_NUM_THREADS",
           "VECLIB_MAXIMUM_THREADS","NUMEXPR_NUM_THREADS")
  allowed <- parallel::mcaffinity()
  stopifnot(all(Sys.getenv(cap)=="1"),length(allowed)<=2L,
            identical(protocol$arms,c("dsen","en","en_ti","rf","tglasso","tmean","dsen_p05se","dsen_argmin")),
            identical(protocol$frac,exp(seq(0,log(.01),length.out=100L))),
            nrow(grid_for("en",protocol))==12L,nrow(grid_for("en_ti",protocol))==12L,
            nrow(grid_for("dsen",protocol))==60L)
  log_line(log,"CPU affinity",paste(allowed,collapse=","),"single-thread caps",paste(Sys.getenv(cap),collapse=","))
  fs <- load_inventory()
  fp <- fingerprint(fs)
  study <- load_study(fs)
  filter_test(study)
  anno <- read_annotations(study$meta,colnames(study$x))
  stopifnot(sum(vapply(study$meta,function(d) length(d$inner_foldid),1L))==1120L)
  dd <- study$meta$AZD6482
  dd$x <- study$x[names(dd$y),,drop=FALSE]
  base <- read_baselines(dd)
  scored <- score_drug(dd,base)
  for (arm in bases) {
    original <- readRDS(baseline_path(dd$drug,arm))
    stopifnot(identical(scored$outer_mse[scored$arm==arm & scored$subgroup=="all"],original$outer_mse))
  }
  rm(study)
  gc(verbose=FALSE)
  pass(1,"224 E8 cohorts, outer assignments, 1120 inner partitions, 44039 mutations and training-only screen")
  err <- lambda_test(dd,3L)
  pass(2,paste("maximum absolute entry errors",paste(names(err),sprintf("%.3g",err),collapse=", ")))
  message("Test 3/5  Recomputing AZD6482 outer fold 3 on the full E13 grid")
  log_line(log,"START regression AZD6482 fold 3")
  maxerr <- regression_test(dd,3L,fp,log)
  pass(3,paste("AZD6482 fold 3 vs E12, EN and three DSEN rules, byte-identical, maxerr =",maxerr))
  rm(dd)
  gc(verbose=FALSE)
  fixture <- make_fixture()
  scramble_test(fixture)
  pass(4,"outer-test scrambling, byte-identical training screens, losses, fits and choices for all six models")
  test_dir <- file.path(bulk,"tests")
  durable("mkdir",test_dir)
  root <- tempfile("fixture-",tmpdir=test_dir)
  durable("mkdir",root)
  on.exit(unlink(root,recursive=TRUE),add=TRUE)
  resume_test(fixture,fixture_config(),root,log)
  pass(5,"SIGKILL after fold 2, locked resume, all eight predictions byte-identical, corruption rejection and CSVs")
  stopifnot(identical(fp,fingerprint(fs)))
  atomic_rds(fp,file.path(test_dir,"verified_fingerprint.rds"))
}
stopifnot(!length(commandArgs(TRUE)))
attempt("test",run_tests)
