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
check_pairs <- function(z, allowed) {
  stopifnot(is.data.frame(z), identical(names(z), c("feature","coef")),
            !anyDuplicated(z$feature), all(z$feature %in% allowed),
            all(is.finite(z$coef) & z$coef != 0))
}
checksum <- function(x) digest::digest(x,algo="md5",serializeVersion=2L)
unit_path <- function(out,u) file.path(out,"checkpoints","units",
                                      paste0(drug_key(u$drug),"__",u$heldout_tissue,".rds"))
check_fit <- function(f,u,cfg) {
  ids <- names(u$test_y)
  features <- names(f$mu)
  lev <- unique(as.character(u$tissue))
  stopifnot(!u$heldout_tissue %in% lev,!any(ids %in% names(u$y)),
            identical(dimnames(f$pred),list(ids,cfg$arms)),all(is.finite(f$pred)),
            identical(f$mse,colMeans((f$pred-u$test_y)^2)),all(is.finite(f$mse)),
            identical(names(f$fits),cfg$arms),identical(names(f$best),cfg$families),
            identical(f$shared_nonzero,vapply(f$fits,function(a) nrow(a$shared),0L)),
            identical(f$const_pred,vapply(f$fits,function(a) sd(a$pred)==0,TRUE)),
            identical(names(f$sd),features),!anyDuplicated(features),length(features)>=2L,
            all(is.finite(f$mu)),all(is.finite(f$sd) & f$sd>0),
            identical(dimnames(f$eligible),list(features,lev)),is.logical(f$eligible),!anyNA(f$eligible),
            identical(f$screen$inner_fold,c(seq_len(cfg$k),0L)),
            all(f$screen$n_train==length(u$y)-c(tabulate(u$foldid,nbins=cfg$k),0L)),
            all(f$screen$p_screen>=2L),tail(f$screen$p_screen,1)==length(features),
            all(f$screen$mutations_dropped>=0L),
            identical(names(f$timing),c("screen_design","en","dsen","total")),
            all(is.finite(f$timing) & f$timing>=0))
  for (a in cfg$arms) stopifnot(identical(f$fits[[a]]$pred,f$pred[,a]))
  for (family in cfg$families) {
    b <- f$best[[family]]
    fit <- if (family=="en") f$fits$en else f$fits$dsen_finite
    grid <- grid_for(family,cfg)
    pos <- arrayInd(which.min(b$grid_mse),dim(b$grid_mse))
    stopifnot(identical(dim(b$grid_mse),c(length(cfg$frac),nrow(grid))),
              all(is.finite(b$grid_mse)),identical(b$alpha,grid$alpha[pos[2]]),
              identical(b$tau,grid$tau[pos[2]]),identical(b$frac_idx,pos[1]),
              identical(b$frac,cfg$frac[pos[1]]),length(b$inner_fold_mse)==cfg$k,
              identical(b$inner_mse,min(b$grid_mse)),
              identical(colMeans(matrix(b$inner_fold_mse,ncol=1))[1],b$inner_mse),
              fit$alpha==b$alpha,fit$tau==b$tau,fit$frac_idx==b$frac_idx,fit$frac==b$frac,
              is.finite(fit$lambda_max),fit$lambda_max>0,is.finite(fit$intercept),
              abs(fit$lambda/fit$lambda_max-b$frac)<=1e-12)
    check_pairs(fit$shared,features)
  }
  finite <- f$fits$dsen_finite
  stopifnot(identical(names(finite$deviations),lev),is.null(f$fits$en$deviations))
  for (t in lev) check_pairs(finite$deviations[[t]],features[f$eligible[,t]])
  rule <- paired_rule(f$best$en$inner_fold_mse,f$best$dsen$inner_fold_mse,cfg)
  stopifnot(identical(rule,f$decisions),identical(f$fits$train_mean,mean_fit(u$y,ids)))
  for (a in names(cfg$rules))
    stopifnot(identical(f$fits[[a]],if (rule$use_dsen[[a]]) finite else f$fits$en))
  invisible(TRUE)
}
read_unit <- function(out,u,fp) {
  path <- unit_path(out,u)
  z <- readRDS(path)
  if (!identical(z$status,"complete") || !identical(z$fingerprint,fp) || !identical(z$unit,u))
    stop("Checkpoint identity, cohort or fingerprint mismatch: ",path)
  if (!identical(z$checksum,checksum(z$fit))) stop("Checkpoint MD5 mismatch: ",path)
  check_fit(z$fit,u,fp$config)
  z$fit
}
run_unit <- function(out,u,fp,compute) {
  path <- unit_path(out,u)
  with_lock(paste0(path,".lock"),{
    if (!identical(readRDS(file.path(out,"fingerprint.rds")),fp)) stop("Run fingerprint mismatch")
    resume <- file.exists(path)
    if (!resume) {
      fit <- compute()
      check_fit(fit,u,fp$config)
      atomic_rds(list(status="complete",fingerprint=fp,unit=u,fit=fit,checksum=checksum(fit)),path)
    }
    z <- read_unit(out,u,fp)
    message(if (resume) "Validated " else "Committed ",u$drug," / ",u$heldout_tissue,
            sprintf("  %.2f s",z$timing["total"]))
    TRUE
  })
}
run_workers <- function(units,study,out,fp,workers) {
  durable("mkdir",file.path(out,"checkpoints","units"))
  durable("mkdir",file.path(out,"logs"))
  log <- tempfile("fit-",file.path(out,"logs"),".log")
  message("Fit log ",log)
  stopifnot(all(diff(units$cost_seconds)<=0))
  work <- function(i) {
    cpus <- runtime()
    start <- clock_sec()
    key <- units$key[i]
    progress <- function(...) {
      cat(format(Sys.time(),"%FT%T%z"),Sys.getpid(),key,round(clock_sec()-start,2),
          paste0(...,collapse=""),"\n",file=log,append=TRUE)
    }
    tryCatch({
      progress("start cpus=",cpus)
      u <- unit_split(study$meta[[units$drug[i]]],units$heldout_tissue[i],fp$config)
      run_unit(out,u,fp,function() fit_unit(u,study$x,fp$config,progress))
      progress("complete")
      TRUE
    },error=function(e) {
      progress("FAILED ",conditionMessage(e))
      message(key,": ",conditionMessage(e))
      conditionMessage(e)
    })
  }
  start <- clock_sec()
  status <- parallel::mclapply(seq_len(nrow(units)),work,mc.cores=workers,
                               mc.preschedule=FALSE,mc.set.seed=FALSE)
  failed <- !vapply(status,identical,TRUE,TRUE)
  if (any(failed)) stop("Failed units: ",paste(units$key[failed],collapse=", "),". See ",log)
  message(sprintf("Worker pool elapsed %.2f s",clock_sec()-start))
}
