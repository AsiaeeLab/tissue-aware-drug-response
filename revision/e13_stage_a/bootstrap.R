inventory <- load_inventory()
# A completed prefix is a list of sparse replicate records. Omitted entries are
# exact zeroes. Never average a prefix, so restarting cannot change summation order.
bootstrap_manifest <- function(out,fp,B) {
  dest <- file.path(out,"bootstrap")
  manifest <- list(tuning=checksum(fp), B=B, seed=13000000L, stride=1000L,
                   source=checked_md5(file.path(code_dir,"bootstrap.R")),
                   tuning_md5=checked_md5(vapply(fp$drugs,function(d) checkpoint(out,"tuning",d),"")))
  bind_manifest(dest,manifest)
  manifest
}
rep_seed <- function(manifest,drug,b) {
  # Stable across smoke, production, scheduling, retries and subsets.
  i <- match(drug, names(inventory))
  stopifnot(!is.na(i), b>=1L, b<manifest$stride)
  manifest$seed + i*manifest$stride + b
}
draw_indices <- function(tissue,seed) {
  set.seed(seed, kind="Mersenne-Twister",normal.kind="Inversion",sample.kind="Rejection")
  i <- seq_along(tissue)
  for(t in unique(as.character(tissue))) {
    j <- which(tissue==t)
    i[j] <- j[sample.int(length(j),length(j),replace=TRUE)]
  }
  stopifnot(identical(unname(tissue[i]),unname(tissue)))
  i
}
# Store one-based indices into [Shared | tissue 1 | ... | tissue T].
encode_fit <- function(f,s,features) {
  pairs <- c(list(f$shared), f$deviations)
  j <- unlist(lapply(pairs,function(x) match(x$feature,features)),use.names=FALSE)
  block <- rep(seq_along(pairs)-1L,vapply(pairs,nrow,integer(1)))
  coef <- unlist(lapply(pairs,"[[","coef"),use.names=FALSE)
  idx <- match(features[j],names(s$mu))
  A <- unname(coef/s$sd[idx])
  C <- unname(-s$mu[idx]*A)
  stopifnot(!anyNA(j),all(is.finite(A)),all(is.finite(C)))
  list(index=j+length(features)*block,coef=coef,A=A,C=C)
}
one_boot <- function(dd,z,seed,b) {
  now <- clock_sec()
  i <- draw_indices(dd$tissue,seed)
  s <- screen_train_only(dd$x[i,,drop=FALSE],dd$y[i],dd$tissue[i])
  d <- make_designs(s)
  t1 <- clock_sec()
  en <- refit(d$en,"en",z$en,protocol)
  t2 <- clock_sec()
  finite <- refit(d$dsen,"dsen",z$finite,protocol)
  t3 <- clock_sec()
  stopifnot(identical(names(finite$deviations),unique(as.character(dd$tissue))))
  audit <- data.frame(drug=dd$drug,rep=b,index_hash=checksum(i),p_screen=ncol(s$x),
                      lambda_max_en=en$lambda_max,lambda_en=en$lambda,nz_en=nrow(en$shared),
                      lambda_max_dsen=finite$lambda_max,lambda_dsen=finite$lambda,
                      nz_shared=nrow(finite$shared),nz_tissue=sum(vapply(finite$deviations,nrow,integer(1))),
                      sec_screen=t1-now,sec_en=t2-t1,sec_dsen=t3-t2,status="success",seed=seed)
  list(en=encode_fit(en,s,colnames(dd$x)),finite=encode_fit(finite,s,colnames(dd$x)),audit=audit)
}
check_prefix <- function(prefix,dd,bfp,complete=TRUE) {
  n <- length(prefix)
  stopifnot(n>0L,n<=bfp$B,if(complete) n==bfp$B else n==bfp$B || n%%20L==0L)
  for(b in seq_len(n)) {
    r <- prefix[[b]]
    a <- r$audit
    seed <- rep_seed(bfp,dd$drug,b)
    stopifnot(identical(a$rep,b),identical(a$seed,seed),identical(a$drug,dd$drug),
              identical(a$index_hash,checksum(draw_indices(dd$tissue,seed))),
              a$status=="success",a$nz_en==length(r$en$index),
              a$nz_shared+a$nz_tissue==length(r$finite$index),
              a$lambda_max_en>0,a$lambda_max_dsen>0,a$lambda_en>0,a$lambda_dsen>0)
  }
  invisible(TRUE)
}
bootstrap_locked <- function(dd,z,path,bfp,after_rep=NULL) {
  h <- identity_record(dd,bfp)
  prefix <- list()
  if (file.exists(path)) {
    prefix <- restore(path,h)
    check_prefix(prefix,dd,bfp,FALSE)
  }
  for (b in seq_len(bfp$B)) {
    if (b<=length(prefix)) next
    prefix[[b]] <- one_boot(dd,z,rep_seed(bfp,dd$drug,b),b)
    if (b%%20L==0L || b==bfp$B) {
      check_prefix(prefix,dd,bfp,FALSE)
      commit(path,h,prefix)
      message(dd$drug," committed ",b,"/",bfp$B)
    }
    if (!is.null(after_rep)) after_rep(b)
  }
  check_prefix(prefix,dd,bfp)
  TRUE
}
run_bootstrap <- function(dd,out,fp,bfp) {
  path <- checkpoint(out,"bootstrap",dd$drug)
  z <- read_tuning(dd,out,fp)
  with_lock(paste0(path,".lock"),bootstrap_locked(dd,z,path,bfp))
}
aggregate_arm <- function(prefix,arm,features,tissues) {
  B <- length(prefix)
  p <- length(features)
  cn <- c("Shared",tissues)
  cnt <- integer(p*length(cn))
  co <- A <- C <- numeric(length(cnt))
  for(r in prefix) {
    a <- r[[arm]]
    j <- a$index
    stopifnot(all(j>=1L & j<=length(cnt)),!anyDuplicated(j),length(a$coef)==length(j),
              all(a$coef!=0),length(a$A)==length(j),length(a$C)==length(j))
    cnt[j] <- cnt[j]+1L
    co[j] <- co[j]+a$coef
    A[j] <- A[j]+a$A
    C[j] <- C[j]+a$C
  }
  mat <- function(x) matrix(x,p,dimnames=list(features,cn))
  m <- mat(cnt)
  a <- mat(A/B)
  c0 <- mat(C/B)
  list(cnt=m[,1],tissue_cnt=m[,-1,drop=FALSE],mean_coefs=mat(co/B),tissues=tissues,
       nboot=B,n_success=B,A_tissue=a[,-1,drop=FALSE],C_tissue=c0[,-1,drop=FALSE],
       A_shared=a[,1],C_shared=c0[,1])
}
materialize <- function(dd,z,prefix,features,secondary=FALSE) {
  lev <- unique(as.character(dd$tissue))
  en <- aggregate_arm(prefix,"en",features,lev)
  # Frozen decision: this copy is equivalent to copying the same arm on every draw.
  use <- secondary || z$use_dsen
  ds <- if(use) aggregate_arm(prefix,"finite",features,lev) else en
  list(drug=dd$drug,status="success",cohort="cc",cell_line_ids=names(dd$y),tissue=dd$tissue,
       n_samples=length(dd$y),n_tissues=length(lev),use_dsen=z$use_dsen,
       candidate=if(secondary) "finite" else "primary",en_bootstrap=en,dsen_bootstrap=ds)
}
boot_file <- function(out,secondary=FALSE) file.path(out,"bootstrap",
  if(secondary) "dsen_finite_bootstrap_results.Rda" else "dsen_bootstrap_results.Rda")
collect_bootstrap <- function(study,drugs,out,fp,bfp) {
  dest <- file.path(out,"bootstrap")
  audit <- summaries <- list()
  for(secondary in c(FALSE,TRUE)) {
    all_results <- list()
    for(drug in drugs) {
      dd <- study$meta[[drug]]
      z <- read_tuning(dd,out,fp)
      prefix <- restore(checkpoint(out,"bootstrap",drug),identity_record(dd,bfp))
      check_prefix(prefix,dd,bfp)
      a <- materialize(dd,z,prefix,colnames(study$x),secondary)
      all_results[[drug]] <- a
      if (!secondary) {
        au <- do.call(rbind,lapply(prefix,"[[","audit"))
        audit[[drug]] <- au
        summaries[[drug]] <- data.frame(drug=drug,use_dsen=z$use_dsen,nboot=bfp$B,n_success=nrow(au),
          mean_p_screen=mean(au$p_screen),mean_nz_en=mean(au$nz_en),
          mean_nz_finite_shared=mean(au$nz_shared),mean_nz_finite_tissue=mean(au$nz_tissue),
          mean_nz_primary_shared=sum(a$dsen_bootstrap$cnt)/bfp$B,
          mean_nz_primary_tissue=sum(a$dsen_bootstrap$tissue_cnt)/bfp$B,
          sec_screen=sum(au$sec_screen),sec_en=sum(au$sec_en),sec_dsen=sum(au$sec_dsen))
      }
    }
    publish(boot_file(out,secondary),function(tmp) save(all_results,file=tmp,compress="gzip"))
    rm(all_results)
    gc()
  }
  atomic_csv(do.call(rbind,audit),file.path(dest,"bootstrap_audit.csv"))
  atomic_csv(do.call(rbind,summaries),file.path(dest,"bootstrap_summary.csv"))
  atomic_rds(list(manifest=bfp,md5=checked_md5(c(boot_file(out),boot_file(out,TRUE)))),
             file.path(dest,"published.rds"))
}
load_boot <- function(out,bfp,secondary=FALSE) {
  f <- boot_file(out,secondary)
  pub <- readRDS(file.path(out,"bootstrap","published.rds"))
  stopifnot(identical(pub$manifest,bfp),identical(pub$md5[f],checked_md5(f)))
  env <- new.env(parent=emptyenv())
  stopifnot(identical(load(f,envir=env),"all_results"))
  env$all_results
}
