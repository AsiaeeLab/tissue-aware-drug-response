fails <- function(expr) inherits(try(force(expr),silent=TRUE),"try-error")
bytes <- function(x) serialize(x,NULL,version=2L)
test_cli <- function() {
  stopifnot(identical(runtime(),"24-25"),
            all(Sys.getenv(c("OMP_NUM_THREADS","MKL_NUM_THREADS","OPENBLAS_NUM_THREADS",
                             "VECLIB_MAXIMUM_THREADS","NUMEXPR_NUM_THREADS"))=="1"),
            identical(Sys.getenv("TMPDIR"),file.path(stage_root,"tmp")),
            fails(parse_cli(character())),fails(parse_cli(c("--smoke","--workers","3"),"3")),
            fails(parse_cli(c("--all","--workers","25"),"25")),
            fails(parse_cli(c("--all","--workers","3"),"2")),
            fails(parse_cli(c("--test","--all"))),parse_cli("--report-only")$report,
            parse_cli(c("--smoke","--report-only"))$mode=="smoke",
            parse_cli(c("--all","--workers","24"),"24")$workers==24L,
            identical(config$alpha,c(.05,.1,.15,.2,.3,.4,.5,.6,.7,.8,.9,1)),
            identical(config$tau,c(1,sqrt(2),2,2*sqrt(2),4)),
            identical(config$frac,exp(seq(0,log(.01),length.out=100L))),
            identical(config$rules,c(dsen=1,dsen_p05se=.5,dsen_argmin=0)),config$local_min==3L)
  message("PASS affinity, environment, worker limits, explicit grids and paired rules")
}
test_splits <- function(study) {
  units <- study$units
  stopifnot(nrow(study$x)==442L,sum(mutation_flag(colnames(study$x)))==44039L,
            all(diff(units$cost_seconds)<=0),sum(units$drug=="QL-XII-61")==3L,
            sum(units$drug=="Dabrafenib")==7L)
  observed <- vector("list",nrow(units))
  for (i in seq_len(nrow(units))) {
    drug <- units$drug[i]
    hold <- units$heldout_tissue[i]
    dd <- study$meta[[drug]]
    u <- unit_split(dd,hold)
    tr <- which(dd$tissue!=hold)
    te <- which(dd$tissue==hold)
    observed[[i]] <- names(u$test_y)
    stopifnot(identical(names(u$foldid),names(dd$y)[tr]),u$h==units$h[i],
              identical(u$test_y,dd$y[te]),!any(names(u$test_y) %in% names(u$foldid)),
              identical(u$y,dd$y[tr]),identical(u$tissue,dd$tissue[tr]))
    for (j in 1:5) {
      train <- names(u$foldid)[u$foldid!=j]
      val <- names(u$foldid)[u$foldid==j]
      stopifnot(!any(train %in% val),!any(dd$tissue[c(train,val)]==hold),
                length(unique(dd$tissue[train]))==units$n_tissues[i]-1L)
    }
    if (drug=="Dabrafenib") {
      old <- readRDS(file.path(e5_dir,"checkpoints",drug_key(drug),"pooled01",
                               paste0(drug_key(hold),"_en.rds")))
      stopifnot(identical(old$inner_foldid,u$foldid),identical(old$test_ids,names(u$test_y)))
    }
    if (drug=="QL-XII-61") {
      # Exercise actual two-tissue designs on a slice of the real features.
      dd <- u[c("y","tissue","foldid")]
      dd$x <- study$x[names(dd$y),which(!mutation_flag(colnames(study$x)))[1:256],drop=FALSE]
      for (j in 1:5) {
        s <- screen_rows(dd,which(dd$foldid!=j),which(dd$foldid==j))
        d <- make_designs(s)$dsen
        stopifnot(ncol(d$eligible)==2L,ncol(d$x)==3L*d$p,
                  !hold %in% colnames(d$eligible))
      }
    }
  }
  check_coverage(units,study$meta,observed)
  observed[[1]][1] <- observed[[1]][2]
  stopifnot(fails(check_coverage(units,study$meta,observed)))
  message("PASS exclusion in 8215 inner splits, all 7 Dabrafenib E5 assignments, ",
          "15 two-tissue QL-XII-61 designs and duplicate rejection")
}
test_mask <- function() {
  i <- 1:51
  x <- cbind(rare_mut.hs=1*(i<=2),keep_mut.mis=1*(i<=3),opposite_mut.hs=1*(i>2),
             near_mut.tr=1*(i>3),MUT_Expr=i,MUT_CN=i^2)
  rownames(x) <- paste0("id",i)
  x[4,"keep_mut.mis"] <- NA
  x[42,"keep_mut.mis"] <- NA
  tr <- 1:41
  te <- 42:51
  y <- setNames(10*(i<=3)+i/3,rownames(x))
  train <- numeric_zero(x[tr,])
  a <- screen_split(x[tr,],y[tr],x[te,])
  x[te,] <- 1-x[te,]
  b <- screen_split(x[tr,],y[tr],x[te,])
  stopifnot(identical(minority_filter(train,.05),c(FALSE,TRUE,FALSE,TRUE,TRUE,TRUE)),
            identical(colnames(a$x),colnames(x)[c(2,4,5,6)]),a$mutations_dropped==2L,
            identical(a[setdiff(names(a),"xt")],b[setdiff(names(b),"xt")]),!identical(a$xt,b$xt))
  for (nm in colnames(a$x)) {
    mu <- mean(train[,nm])
    sigma <- sqrt(mean((train[,nm]-mu)^2))
    stopifnot(abs(a$mu[nm]-mu)<1e-12,abs(a$sd[nm]-sigma)<1e-12,
              max(abs(b$xt[,nm]-(numeric_zero(x[te,nm,drop=FALSE])[,1]-mu)/sigma))<1e-12)
  }
  x[1,"rare_mut.hs"] <- 2
  stopifnot(fails(screen_split(x[tr,],y[tr],x[te,])))
  message("PASS training-only population scaler, both mutation tails, imputation and binary audit")
}
fixture <- function() {
  set.seed(934L)
  ids <- sprintf("line%03d",1:120)
  tissue <- setNames(rep(c("A","B","SKIN"),each=40),ids)
  x <- matrix(rnorm(120*24),120,dimnames=list(ids,paste0("F",1:24,"_Expr")))
  colnames(x)[1] <- "BRAF_mut.hs"
  x[,1] <- 1*(seq_along(ids) %in% c(1:2,41:54,81:100))
  # Keep a pooled signal for feature 3 so it survives the global screen.
  y <- setNames(6*x[,1]+3*x[,2]+ifelse(tissue=="A",7,-1)*x[,3]+rnorm(120,sd=.15),ids)
  list(u=unit_split(list(drug="fixture",y=y,tissue=tissue),"SKIN"),x=x)
}
test_adapter <- function(f,u,x) {
  s <- screen_split(x[names(u$y),],u$y,x[names(u$test_y),])
  s$tissue <- u$tissue
  d <- training_designs(s,config)$dsen
  p <- d$p
  pf <- penalties(d,"dsen",4)
  stopifnot(identical(colnames(d$eligible),c("A","B")),
            identical(unname(d$eligible["BRAF_mut.hs",]),c(FALSE,TRUE)),
            all(pf[1:p]==1),all(pf[-(1:p)][!as.vector(d$eligible)]==1),
            all(pf[-(1:p)][as.vector(d$eligible)]==4*sqrt(.5)),
            nrow(f$fits$dsen_finite$shared)>0L,any(vapply(f$fits$dsen_finite$deviations,nrow,0L)>0))
  # Compare to a fresh path with explicit all-zero test blocks, including the
  # ineligible slots, then change every deviation coefficient by a large amount.
  b <- f$best$dsen
  path <- fit_path(d,b$alpha,penalties(d,"dsen",b$tau),config$frac[seq_len(b$frac_idx)])
  beta <- as.numeric(path$beta[,b$frac_idx])
  aug <- cbind(s$xt,matrix(0,nrow(s$xt),2L*p))
  pred <- path$a0[b$frac_idx]+as.numeric(aug %*% beta)
  err <- max(replay_error(f,u,x),abs(pred-f$pred[,"dsen_finite"]))
  fake <- f$fits$dsen_finite
  fake$deviations <- lapply(fake$deviations,function(q) { q$coef <- q$coef+1e6; q })
  stopifnot(err<=1e-12,identical(predict_unseen(fake,s$xt),f$pred[,"dsen_finite"]),
            all(beta[-(1:p)][!as.vector(d$eligible)]==0),f$const_pred["train_mean"],
            all(f$pred[,"train_mean"]==mean(u$y)))
  fake$shared <- fake$shared[0,]
  stopifnot(all(predict_unseen(fake,s$xt)==fake$intercept))
  message("PASS zero unseen deviations, forced-zero unit penalties and sparse replay maxerr=",format(err))
}
test_isolation <- function(f,u,x) {
  u$test_y[] <- 100*rev(u$test_y)
  ids <- names(u$test_y)
  x[ids,] <- x[rev(ids),]
  g <- fit_unit(u,x)
  shared <- c("best","decisions","mu","sd","eligible","screen","shared_nonzero")
  stopifnot(identical(f[shared],g[shared]),!identical(f$mse,g$mse),!identical(f$pred,g$pred))
  for (a in config$arms) {
    fields <- setdiff(names(f$fits[[a]]),"pred")
    stopifnot(identical(f$fits[[a]][fields],g$fits[[a]][fields]),
              max(abs(f$pred[rev(ids),a]-g$pred[ids,a]))<=1e-12)
  }
  message("PASS outer-test feature and response scramble isolation")
}
test_rules <- function(f) {
  eq1 <- paired_rule(c(5,0,0,0,0),numeric(5))
  eq05 <- paired_rule(c(10,0,0,0,0),rep(1,5))
  eq0 <- paired_rule(c(0,1,1,1,2),rep(1,5))
  stopifnot(eq1$d_bar==eq1$se_d,eq05$d_bar==.5*eq05$se_d,eq0$d_bar==0,
            identical(unname(eq1$use_dsen),c(FALSE,TRUE,TRUE)),
            identical(unname(eq05$use_dsen),c(FALSE,FALSE,TRUE)),!any(eq0$use_dsen),
            all(paired_rule(rep(2,5),rep(1,5))$use_dsen))
  for (dec in list(eq1,eq05,eq0,paired_rule(rep(1,5),rep(2,5)),paired_rule(rep(1,5),rep(1,5)))) {
    chosen <- select_fits(f$fits$en,f$fits$dsen_finite,dec)
    for (arm in names(config$rules)) {
      source <- if (dec$use_dsen[[arm]]) f$fits$dsen_finite else f$fits$en
      stopifnot(identical(bytes(chosen[[arm]]),bytes(source)),
                identical(bytes(chosen[[arm]]$pred),bytes(source$pred)),
                identical(bytes(chosen[[arm]]$shared),bytes(source$shared)))
    }
  }
  message("PASS strict 1/0.5/0 SE equality, forced fallback and bit-identical EN records")
}
resume_test <- function(u,f,fp) {
  root <- tempfile("crash-",file.path(stage_root,"tmp"))
  path <- unit_path(root,u)
  bind_manifest(root,fp)
  durable("mkdir",dirname(path))
  on.exit(unlink(root,recursive=TRUE),add=TRUE)
  ready <- file.path(root,"writing")
  child <- parallel::mcparallel({
    runtime()
    with_lock(paste0(path,".lock"),publish(path,function(tmp) {
      writeBin(as.raw(1:100),tmp)
      stopifnot(file.create(ready))
      repeat Sys.sleep(.05)
    }))
  },mc.set.seed=FALSE)
  on.exit(if (!is.null(child)) {
    tools::pskill(child$pid,tools::SIGKILL)
    suppressWarnings(parallel::mccollect(child))
  },add=TRUE,after=FALSE)
  deadline <- clock_sec()+20
  while (!file.exists(ready)) {
    if (clock_sec()>deadline || length(parallel::mccollect(child,wait=FALSE))) stop("No writer")
    Sys.sleep(.05)
  }
  stopifnot(!file.exists(path),fails(run_unit(root,u,fp,function() f)))
  tools::pskill(child$pid,tools::SIGKILL)
  suppressWarnings(parallel::mccollect(child))
  child <- NULL
  stopifnot(!file.exists(path),run_unit(root,u,fp,function() f),
            run_unit(root,u,fp,function() stop("unexpected refit")),identical(read_unit(root,u,fp),f))
  changed <- fp
  changed$schema <- "changed"
  stopifnot(fails(read_unit(root,u,changed)),fails(bind_manifest(root,changed)))
  bad <- readRDS(path)
  bad$fit$pred[1,1] <- 123
  atomic_rds(bad,path)
  stopifnot(fails(read_unit(root,u,fp)))
  message("PASS SIGKILL, exclusive lock, atomic resume, fingerprint and MD5 rejection")
}
test_reports <- function(units,f) {
  # Exercise the full report dimensions with a disposable in-memory fixture.
  # No production fits, predictions or checkpoints are read or written.
  n <- nrow(units)
  h <- holdout_row(units[1,,drop=FALSE],f)[rep(1L,n),]
  for (k in intersect(names(h),names(units))) h[[k]] <- units[[k]]
  h$n_train <- units$n-units$n_test
  h$base_compound <- base_compound(h$drug)
  i <- seq_len(n)
  h$mse_en <- 1+i%%7L
  h$mse_dsen_finite <- h$mse_en+(i%%3L-1)/4
  h$const_pred_en <- i%%5L==0
  h$const_pred_finite <- i%%3L==0
  h$gain_pct_finite <- gain_pct(h$mse_en,h$mse_dsen_finite)
  h$gain_pct_train_mean <- gain_pct(h$mse_en,h$mse_train_mean)
  for (a in names(config$rules)) {
    take <- i%%2L==0
    h[[paste0("use_",a)]] <- take
    h[[paste0("mse_",a)]] <- ifelse(take,h$mse_dsen_finite,h$mse_en)
    h[[paste0("const_pred_",a)]] <- ifelse(take,h$const_pred_finite,h$const_pred_en)
    h[[paste0("gain_pct_",a)]] <- gain_pct(h$mse_en,h[[paste0("mse_",a)]])
  }
  t <- build_reports(h)
  validate_reports(t,units)
  d <- t$per_drug
  s <- t$summary
  primary <- s[s$primary_inference,]
  stopifnot(nrow(d)==224L,sum(d$canonical)==211L,sum(d$in_e5_1622)==217L,
            nrow(t$mapk_skin)==12L,nrow(primary)==1L,primary$n_pairs==224L,
            primary$wins==sum(d$mse_dsen<d$mse_en),primary$ties==sum(d$mse_dsen==d$mse_en),
            primary$losses==sum(d$mse_dsen>d$mse_en),
            primary$wilcoxon_p==wilcox.test(d$mse_en-d$mse_dsen,exact=FALSE)$p.value)
  for (j in seq_len(nrow(d))) {
    z <- h[h$drug==d$drug[j],]
    stopifnot(d$mse_en[j]==mean(z$mse_en),d$mse_dsen[j]==mean(z$mse_dsen),
              abs(d$gain_pct_dsen[j]-100*(mean(z$mse_en)-mean(z$mse_dsen))/mean(z$mse_en))<1e-12)
  }
  stopifnot(paired_stats(c(1,1,1),c(1,1+.Machine$double.eps,1-.Machine$double.eps))$ties==1L,
            paired_stats(1,1)$wilcoxon_p==1,is.na(paired_stats(1,1)$non_tied_win_rate))
  old <- e5_csv("e5_per_drug.csv")
  legacy <- paired_stats(old$mean_mse_en,old$mean_mse_dsen_shared)
  stopifnot(legacy$wins==126L,round(legacy$wilcoxon_p,2)==.34,round(legacy$mean_gain_pct,4)==.2383)
  out <- tempfile("report-test-",tmpdir=tempdir())
  dir.create(out)
  on.exit(unlink(out,recursive=TRUE),add=TRUE)
  write_reports(t,out)
  stopifnot(length(list.files(out,pattern="^lto_.*\\.csv$"))==5L)
  message("PASS production-sized report fixture, exact ties, drug weighting and E5 Wilcoxon replay")
}
run_tests <- function(study,fp) {
  test_cli()
  test_splits(study)
  test_mask()
  data <- fixture()
  f <- fit_unit(data$u,data$x)
  check_fit(f,data$u,config)
  test_adapter(f,data$u,data$x)
  test_isolation(f,data$u,data$x)
  test_rules(f)
  resume_test(data$u,f,fp)
  test_reports(study$units,f)
}
