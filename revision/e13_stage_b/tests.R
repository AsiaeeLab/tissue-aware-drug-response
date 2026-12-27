source("summary.R")
fails <- function(expr) inherits(try(force(expr),silent=TRUE),"try-error")
check_inventory <- function(study) {
  stopifnot(nrow(study$x)==880L,sum(mutation_flag(colnames(study$x)))==44039L,
            !any(mutation_flag(c("MUT_Expr","MUT_CN"))),length(study$units)==162L)
  compare_cohorts(copy(study$counts))
  old <- fread(file.path(dirname(dirname(reference)),"cohorts.csv.gz"))
  for (u in study$units) {
    key <- if (u$direction=="forward") "GDSC" else "CTRP"
    ref <- old[drug==u$drug & direction==key]
    stopifnot(identical(ref$cell_line,names(u$y)),identical(ref$tissue,as.character(u$tissue)),
              identical(ref$fold,u$foldid),max(abs(ref$y-u$y))<1e-12)
  }
  local <- data.frame(ccle_name=c("A","B","C","D"),RRID=c("R1","R1","R2",NA))
  stopifnot(identical(identity_group(local$ccle_name,local$RRID,c("A","D"),local),
                      c("shared","shared_rrid_alias","independent","shared")),
            identity_group("A","R1","C",local)=="independent",
            identity_group("E",NA_character_,"D",local)=="independent")
  message("PASS historical counts, all 162 ordered training cohorts and folds, RRID alias exclusion")
}
fixture <- function() {
  set.seed(187L)
  ids <- sprintf("id%03d",1:108)
  x <- matrix(rnorm(length(ids)*30),length(ids),dimnames=list(ids,paste0("F",1:30,"_Expr")))
  colnames(x)[1:2] <- c("BRAF_mut.hs","TP53_mut.mis")
  x[,1:2] <- 1*(x[,1:2]>0)
  tr <- 1:90
  t <- rep(c("SKIN","LUNG","BRAIN"),30L)
  x[tr[t=="LUNG"],1] <- 0
  y <- setNames(2*x[tr,1]+x[tr,2]+x[tr,3]+2*(t=="LUNG")*x[tr,4]+(t=="BRAIN")+
                  rnorm(90,sd=.15),ids[tr])
  v <- data.frame(dataset="ctrp",cell_line=ids[-tr],rrid=NA_character_,
                  tissue=rep(c("SKIN","KIDNEY","LUNG","BRAIN","KIDNEY","SKIN"),3),
                  y=rnorm(18),drug="fixture",direction="GDSC_to_external",
                  overlap="independent",partition="independent")
  v$tissue_scope <- ifelse(v$tissue=="KIDNEY","unseen","seen")
  u <- list(drug="fixture",direction="forward",y=y,tissue=t,foldid=stratify(t),validation=v)
  list(u=u,x=x)
}
adapter_test <- function(u,x,f) {
  v <- u$validation
  lev <- unique(u$tissue)
  xt <- x[v$cell_line,,drop=FALSE]
  rownames(xt) <- test_ids(v)
  s <- screen_split(x[names(u$y),],u$y,xt)
  s$tissue <- u$tissue
  s$tissuet <- v$tissue
  seen <- which(v$tissue %in% lev)
  stopifnot(any(!f$eligible),nrow(f$fits$dsen_finite$shared)>0,
            any(vapply(f$fits$dsen_finite$deviations,nrow,0L)>0),
            all(onehot(v$tissue[-seen],lev)==0))
  s$yt <- setNames(v$y,rownames(xt))
  anchor <- training_designs(s,protocol)
  # Replay the original unmodified E13 design for seen rows.
  z <- s
  z$tissuet <- s$tissuet[seen]
  z$xt <- s$xt[seen,,drop=FALSE]
  z$yt <- s$yt[seen]
  original <- make_designs(z)
  errors <- numeric()
  for (family in protocol$families) {
    stopifnot(identical(anchor[[family]]$x,original[[family]]$x),
              identical(anchor[[family]]$score,original[[family]]$score))
    a <- refit(original[[family]],family,f$best[[family]],protocol)
    beta <- setNames(numeric(ncol(s$x)),colnames(s$x))
    beta[a$shared$feature] <- a$shared$coef
    pred <- a$intercept + as.numeric(s$xt %*% beta)
    pred[seen] <- a$pred
    arm <- if (family=="dsen") "dsen_finite" else family
    errors <- c(errors,max(abs(f$pred[,arm]-pred)))
  }
  for (tis in lev) {
    i <- which(v$tissue==tis)
    a <- f$fits$tglasso$by_tissue[[tis]]
    errors <- c(errors,abs(f$pred[i,"tglasso"]-a$intercept-block_prediction(s$xt[i,,drop=FALSE],a$coefficients)))
  }
  # Independently refit only the selected forest to replay zero-indicator rows.
  rf <- f$fits$rf
  forest <- ranger::ranger(x=as.data.frame(cbind(s$x,onehot(u$tissue,lev))),y=as.numeric(u$y),
    seed=2001L,num.trees=500L,mtry=rf$mtry,min.node.size=rf$min.node.size,num.threads=1L)
  ind <- matrix(0,nrow(s$xt),length(lev),dimnames=list(NULL,colnames(onehot(lev,lev))))
  ind[cbind(seen,match(v$tissue[seen],lev))] <- 1
  pr <- predict(forest,data=as.data.frame(cbind(s$xt,ind)),num.threads=1L)$predictions
  errors <- c(errors,abs(f$pred[,"rf"]-pr))
  stopifnot(all(is.na(f$pred[-seen,"tglasso"])),all(f$pred[-seen,"tmean"]==mean(u$y)),max(errors)<=1e-12)
  message("PASS adapter replay maxerr=",format(max(errors),digits=4))
}
scramble_test <- function(u,x,f) {
  u$validation$y <- rev(u$validation$y)*100
  ids <- u$validation$cell_line
  x[ids,] <- x[rev(ids),]
  b <- fit_unit(u,x,protocol,function(...) NULL)
  for (a in all_arms) {
    stopifnot(identical(within(f$fits[[a]],rm(pred)),within(b$fits[[a]],rm(pred))))
  }
  fields <- c("best","decisions","mu","sd","eligible","mutations_dropped")
  stopifnot(identical(f[fields],b[fields]),!identical(f$pred,b$pred))
  message("PASS outer outcome and feature scramble isolation")
}
resume_test <- function(u,f,fp) {
  root <- tempfile("crash-",file.path(bulk,"tmp"))
  path <- unit_path(root,u)
  bind_manifest(root,fp)
  durable("mkdir",dirname(path))
  on.exit(unlink(root,recursive=TRUE),add=TRUE)
  ready <- file.path(root,"writing")
  child <- parallel::mcparallel({
    single_thread()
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
edge_tests <- function() {
  stopifnot(fails(parse_cli(c("--smoke","--workers","3"))),
            fails(parse_cli(c("--step","fit","--workers","25"))))
  a <- paired_rule(c(5,0,0,0,0),numeric(5))
  dummy <- list(en=list(pred=1),dsen=list(pred=2))
  selected <- select_rules(dummy,a)
  stopifnot(a$d_bar==a$se_d,identical(unname(a$use_dsen),c(FALSE,TRUE,TRUE)),
            identical(selected$dsen,dummy$en),identical(selected$dsen_finite,dummy$dsen),
            !any(paired_rule(rep(1,5),rep(1,5))$use_dsen))
  stopifnot(is.na(e3b_correlation(rep(2,12),1:12)),
            e3b_correlation(rep(2,12),1:12,zero=TRUE)==0,
            is.na(e3b_correlation(1:12,rep(2,12),zero=TRUE)),
            is.na(e3b_correlation(1:2,1:2,zero=TRUE)),
            is.na(e3b_correlation(rep(1,9),1:9,minimum=10L,zero=TRUE)))
  set.seed(42)
  p <- e3b_permutation(diag(2),1000L)
  stopifnot(p$summary$observed_mean==1,abs(p$summary$null_mean-.5)<.06,
            all(p$draws$null_mean %in% 0:1),p$summary$p==(1+sum(p$draws$null_mean==1))/1001,
            is.na(e3b_permutation(matrix(1,1,1),10L)$summary$p),
            is.na(e3b_permutation(matrix(NA_real_,2,2),10L)$summary$p))
  message("PASS strict paired boundary and tie fallback, constant policies, two-compound permutation null")
}
run_tests <- function(study,fp) {
  check_inventory(study)
  edge_tests()
  fixture <- fixture()
  u <- fixture$u
  x <- fixture$x
  f <- fit_unit(u,x,protocol,function(...) NULL)
  check_fit(f,u,protocol)
  adapter_test(u,x,f)
  scramble_test(u,x,f)
  resume_test(u,f,fp)
  source("signatures.R")
  signature_test(colnames(study$x))
  report_test(u,f,colnames(study$x))
  historical_metrics_test(study)
}
signature_test <- function(features) {
  # Reconstruct two historical EN comparisons from their nonzero coefficients
  # with the pinned E8 pathways, independently of the Stage B fits.
  old <- dirname(dirname(reference))
  sel <- fread(file.path(old,"selected_features.csv.gz"))[drug %in% smoke_drugs & method=="en"]
  want <- fread(file.path(old,"signature_reproducibility.csv"))[drug %in% smoke_drugs & method=="en"]
  idx <- pathway_index(features)
  blocks <- function(way) setNames(lapply(smoke_drugs,function(dr) {
    b <- sel[direction==way & drug==dr,.(feature,coef=coefficient)]
    list(en=list(EN=b))
  }),smoke_drugs)
  tab <- block_comparisons(blocks("GDSC"),blocks("CTRP"),"en","EN",idx)$rows
  fields <- c("jaccard","gene_sign_concordance","feature_sign_concordance",
              "hallmark_profile_rho","reactome_profile_rho")
  err <- max(abs(as.matrix(tab[,..fields])-as.matrix(want[match(tab$drug,drug),..fields])))
  stopifnot(err<1e-12,is.na(jaccard(character(),character())),jaccard("A",character())==0)
  amb <- signature(data.frame(feature=c("BRAF_Expr","BRAF_mut.hs","TP53_mut.mis"),
                              coef=c(-1,1,1)),idx)
  stopifnot(is.na(amb$sign["BRAF"]),amb$sign["TP53"]==1)
  message("PASS historical gene, sign and MSigDB profile replay maxerr=",format(err,digits=4))
}
report_test <- function(u,f,features) {
  # A two-compound fixture exercises sparse strata, all three directions,
  # both constant conventions and an exact EN fallback with empty deviations.
  parts <- list()
  for (way in c("forward","reverse")) for (dr in c("drug1","drug2")) {
    v <- u
    v$direction <- way
    v$drug <- v$validation$drug <- dr
    fit <- f
    if (dr=="drug2") fit$fits$dsen <- fit$fits$en
    part <- report_unit(v,fit)
    if (way=="forward") {
      part$rows <- rbind(part$rows,copy(part$rows)[,dataset:="gcsi"])
    } else {
      part$rows[,`:=`(dataset="gdsc",direction="CTRP_to_GDSC")]
    }
    parts[[length(parts)+1L]] <- part
  }
  rows <- rbindlist(lapply(parts,"[[","rows"))
  pred <- prediction_reports(rows,rbindlist(lapply(parts,"[[","inventory")))
  sig <- signature_reports(parts,features,100L)
  files <- c(pred,sig,list(cohort_summary=cohort_summary(rows),
                           selection_diagnostics=rbindlist(lapply(parts,"[[","diagnostics"))))
  validate_reports(files,"smoke")
  path <- tempfile(fileext=".csv")
  on.exit(unlink(path),add=TRUE)
  for (tab in files) write_report(tab,path)
  stopifnot(all(pred$per_drug_predictions[stratum=="shared_unseen",n]==0L),
            all(is.na(pred$per_drug_predictions[method=="tmean" & constant_correlation=="drop_na" &
                                                 tissue_scope=="unseen",spearman])))
  message("PASS summary fixture, both scoring policies, all report schemas and CSV round trips")
}

historical_metrics_test <- function(study) {
  old <- dirname(dirname(reference))
  p <- fread(file.path(old,"predictions.csv.gz"),na.strings=c("","NA"))
  p[,partition:=ifelse(overlap=="independent","independent","shared")]
  rows <- rbindlist(lapply(study$units,"[[","validation"),use.names=TRUE)
  ref_rows <- p[method=="en"]
  keys <- c("drug","direction","dataset","cell_line")
  setorderv(ref_rows,keys)
  setorderv(rows,keys)
  for (nm in setdiff(names(rows),"y")) stopifnot(identical(ref_rows[[nm]],rows[[nm]]))
  stopifnot(max(abs(ref_rows$y-rows$y))<1e-12)
  # Replay paired tests over saved E3b metrics only (no Stage B production fits).
  inventory <- fread(file.path(old,"signature_inventory.csv"))
  for (policy in c("constant_zero","drop_na")) {
    folder <- file.path(old,"finalized",policy)
    historical <- fread(file.path(folder,"per_drug_metrics.csv"))
    want <- historical[drug %in% smoke_drugs]
    got <- e3b_metric_tables(p[drug %in% smoke_drugs],inventory,zero=policy=="constant_zero")$per_drug_metrics
    keys <- c("drug","direction","dataset","partition","tissue_scope","method")
    setorderv(want,keys)
    setorderv(got,keys)
    stopifnot(isTRUE(all.equal(as.data.frame(got),as.data.frame(want[,names(got),with=FALSE]),
                               tolerance=1e-12,check.attributes=FALSE)))
    want <- fread(file.path(folder,"paired_wilcoxon.csv"))
    got <- e3b_paired_tests(historical)
    keys <- c("direction","dataset","partition","tissue_scope","metric","comparison","unit")
    setorderv(want,keys)
    setorderv(got,keys)
    stopifnot(isTRUE(all.equal(as.data.frame(got),as.data.frame(want[,names(got),with=FALSE]),
                               tolerance=1e-12,check.attributes=FALSE)))
  }
  message("PASS historical validation row identities and AUCs, both E3b metric policies, Wilcoxon and BH")
}
