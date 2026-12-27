# Port of e4_moa. Isolated environments keep the v1/v2 scripts independent
# without child R processes, downloads or writes to any reference directory.
suppressPackageStartupMessages(library(data.table))
run_biology <- function(study,drugs,out,fp,bfp,nperm) {
  root <- normalizePath(file.path(code_dir,"../../../../.."))
  stopifnot(file.exists(file.path(root,"data/drug_targets_curated.csv")))
  e4_folds <- fold_file
  seed <- 20261013L
  B <- nperm
  single_thread()
  snapshot <- file.path(e8,"e4_moa","genesets.rds")
  expected <- "e265a9f716f086eea3a2e88be68723a0dab25fbdd93afc4c16ccd671036438e4"
  versions <- fread(file.path(dirname(snapshot),"msigdb_versions.csv"))
  stopifnot(identical(digest::digest(snapshot,algo="sha256",file=TRUE),expected),
            nrow(versions)==4L,all(versions$db_version=="2026.1.Hs"))
  safe_mean <- function(x) if(any(is.finite(x))) mean(x[is.finite(x)]) else NA_real_
  incidence <- function(sets,universe) {
    i <- match(unlist(sets,use.names=FALSE),universe)
    j <- rep(seq_along(sets),lengths(sets))
    ok <- !is.na(i)
    sparseMatrix(i=i[ok],j=j[ok],x=rep(1,sum(ok)),dims=c(length(universe),length(sets)))
  }
  odds <- function(a,n,b,m) ((a+.5)/(n-a+.5))/((b+.5)/(m-b+.5))
  source("e4/v2_stats.R",local=TRUE)
  perm_p <- v2_perm_p
  run_e4_script <- function(script,dir=dest) {
    single_thread()
    out4 <- dir
    out6 <- file.path(dir,"coverage")
    put <- function(x,name,out=out4) {
      # Undefined fractions, including comparisons with empty sets, are missing.
      for(j in names(x)) if(is.double(x[[j]]) && any(is.nan(x[[j]]))) set(x,which(is.nan(x[[j]])),j,NA_real_)
      fwrite(x,file.path(out,name),na="NA",nThread=1L)
    }
    sys.source(file.path(code_dir,"e4",paste0(script,".R")),envir=new.env(parent=environment()))
  }
  if(identical(drugs,smoke_drugs)) {
    primary <- load_boot(out,bfp)
    finite <- load_boot(out,bfp,TRUE)
    for(key in drugs) {
      a <- primary[[key]]
      f <- finite[[key]]
      stopifnot(identical(a$en_bootstrap,f$en_bootstrap),
                identical(a$dsen_bootstrap,if(a$use_dsen) f$dsen_bootstrap else a$en_bootstrap))
      for(arm in list(a$en_bootstrap,a$dsen_bootstrap,f$dsen_bootstrap)) {
        stopifnot(identical(rownames(arm$mean_coefs),colnames(study$x)),
                  identical(colnames(arm$mean_coefs),c("Shared",arm$tissues)),
                  all(arm$cnt>=0 & arm$cnt<=bfp$B),all(arm$tissue_cnt>=0 & arm$tissue_cnt<=bfp$B),
                  all(is.finite(arm$A_tissue)),all(is.finite(arm$C_tissue)),
                  arm$n_success==bfp$B,arm$nboot==bfp$B)
      }
    }
    rm(primary,finite,a,f,arm)
    message("PASS paired archive identities and complete feature order")
  }
  for(secondary in c(FALSE,TRUE)) {
    dest <- file.path(out,if(secondary) "e4_finite" else "e4_primary")
    e4_boot <- boot_file(out,secondary)
    durable("mkdir",file.path(dest,"coverage"))
    message("E4 ",basename(dest)," using ",B," permutations")
    stopifnot(file.copy(snapshot,dest,overwrite=TRUE))
    fwrite(versions,file.path(dest,"msigdb_versions.csv"))
    run_e4_script("01_extract")
    gc()
    run_e4_script("03_moa")
    run_e4_script("v2_prepare")
    manifest <- fread(file.path(dest,"scenario_manifest.csv"))
    for (dir in manifest$directory[-1L]) run_e4_script("03_moa",dir)
    for (name in c("04_tissue","v2_tissue","v2_level_shift","v2_collect","07_validate",
                   "test_v2_tissue","v2_validate","v2_figures")) {
      message(basename(dest)," / ",name)
      run_e4_script(name)
      gc()
    }
    writeLines(c("PASS",paste("Permutations",B),paste("Pinned gene sets",expected),
                 paste("Bootstrap",e4_boot),capture.output(sessionInfo())),file.path(dest,"v2_run.txt"))
  }
}
