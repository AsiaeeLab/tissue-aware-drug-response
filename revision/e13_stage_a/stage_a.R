# Sole R entry point. stage_a.sh sets the process environment before R starts.
code_dir <- normalizePath(".")
tmpdir <- file.path(Sys.getenv("DSEN_STAGE_A_DIR", unset = "../../results/revision/e13_stage_a"), "tmp")
single_thread <- function() {
  Sys.setenv(OMP_NUM_THREADS="1", MKL_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
             VECLIB_MAXIMUM_THREADS="1", NUMEXPR_NUM_THREADS="1", LC_ALL="en_US.UTF-8",
             TMPDIR=tmpdir)
  options(mc.cores=1L)
  data.table::setDTthreads(1L)
}
stopifnot(startsWith(tempdir(),paste0(tmpdir,"/")),Sys.getenv("LC_ALL")=="en_US.UTF-8")
single_thread()
for (f in sort(list.files("lib",full.names=TRUE))) source(f)
for (f in c("protocol.R","model.R","checkpoint.R","tuning.R")) source(f)

steps <- c("tuning","bootstrap","biology","figures")
parse_cli <- function(a) {
  usage <- "Use --test | --smoke [--workers N] | --step tuning|bootstrap|biology|figures [--workers N]"
  if (identical(a,"--test")) return(list(mode="tests", workers=1L, steps=character()))
  if (!length(a)) stop(usage)
  smoke <- a[1]=="--smoke"
  if (!smoke && !(length(a)>=2 && a[1]=="--step" && a[2] %in% steps)) stop(usage)
  which_steps <- if (smoke) steps else a[2]
  a <- a[-seq_len(if(smoke) 1L else 2L)]
  if (length(a) && !(length(a)==2L && a[1]=="--workers" && grepl("^[1-9][0-9]*$",a[2]))) stop(usage)
  workers <- if (length(a)) as.integer(a[2]) else 1L
  stopifnot(workers <= if (smoke) 2L else 24L)
  list(mode=if(smoke) "smoke" else "production",workers=workers,steps=which_steps)
}
run_workers <- function(step,study,drugs,out,fp,workers,action) {
  durable("mkdir",file.path(out,"checkpoints",step))
  work <- function(drug) {
    single_thread()
    tryCatch({
      dd <- study$meta[[drug]]
      dd$x <- study$x[names(dd$y),,drop=FALSE]
      action(dd,out,fp)
    },error=function(e) {
      msg <- paste(drug,step,conditionMessage(e))
      message(msg)
      msg
    })
  }
  r <- parallel::mclapply(drugs,work,mc.cores=workers,mc.preschedule=FALSE,mc.set.seed=FALSE)
  failed <- !vapply(r,identical,logical(1),TRUE)
  if (any(failed)) stop("Failed ",step," for ",paste(drugs[failed],collapse=", "))
}
run_stage_a <- function(opts) {
  start <- clock_sec()
  small <- opts$mode != "production"
  out <- if (small) file.path(bulk,opts$mode) else bulk
  fs <- load_inventory()
  drugs <- if(small) smoke_drugs else names(fs)
  fp <- fingerprint(drugs)
  bind_manifest(out,fp)
  study <- load_study(fs)
  stopifnot(identical(dim(study$x),c(442L,86546L)),study$n_mut==44039L)
  gc()
  message("Verified 224 cohorts, 442 lines, 8 tissues, 44039 binary mutations. Mode ",opts$mode,
          ", workers ",opts$workers,", drugs ",length(drugs))
  if (opts$mode=="tests") {
    source("bootstrap.R")
    source("tests.R")
    return(run_tests(study,out,fp))
  }
  B <- if(small) 10L else 200L
  nperm <- if(small) 100L else 1000L
  times <- c(setup=clock_sec()-start)
  for (step in opts$steps) {
    t0 <- clock_sec()
    message(format(Sys.time())," START ",step)
    if(step=="tuning") {
      run_workers(step,study,drugs,out,fp,opts$workers,run_tuning)
      collect_tuning(study,drugs,out,fp)
    } else {
      source("bootstrap.R")
      bfp <- bootstrap_manifest(out,fp,B)
      if(step=="bootstrap") {
        run_workers(step,study,drugs,out,fp,opts$workers,
                    function(dd,out,fp) run_bootstrap(dd,out,fp,bfp))
        collect_bootstrap(study,drugs,out,fp,bfp)
      } else if(step=="biology") {
        source("e4/run.R")
        run_biology(study,drugs,out,fp,bfp,nperm)
      } else {
        source("downstream/run.R")
        run_downstream(study,drugs,out,fp,bfp)
      }
    }
    times[step] <- clock_sec()-t0
    message(format(Sys.time())," PASS ",step," elapsed seconds ",round(times[step],3))
    gc()
  }
  times["total"] <- clock_sec()-start
  print(times)
  atomic_csv(data.frame(stage=names(times),seconds=unname(times),workers=opts$workers),
             file.path(out,paste0("timings_",if(small) "smoke" else opts$steps,".csv")))
  message("PASS ",opts$mode)
}
run_stage_a(parse_cli(commandArgs(TRUE)))
