# Sole entry point. Set the environment before BLAS loads via stage_b.sh.
code_dir <- normalizePath(".")
bulk <- Sys.getenv("DSEN_STAGE_B_DIR", unset = "../../results/revision/e13_stage_b")
single_thread <- function() {
  Sys.setenv(OMP_NUM_THREADS="1",MKL_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1",
             VECLIB_MAXIMUM_THREADS="1",NUMEXPR_NUM_THREADS="1",LC_ALL="en_US.UTF-8",
             TMPDIR=file.path(bulk,"tmp"))
  options(mc.cores=1L)
  data.table::setDTthreads(1L)
}
stopifnot(startsWith(tempdir(),paste0(bulk,"/tmp/")),Sys.getenv("LC_ALL")=="en_US.UTF-8",
          nzchar(Sys.getenv("TMPDIR")))
single_thread()
for (f in sort(list.files("lib",full.names=TRUE))) source(f)
suppressPackageStartupMessages(library(data.table))
for (f in c("protocol.R","model.R","comparators.R","cohort.R","fit.R","checkpoint.R")) source(f)

parse_cli <- function(a) {
  usage <- "Use --test | --smoke [--workers N] | --step fit|summarize [--workers N]"
  if (identical(a,"--test")) return(list(mode="tests",workers=1L,steps=character()))
  if (!length(a)) stop(usage)
  smoke <- a[1]=="--smoke"
  if (!smoke && !(length(a)>=2L && a[1]=="--step" && a[2] %in% c("fit","summarize"))) stop(usage)
  steps <- if (smoke) c("fit","summarize") else a[2]
  a <- a[-seq_len(if (smoke) 1L else 2L)]
  if (length(a) && !(length(a)==2L && a[1]=="--workers" && grepl("^[1-9][0-9]?$",a[2]))) stop(usage)
  workers <- if (length(a)) as.integer(a[2]) else 1L
  if (workers>24L || (smoke && workers>2L)) stop("Worker limit exceeded")
  if (workers>2L && Sys.getenv("SLOT_CORES")!=as.character(workers))
    stop("SLOT_CORES must equal --workers")
  list(mode=if (smoke) "smoke" else "production",workers=workers,steps=steps)
}
main <- function(opts) {
  start <- clock_sec()
  fp <- fingerprint(opts$mode)
  study <- load_study()
  gc(FALSE)
  if (opts$mode=="tests") {
    source("tests.R")
    run_tests(study,fp)
    message("PASS Stage B unit tests in ",round(clock_sec()-start,2)," s")
    return(invisible(TRUE))
  }
  smoke <- opts$mode=="smoke"
  out <- if (smoke) file.path(bulk,"smoke") else bulk
  units <- study$units
  if (smoke) units <- Filter(function(u) u$drug %in% smoke_drugs,units)
  stopifnot(length(units)==if (smoke) 4L else 162L)
  if ("fit" %in% opts$steps) {
    bind_manifest(out,fp)
    run_workers(units,study$x,out,fp,opts$workers)
  }
  if ("summarize" %in% opts$steps) {
    stopifnot(identical(readRDS(file.path(out,"fingerprint.rds")),fp))
    source("summary.R")
    source("signatures.R")
    with_lock(file.path(out,"reports.lock"),
              summarize_units(units,colnames(study$x),out,fp,if (smoke) 100L else 1000L))
  }
  message("PASS Stage B ",opts$mode," ",paste(opts$steps,collapse="+")," in ",
          round(clock_sec()-start,2)," s")
}
main(parse_cli(commandArgs(TRUE)))
