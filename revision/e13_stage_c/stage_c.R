# The launcher establishes affinity, locale, the library and scratch space before R starts.
code_dir <- normalizePath(".")
stage_root <- Sys.getenv("DSEN_STAGE_C_DIR", unset = "../../results/revision/e13_stage_c")
args <- commandArgs(TRUE)
pinned <- any(args %in% c("--test","--smoke"))
runtime <- function() {
  Sys.setenv(OMP_NUM_THREADS="1", MKL_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
             VECLIB_MAXIMUM_THREADS="1", NUMEXPR_NUM_THREADS="1", LC_ALL="en_US.UTF-8",
             TMPDIR=file.path(stage_root,"tmp"))
  options(mc.cores=1L)
  if ("data.table" %in% loadedNamespaces()) data.table::setDTthreads(1L)
  cpus <- sub("^Cpus_allowed_list:[[:space:]]*", "",
              grep("^Cpus_allowed_list:", readLines("/proc/self/status"), value=TRUE))
  if (pinned && !identical(cpus,"24-25")) stop("Expected CPU affinity 24-25, got ",cpus)
  invisible(cpus)
}
stopifnot(startsWith(tempdir(),paste0(stage_root,"/tmp/")),
          Sys.getenv("LC_ALL")=="en_US.UTF-8")
runtime()
parse_cli <- function(a, slots=Sys.getenv("SLOT_CORES")) {
  usage <- "Use --test | --smoke [--workers N | --report-only] | --all [--workers N] | [--all] --report-only"
  if (identical(a,"--test")) return(list(mode="test",workers=1L,report=FALSE))
  if (identical(a,"--report-only")) a <- c("--all",a)
  if (!length(a) || !a[1] %in% c("--smoke","--all")) stop(usage)
  mode <- if (a[1]=="--smoke") "smoke" else "production"
  a <- a[-1]
  report <- identical(a,"--report-only")
  if (report) a <- character()
  if (length(a) && !(length(a)==2L && a[1]=="--workers" && grepl("^[1-9][0-9]?$",a[2]))) stop(usage)
  n <- if (length(a)) as.integer(a[2]) else 1L
  if (n>24L || (mode=="smoke" && n>2L)) stop("Worker limit exceeded")
  if (n>2L && !identical(slots,as.character(n))) stop("SLOT_CORES must equal --workers")
  list(mode=mode,workers=n,report=report)
}
opts <- parse_cli(args)
for (f in sort(list.files("lib",full.names=TRUE))) source(f)
for (f in c("protocol.R","model.R","inventory.R","fit.R","checkpoint.R")) source(f)
runtime()

main <- function(opts) {
  start <- clock_sec()
  fp <- stage_fingerprint(opts$mode)
  study <- stage_study()
  gc(FALSE)
  if (opts$mode=="test") {
    source("report.R")
    source("tests.R")
    run_tests(study,fp)
  } else {
    smoke <- opts$mode=="smoke"
    out <- if (smoke) file.path(stage_root,"smoke") else stage_root
    units <- study$units
    if (smoke) units <- units[units$drug %in% smoke_drugs,,drop=FALSE]
    stopifnot(nrow(units)==if (smoke) 10L else 1643L)
    if (!opts$report) {
      bind_manifest(out,fp)
      run_workers(units,study,out,fp,opts$workers)
    }
    stopifnot(identical(readRDS(file.path(out,"fingerprint.rds")),fp))
    source("report.R")
    with_lock(file.path(out,"reports.lock"), collect_reports(units,study,out,fp), timeout=Inf)
  }
  message(sprintf("PASS Stage C %s%s in %.2f s",opts$mode,
                  if (opts$report) " report-only" else "",clock_sec()-start))
}
main(opts)
