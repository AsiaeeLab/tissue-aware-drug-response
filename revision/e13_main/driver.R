attempt <- function(kind, action) {
  durable("mkdir", file.path(bulk, "logs"))
  stamp <- format(Sys.time(), "%Y%m%dT%H%M%OS6")
  log <- tempfile(paste0(kind, "-", stamp, "-", Sys.getpid(), "-"), file.path(bulk, "logs"), ".log")
  message("Attempt log: ", log)
  log_line(log, "START", kind, paste(commandArgs(TRUE), collapse=" "))
  tryCatch(withCallingHandlers({
    action(log)
    log_line(log, "DONE", kind)
  }, warning=function(w) log_line(log, "WARNING", conditionMessage(w))),
  error=function(e) {
    log_line(log, "FAILED", conditionMessage(e))
    stop(e)
  })
}
worker_count <- function(args, n) {
  if (!length(args)) return(1L)
  if (length(args) != 2L || args[1] != "--workers" || !grepl("^[1-9][0-9]*$", args[2]))
    stop("Expected --workers N")
  workers <- as.integer(args[2])
  stopifnot(workers <= min(n, 24L))
  if (workers > 2L && !identical(Sys.getenv("SLOT_CORES"), as.character(workers)))
    stop("Launch with slot --cores equal to --workers")
  workers
}
run_experiment <- function(kind, args) {
  smoke <- identical(kind, "smoke")
  if (!smoke) {
    if (sum(args == "--all") != 1L) stop("Full run requires --all")
    args <- args[args != "--all"]
  }
  report_only <- "--report-only" %in% args
  args <- args[args != "--report-only"]
  fs <- load_inventory()
  drugs <- if (smoke) smoke_drugs else names(fs)
  workers <- worker_count(args, length(drugs))
  attempt(kind, function(log) {
    start <- clock_sec()
    fp <- fingerprint(fs)
    study <- load_study(fs)
    bind_manifest(bulk, fp)
    gc(verbose=FALSE)
    log_line(log, "Validated", length(fs), "E8 cohorts and their inner folds. Workers", workers)
    prefix <- if (smoke) "smoke" else "e13"
    if (report_only) return(collect_reports(study, drugs, bulk, fp, prefix))
    work <- function(drug) {
      single_thread()
      tryCatch({
        log_line(log, "START drug", drug)
        dd <- study$meta[[drug]]
        dd$x <- study$x[names(dd$y),, drop=FALSE]
        run_drug(dd, bulk, fp, log)
        log_line(log, "DONE drug", drug)
        TRUE
      }, error=function(e) {
        log_line(log, "FAILED drug", drug, conditionMessage(e))
        conditionMessage(e)
      })
    }
    status <- parallel::mclapply(drugs, work, mc.cores=workers, mc.preschedule=FALSE, mc.set.seed=FALSE)
    failed <- !vapply(status, identical, logical(1), TRUE)
    if (any(failed)) stop("Failed workers: ", paste(drugs[failed], unlist(status[failed]), collapse=", "),
                          ". See ", log)
    collect_reports(study, drugs, bulk, fp, prefix)
    log_line(log, "Elapsed seconds", clock_sec()-start, "parent peak KiB", peak_rss_kib())
  })
}
