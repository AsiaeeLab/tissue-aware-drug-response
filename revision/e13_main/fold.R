# A read-only sampler measures stage RSS without resetting the kernel high-water mark.
# The boundary observations cover very short stages such as tmean.
current_rss <- function() {
  line <- grep("^VmRSS:", readLines("/proc/self/status"), value=TRUE)
  as.numeric(strsplit(trimws(line), "[[:space:]]+")[[1]][2])
}
fit_fold <- function(dd, k, cfg=protocol) {
  start <- clock_sec()
  idx <- split_indices(dd, k)
  stages <- c("screen_design", cfg$arms)
  timing <- setNames(numeric(length(stages)), stages)
  stats <- tempfile("rss-", tmpdir=tempdir())
  cmd <- paste("python3", shQuote(file.path(code_dir, "rss.py")), Sys.getpid(), ">", shQuote(stats))
  sampler <- pipe(cmd, open="w")
  on.exit({
    if (!is.null(sampler)) close(sampler)
    unlink(stats)
  }, add=TRUE)
  mark <- function(name) {
    writeLines(paste(name, current_rss()), sampler)
    flush(sampler)
  }
  timed <- function(name, expr) {
    mark(name)
    t0 <- clock_sec()
    value <- force(expr)
    timing[name] <<- timing[name] + (clock_sec()-t0)
    mark("end")
    value
  }

  tables <- vector("list", cfg$k)
  for (j in seq_len(cfg$k)) {
    designs <- timed("screen_design", {
      s <- screen_rows(dd, idx$train[idx$inner != j], idx$train[idx$inner == j], cfg)
      make_designs(s, cfg)
    })
    for (family in cfg$families)
      tables[[j]][[family]] <- timed(family, loss_table(designs[[family]], family, cfg))
    rm(s, designs)
  }
  best <- setNames(lapply(cfg$families, function(f) timed(f, winner(tables, f, cfg))), cfg$families)
  decisions <- paired_rule(best$en$inner_fold_mse, best$dsen$inner_fold_mse, cfg)

  s <- timed("screen_design", screen_rows(dd, idx$train, idx$test, cfg))
  designs <- timed("screen_design", make_designs(s, cfg))
  eligible <- designs$dsen$eligible
  fits <- setNames(lapply(cfg$families, function(f)
    timed(f, refit(designs[[f]], f, best[[f]], cfg))), cfg$families)
  rm(designs)
  finite <- fits$dsen
  # One candidate refit serves all three paired rules. Store the actual selected
  # coefficients under each output name, including exact EN fallbacks.
  for (arm in names(cfg$rules)) {
    fits[[arm]] <- timed(arm, if (decisions$use_dsen[arm]) finite else fits$en)
  }
  fits$tmean <- timed("tmean", tmean_fit(s))
  fits$rf <- timed("rf", rf_fit(s, k, cfg))
  fits$tglasso <- timed("tglasso", tglasso_fit(dd, idx$train, s, cfg))
  fits <- fits[cfg$arms]
  pred <- vapply(fits, function(a) a$pred, s$yt)
  stopifnot(all(is.finite(pred)), identical(dimnames(pred), list(names(s$yt), cfg$arms)))

  status <- close(sampler)
  sampler <- NULL
  stopifnot(status == 0L)
  rss <- read.table(stats, col.names=c("stage","kib"), stringsAsFactors=FALSE)
  stopifnot(setequal(stages, rss$stage), all(rss$kib > 0))
  list(test_ids=names(s$yt), pred=pred, fold_mse=colMeans((pred-s$yt)^2),
       best=best, decisions=decisions, fits=fits, finite=finite, eligible=eligible,
       mu=s$mu, sd=s$sd, mutations_dropped=s$mutations_dropped,
       timing=c(timing, total=clock_sec()-start),
       stage_peak_rss_kib=setNames(rss$kib, rss$stage)[stages], peak_rss_kib=peak_rss_kib())
}
