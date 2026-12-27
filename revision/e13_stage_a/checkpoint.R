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
checksum <- function(x) digest::digest(x, algo="md5", serializeVersion=2L)
checkpoint <- function(out, step, drug) file.path(out, "checkpoints", step, paste0(drug_key(drug), ".rds"))
identity_record <- function(dd, fingerprint) {
  list(fingerprint=fingerprint, drug=dd$drug, ids=names(dd$y), tissue=dd$tissue,
       y=dd$y, foldid=dd$foldid)
}
commit <- function(path, header, value) {
  x <- list(header=header, value=value)
  x$checksum <- checksum(x)
  atomic_rds(x, path)
}
restore <- function(path, header) {
  x <- readRDS(path)
  if (!identical(x$header, header) || !identical(x$checksum, checksum(x[c("header","value")])))
    stop("Invalid checkpoint identity or checksum: ", path)
  x$value
}
