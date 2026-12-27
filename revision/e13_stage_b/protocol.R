protocol <- list(
  arms=c("dsen", "en", "en_ti", "rf", "tglasso", "tmean", "dsen_p05se", "dsen_argmin"),
  families=c("en", "en_ti", "dsen"),
  rules=c(dsen=1, dsen_p05se=.5, dsen_argmin=0),
  rf_trees=500L, rf_seed=2000L, rf_nodes=c(5L,10L),
  alpha=c(.05,.10,.15,.20,.30,.40,.50,.60,.70,.80,.90,1),
  tau=c(1, sqrt(2), 2, 2*sqrt(2), 4), frac=exp(seq(0, log(.01), length.out=100L)),
  inner_seed=1000L, k=5L, minority=.05, local_min=3L,
  var_thresh=.01, cor_thresh=.1, intercept=TRUE, standardize=FALSE
)
# The broad E11 prefix also matches the gene MUT in two continuous modalities.
mutation_flag <- function(nm) {
  grepl("_mut(\\.|$)|^mut_", nm, ignore.case=TRUE) &
    !grepl("^MUT_(Expr|CN)$", nm, ignore.case=TRUE)
}
check_binary <- function(x) {
  if (!is.numeric(x) || any(x != 0 & x != 1, na.rm=TRUE))
    stop("Expected mutation measurements in {0, 1, NA}")
}
audit_mutations <- function(x) {
  nm <- colnames(x)
  mut <- mutation_flag(nm)
  stopifnot(identical(mut, grepl("_mut\\.(hsrec|hs|tr|mis)$", nm, ignore.case=TRUE)),
            all(c("MUT_Expr","MUT_CN") %in% nm), sum(mut) == 44039L)
  for (j in which(mut)) {
    tryCatch(check_binary(x[[j]]), error=function(e) stop(nm[j], ": ", conditionMessage(e)))
  }
  sum(mut)
}
clock_sec <- function() unname(proc.time()[["elapsed"]])
drug_key <- function(drug) paste(sprintf("%02x", as.integer(charToRaw(enc2utf8(drug)))), collapse="")
checked_md5 <- function(files) {
  h <- tools::md5sum(files)
  if (anyNA(h)) stop("Unreadable fingerprint input: ", paste(files[is.na(h)], collapse=", "))
  h
}

smoke_drugs <- c("Dabrafenib","Gemcitabine")
methods_primary <- c("dsen","en","en_ti","rf","tglasso","tmean")
all_arms <- c(protocol$arms,"dsen_finite")
e8 <- file.path(dirname(bulk),"e8")
fold_file <- file.path(e8,"fold_assignments_cc.rds")
genesets_file <- file.path(e8,"e4_moa","genesets.rds")
e3 <- normalizePath("../../results/e3")
reference <- file.path(dirname(bulk),"e3b","full","finalized","cohort_summary.csv")
manifest <- "../e3_external/e3b_frozen_e3a.sha256"
rp_file <- normalizePath("../../../../../data/rppa_gene_mapping.csv")
sha256 <- function(path) digest::digest(file=path,algo="sha256")
frozen_inputs <- function() {
  files <- c("drug_crosswalk.csv","cell_crosswalk_ctrp.csv","cell_crosswalk_gcsi.csv",
             "external_overlap_summary.csv","local_cell_identifiers.csv",
             "ctrp_response_harmonized.csv.gz","gcsi_response_harmonized.csv.gz")
  lines <- readLines(manifest)
  names_in_manifest <- sub("^[0-9a-f]{64}  doc/bioinformatics/revision/results/e3/", "", lines)
  stopifnot(length(lines)==7L, setequal(files,names_in_manifest))
  actual <- setNames(vapply(file.path(e3,files),sha256,"",USE.NAMES=FALSE),files)
  if (!identical(unname(actual[names_in_manifest]),substr(lines,1,64)))
    stop("Frozen E3a SHA-256 mismatch")
  stopifnot(sha256(genesets_file)=="e265a9f716f086eea3a2e88be68723a0dab25fbdd93afc4c16ccd671036438e4")
  actual
}
fingerprint <- function(mode) {
  clones <- c(list.files("lib",full.names=TRUE),"durable.py","model.R","comparators.R")
  code <- c(clones,"stage_b.sh","stage_b.R","protocol.R","cohort.R","checkpoint.R","fit.R")
  h <- checked_md5(code)
  stopifnot(length(clones)==7L,
            identical(unname(h[clones]),unname(checked_md5(file.path("../e13_main",clones)))))
  main <- readRDS(file.path(dirname(bulk),"e13_main","fingerprint.rds"))
  inputs <- checked_md5(c(file.path(paths$clean,c("Sanger.Rdata","ccle.Rda")),fold_file))
  stopifnot(identical(main$config,protocol),identical(main$input_md5,inputs))
  list(schema="E13B-1",mode=mode,code=h,inputs=inputs,e3_sha256=frozen_inputs(),
       reference=checked_md5(c(reference,manifest,genesets_file,rp_file)),
       config=protocol,seed=42L,smoke_drugs=smoke_drugs,
       R=R.version.string,packages=vapply(c("glmnet","Matrix","caret","ranger","digest",
         "data.table","filelock","R.utils","rjson"),function(p) as.character(packageVersion(p)),""),
       rng=RNGkind(),collate=Sys.getlocale("LC_COLLATE"),blas=unname(extSoftVersion()["BLAS"]))
}
