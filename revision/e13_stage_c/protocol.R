bulk <- Sys.getenv("DSEN_MAIN_DIR", unset = "../../results/revision/e13_main")
e8 <- Sys.getenv("DSEN_LEGACY_DIR", unset = "../../results/revision/legacy")
fold_file <- file.path(e8, "fold_assignments_cc.rds")
e11 <- file.path(dirname(bulk), "e11_std")
e8_arms <- c("en", "en_nostd", "en_ti", "dsen", "dsen_ti", "rf")
e11_arms <- c("en_ti_std", "dsen_std", "dsen_ti_std", "dsen_tstd_std")
bases <- c(e8_arms, e11_arms)
smoke_drugs <- c("Ponatinib", "Dabrafenib", "Masitinib", "AZD6482")
annotation_files <- file.path(e8, "e4_moa", c("feature_gene_map.csv", "drug_annotations.csv"))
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
unit_dir <- function(root, drug) file.path(root, "checkpoints", "cc", drug_key(drug))
unit_path <- function(root, drug, arm) file.path(unit_dir(root, drug), paste0(arm, ".rds"))
baseline_path <- function(drug, arm) {
  stopifnot(length(arm) == 1L, arm %in% bases)
  root <- if (arm %in% e8_arms) file.path(e8, "nested_k5") else e11
  unit_path(root, drug, arm)
}

load_inventory <- function() {
  fs <- readRDS(fold_file)
  stopifnot(length(fs) == 224L, !anyDuplicated(names(fs)),
            identical(names(fs), unname(vapply(fs, "[[", "", "drug"))),
            all(smoke_drugs %in% names(fs)),
            length(unique(unlist(lapply(fs, "[[", "tissue")))) == 8L)
  fs
}
checked_md5 <- function(files) {
  h <- tools::md5sum(files)
  if (anyNA(h)) stop("Unreadable fingerprint input: ", paste(files[is.na(h)], collapse=", "))
  h
}
fingerprint <- function(fs, config=protocol) {
  src <- sort(list.files(code_dir, recursive=TRUE, all.files=TRUE, no..=TRUE,
                         pattern="\\.(R|r|py|sh|c|h|cpp)$"))
  h <- setNames(unname(checked_md5(file.path(code_dir, src))), src)
  libs <- c(grep("^lib/", src, value=TRUE), "durable.py")
  expected <- checked_md5(file.path(dirname(code_dir), "e12_reg", libs))
  stopifnot(length(libs) == 5L, identical(unname(h[libs]), unname(expected)))
  refs <- unlist(lapply(names(fs), function(drug) vapply(bases, function(a) baseline_path(drug, a), "")), use.names=FALSE)
  list(schema=13L, code_md5=h,
       input_md5=checked_md5(c(file.path(paths$clean, c("Sanger.Rdata", "ccle.Rda")), fold_file)),
       annotation_md5=checked_md5(annotation_files), reference_md5=checked_md5(refs), config=config,
       config_md5=digest::digest(config, algo="md5", serializeVersion=2L),
       R=R.version.string, packages=vapply(c("glmnet","caret","Matrix","filelock","ranger","digest","rjson"),
         function(p) as.character(packageVersion(p)), ""),
       rng=RNGkind(), collate=Sys.getlocale("LC_COLLATE"),
       blas=unname(extSoftVersion()["BLAS"]))
}
inner_folds <- function(dd, cfg=protocol) {
  lapply(seq_len(cfg$k), function(k) {
    train <- which(dd$foldid != k)
    set.seed(cfg$inner_seed + k)
    id <- as.integer(caret::createFolds(dd$tissue[train], k=cfg$k, list=FALSE))
    stopifnot(identical(sort(unique(id)), seq_len(cfg$k)))
    setNames(id, names(dd$y)[train])
  })
}
check_reference <- function(z, dd, arm) {
  stopifnot(identical(z$drug, dd$drug), identical(z$cohort, "cc"), identical(z$arm, arm),
            identical(z$status, "complete"), identical(z$cell_line_ids, names(dd$y)),
            identical(z$tissue, dd$tissue), identical(z$y, dd$y),
            identical(z$foldid, dd$foldid), length(z$pred) == length(dd$y), all(is.finite(z$pred)),
            identical(z$fold_mse, vapply(1:5, function(k) {
              test <- dd$foldid == k
              mean((dd$y[test]-z$pred[test])^2)
            }, numeric(1))), identical(z$outer_mse, mean(z$fold_mse)))
  if (arm != "rf") stopifnot(identical(dd$inner_foldid, z$inner_foldid))
}
load_study <- function(fs) {
  d <- new.env(parent=emptyenv())
  load(file.path(paths$clean, "Sanger.Rdata"), envir=d)
  load(file.path(paths$clean, "ccle.Rda"), envir=d)
  stopifnot(is.logical(d$cls), !anyNA(d$cls), identical(names(d$cls), rownames(d$x)),
            !anyDuplicated(rownames(d$x)), !anyDuplicated(colnames(d$x)))
  n_mut <- audit_mutations(d$x)
  # Reconstruct E8's cc + minimum 25/tissue membership independently of the inventory.
  light <- list(response=d$Sanger, predictors=d$x[d$cls, 1:2, drop=FALSE])
  metadata <- lapply(fs, function(f) {
    dd <- prepare_drug_data_filtered(light, f$drug, min_per_tissue=25)
    stopifnot(identical(rownames(dd$x), f$cell_line_ids), identical(names(dd$y), f$cell_line_ids),
              identical(as.character(dd$tissue), f$tissue), identical(names(dd$tissue), f$cell_line_ids),
              identical(length(dd$y), f$n), identical(length(unique(dd$tissue)), f$T),
              identical(sort(unique(f$foldid)), 1:5))
    dd <- list(drug=f$drug, y=dd$y, tissue=dd$tissue, foldid=f$foldid)
    z <- readRDS(baseline_path(f$drug, "en"))
    dd$inner_foldid <- inner_folds(dd)
    check_reference(z, dd, "en")
    dd
  })
  ids <- unique(unlist(lapply(fs, "[[", "cell_line_ids"), use.names=FALSE))
  list(meta=metadata, n_mut=n_mut, x=as_numeric_matrix(d$x[ids,, drop=FALSE]))
}
