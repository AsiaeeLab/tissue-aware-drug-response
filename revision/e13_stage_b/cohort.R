base_compound <- function(x) sub("_repl_.*$","",x)
canonical <- function(x) {
  x <- sort(unique(x))
  x[!duplicated(base_compound(x))]
}
stratify <- function(tissue) {
  set.seed(42L)
  as.integer(caret::createFolds(tissue,k=5L,list=FALSE))
}
identity_group <- function(ids,rrids,train_ids,local_ids) {
  rr <- local_ids$RRID[local_ids$ccle_name %in% train_ids & !is.na(local_ids$RRID)]
  ifelse(ids %in% train_ids,"shared",
         ifelse(!is.na(rrids) & rrids %in% rr,"shared_rrid_alias","independent"))
}
cohort_summary <- function(rows) {
  rows[,.(n_drug_columns=uniqueN(drug),n_compounds=uniqueN(base_compound(drug)),
          n_unique_lines=uniqueN(cell_line),n_drug_line_pairs=.N,
          n_rrid_alias=sum(overlap=="shared_rrid_alias"),n_tissues=uniqueN(tissue)),
       by=.(direction,dataset,partition,tissue_scope)]
}
compare_cohorts <- function(actual,expected=fread(reference)) {
  keys <- c("direction","dataset","partition","tissue_scope")
  setorderv(actual,keys)
  setorderv(expected,keys)
  if (!identical(as.data.frame(actual),as.data.frame(expected))) {
    print(actual)
    stop("External cohort counts differ from reference")
  }
}
make_unit <- function(dr,way,train,valid,local_ids) {
  ids <- names(train$y)
  stopifnot(!anyDuplicated(ids),all(is.finite(train$y)),!anyNA(train$tissue),
            uniqueN(train$tissue)>=3L,min(table(as.character(train$tissue)))>=25L,
            identical(sort(unique(train$foldid)),1:5),
            length(ids)==length(train$foldid),nrow(valid)>0L,
            all(is.finite(valid$y)),!anyNA(valid$tissue),
            !anyDuplicated(valid,by=c("dataset","cell_line")))
  valid[,overlap:=identity_group(cell_line,rrid,ids,local_ids)]
  valid[,`:=`(drug=dr,direction=if(way=="forward") "GDSC_to_external" else "CTRP_to_GDSC",
             partition=ifelse(overlap=="independent","independent","shared"),
             tissue_scope=ifelse(tissue %in% train$tissue,"seen","unseen"))]
  list(drug=dr,direction=way,y=train$y,tissue=train$tissue,foldid=train$foldid,
       validation=as.data.frame(valid))
}
load_study <- function() {
  d <- new.env(parent=emptyenv())
  load(file.path(paths$clean,"Sanger.Rdata"),envir=d)
  load(file.path(paths$clean,"ccle.Rda"),envir=d)
  stopifnot(is.logical(d$cls),!anyNA(d$cls),identical(names(d$cls),rownames(d$x)),
            !anyDuplicated(rownames(d$x)),!anyDuplicated(colnames(d$x)),sum(d$cls)==880L)
  n_mut <- audit_mutations(d$x)
  cc <- names(d$cls)[d$cls]
  light <- list(response=d$Sanger,predictors=d$x[cc,1:2,drop=FALSE])
  fs <- readRDS(fold_file)
  stopifnot(length(fs)==224L,!anyDuplicated(names(fs)))
  local <- fread(file.path(e3,"local_cell_identifiers.csv"),na.strings=c("","NA"))
  stopifnot(!anyDuplicated(local$ccle_name),all(cc %in% local$ccle_name))
  cross <- fread(file.path(e3,"drug_crosswalk.csv"),colClasses=c(external_drug_id="character"))
  inv <- fread(file.path(e3,"external_overlap_summary.csv"))
  inv <- inv[drug_matched & usable_independent_validation & gdsc_drug %in% names(fs)]
  drugs <- sort(unique(inv$gdsc_drug))
  stopifnot(length(drugs)==85L,inv[dataset=="ctrp",.N]==79L,inv[dataset=="gcsi",.N]==17L,
            sum(table(inv$gdsc_drug)==2L)==11L,!anyDuplicated(inv,by=c("dataset","gdsc_drug")))
  responses <- list()
  for (ds in c("ctrp","gcsi")) {
    r <- fread(file.path(e3,paste0(ds,"_response_harmonized.csv.gz")),
               colClasses=c(external_drug_id="character"),na.strings=c("","NA"),
               select=c("external_drug_id","cell_match_status","ccle_name","tissue","auc","rrid"))
    responses[[ds]] <- r[cell_match_status=="matched" & ccle_name %in% cc & is.finite(auc)]
  }
  units <- list()
  skipped <- character()
  for (dr in drugs) {
    f <- fs[[dr]]
    gd <- prepare_drug_data_filtered(light,dr,min_per_tissue=25L)
    stopifnot(identical(f$drug,dr),identical(rownames(gd$x),f$cell_line_ids),
              identical(names(gd$y),f$cell_line_ids),identical(names(gd$tissue),f$cell_line_ids),
              identical(as.character(gd$tissue),f$tissue),length(gd$y)==f$n,gd$n_tissues==f$T,
              identical(stratify(gd$tissue),f$foldid))
    gd$foldid <- f$foldid
    valid <- rbindlist(lapply(inv[gdsc_drug==dr,dataset],function(ds) {
      matched <- cross[dataset==ds & gdsc_drug==dr & status=="matched",external_drug_id]
      z <- responses[[ds]][external_drug_id %in% matched]
      stopifnot(nrow(z)>0L,!anyDuplicated(z$ccle_name))
      z[,.(dataset=ds,cell_line=ccle_name,rrid,tissue,y=auc)]
    }))
    units[[paste("forward",dr)]] <- make_unit(dr,"forward",gd,valid,local)
    # Re-count tissues after the external match, CC and finite-response filters.
    if (!"ctrp" %in% valid$dataset) next
    rz <- valid[dataset=="ctrp"]
    tis <- rz[,.N,by=tissue][N>=25L,tissue]
    if (length(tis)<3L) {
      skipped <- c(skipped,dr)
      next
    }
    rz <- rz[tissue %in% tis][order(cell_line)]
    rd <- list(y=setNames(rz$y,rz$cell_line),tissue=rz$tissue,foldid=stratify(rz$tissue))
    gv <- data.table(dataset="gdsc",cell_line=names(gd$y),tissue=as.character(gd$tissue),
                     y=as.numeric(gd$y),rrid=local$RRID[match(names(gd$y),local$ccle_name)])
    units[[paste("reverse",dr)]] <- make_unit(dr,"reverse",rd,gv,local)
  }
  stopifnot(setequal(skipped,c("QS11","Docetaxel")),length(units)==162L,
            length(canonical(setdiff(inv[dataset=="ctrp",gdsc_drug],skipped)))==68L)
  counts <- cohort_summary(rbindlist(lapply(units,"[[","validation"),use.names=TRUE))
  compare_cohorts(counts)
  # Keep every CC line, including lines never used to fit a GDSC model.
  x <- as_numeric_matrix(d$x[cc,,drop=FALSE])
  stopifnot(identical(rownames(x),cc),identical(dim(x),c(880L,86546L)))
  message("Verified 7 E3a hashes, 880 CC lines, ",n_mut," mutations, 85 forward + 77 reverse units, ",
          sum(counts$n_drug_line_pairs)," evaluation pairs and all E3b cohort counts")
  list(x=x,units=units,counts=counts)
}
