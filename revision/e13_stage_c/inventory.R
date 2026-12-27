# Only the E13 analysis primitives are reused. Never use its output paths or CV runner.
bulk <- stage_root
smoke_drugs <- c("QL-XII-61","Dabrafenib")
config <- protocol
config$families <- c("en","dsen")
config$arms <- c("en","dsen_finite",names(config$rules),"train_mean")
e5_dir <- file.path(dirname(stage_root),"e5","cc_full_reduced")
inputs <- c(file.path(paths$clean,c("Sanger.Rdata","ccle.Rda")),fold_file,
            file.path(e5_dir,c("expected_holdouts.csv","mapk_skin_inventory.csv",
                               "e5_timing_by_split.csv","e5_lto_results.csv")),
            file.path(dirname(stage_root),"e13_main","e13_fold_diagnostics.csv"))
stage_fingerprint <- function(mode) {
  core <- c(list.files("lib",full.names=TRUE),"durable.py","protocol.R","model.R")
  # Report code can evolve without invalidating fitted checkpoints.
  hashes <- checked_md5(c(core,"stage_c.sh","stage_c.R","inventory.R","fit.R","checkpoint.R"))
  stopifnot(length(core)==7L,
            identical(unname(hashes[core]),unname(checked_md5(file.path("..","e13_main",core)))))
  list(schema="E13-C-1",mode=mode,config=config,source_md5=hashes,input_md5=checked_md5(inputs),
       R=R.version.string,rng=RNGkind(),collate=Sys.getlocale("LC_COLLATE"),
       blas=unname(extSoftVersion()["BLAS"]),
       packages=vapply(c("caret","glmnet","Matrix","rjson","digest","filelock"),
                       function(p) as.character(packageVersion(p)),""))
}
unit_key <- function(drug,tissue) paste(drug,tissue,sep="/")
base_compound <- function(drug) sub("_repl_.*$","",drug)
canonical <- function(drugs) {
  d <- sort(unique(drugs))
  d[!duplicated(base_compound(d))]
}
e5_csv <- function(name) read.csv(file.path(e5_dir,name),stringsAsFactors=FALSE)
schedule_cost <- function(units) {
  # Use only historical elapsed times. Preserve the mean E13 cost per drug
  # while allowing E5 to distinguish expensive holdouts within that drug.
  d <- read.csv(tail(inputs,1L),stringsAsFactors=FALSE)
  d <- d[d$arm %in% c("dsen","en") & d$subgroup=="all",]
  stopifnot(nrow(d)==224L*5L*2L,!anyDuplicated(d[c("drug","fold","arm")]),
            setequal(d$drug,units$drug),all(table(d$drug,d$arm)==5L))
  cost <- tapply(d$arm_seconds+ifelse(d$arm=="dsen",d$screen_seconds,0),d$drug,sum)/5
  t <- e5_csv("e5_timing_by_split.csv")
  keys <- unit_key(t$drug,t$holdout)
  stopifnot(!anyDuplicated(keys),setequal(keys,units$key[units$in_e5_1622]))
  relative <- t$total_seconds/ave(t$total_seconds,t$drug)
  multiplier <- relative[match(units$key,keys)]
  multiplier[!units$in_e5_1622] <- 1
  result <- as.numeric(cost[units$drug])*multiplier
  stopifnot(all(is.finite(result) & result>0))
  result
}
inventory <- function(meta) {
  u <- do.call(rbind,unname(lapply(meta,function(dd) {
    lev <- sort(unique(as.character(dd$tissue)))
    data.frame(drug=dd$drug,heldout_tissue=lev,h=seq_along(lev),n_tissues=length(lev),
               n=length(dd$y),n_test=as.integer(table(factor(dd$tissue,levels=lev))))
  })))
  u$key <- unit_key(u$drug,u$heldout_tissue)
  u$original_e5_subset <- u$n_tissues>=5L
  legacy <- e5_csv("expected_holdouts.csv")
  keys <- unit_key(legacy$drug,legacy$held_out_tissue)
  u$in_e5_1622 <- u$key %in% keys
  actual <- e5_csv("e5_lto_results.csv")
  ref <- unit_key(actual$drug,actual$held_out_tissue)
  m <- e5_csv("mapk_skin_inventory.csv")
  u$is_mapk_skin <- u$heldout_tissue=="SKIN" & u$drug %in% m$drug
  u$canonical <- u$drug %in% canonical(u$drug)
  stopifnot(nrow(u)==1643L,!anyDuplicated(u$key),sum(u$n_test)==85143L,
            length(unique(u$heldout_tissue))==8L,all(grepl("^[A-Z_]+$",u$heldout_tissue)),
            identical(as.integer(table(factor(u$n_tissues,levels=c(3,6,7,8)))),c(21L,36L,714L,872L)),
            length(canonical(u$drug))==211L,length(keys)==1622L,!anyDuplicated(keys),
            setequal(keys,u$key[u$original_e5_subset]),identical(u$original_e5_subset,u$in_e5_1622),
            length(unique(u$drug[u$in_e5_1622]))==217L,!anyDuplicated(ref),setequal(keys,ref),
            all(actual$n_test==u$n_test[match(ref,u$key)]),nrow(m)==11L,all(m$has_skin & m$eligible_lto),
            sum(u$is_mapk_skin)==11L,setequal(u$drug[u$is_mapk_skin],m$drug))
  u$cost_seconds <- schedule_cost(u)
  u[order(-u$cost_seconds,u$key),]
}
stage_study <- function() {
  fs <- load_inventory()
  d <- new.env(parent=emptyenv())
  load(inputs[1],envir=d)
  load(inputs[2],envir=d)
  stopifnot(is.logical(d$cls),!anyNA(d$cls),identical(names(d$cls),rownames(d$x)),
            !anyDuplicated(rownames(d$x)),!anyDuplicated(colnames(d$x)))
  n_mut <- audit_mutations(d$x)
  light <- list(response=d$Sanger,predictors=d$x[d$cls,1:2,drop=FALSE])
  meta <- lapply(fs,function(f) {
    dd <- prepare_drug_data_filtered(light,f$drug,min_per_tissue=25L)
    stopifnot(identical(rownames(dd$x),f$cell_line_ids),identical(names(dd$y),f$cell_line_ids),
              identical(names(dd$tissue),f$cell_line_ids),identical(as.character(dd$tissue),f$tissue),
              !anyDuplicated(f$cell_line_ids),all(is.finite(dd$y)),!anyNA(dd$tissue),
              length(dd$y)==f$n,dd$n_tissues==f$T,identical(sort(unique(f$foldid)),1:5))
    dd[c("drug","y","tissue")]
  })
  ids <- unique(unlist(lapply(meta,function(dd) names(dd$y)),use.names=FALSE))
  stopifnot(length(ids)==442L,n_mut==44039L)
  units <- inventory(meta)
  message("Verified 224 drugs, 442 lines, 8 tissues, 44039 binary mutations, 85143 observations, ",
          "1643 units, 1622 E5 units, 11 MAPK/SKIN units")
  list(meta=meta,x=as_numeric_matrix(d$x[ids,,drop=FALSE]),units=units)
}
