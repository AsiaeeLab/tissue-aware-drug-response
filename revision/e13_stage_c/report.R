# Wide paired observations, then one summary row per comparison with EN.
comparisons <- c(names(config$rules),"dsen_finite","train_mean")
suffix <- function(arm) ifelse(arm=="dsen_finite","finite",arm)
rows <- function(x) {
  z <- do.call(rbind,unname(x))
  rownames(z) <- NULL
  z
}
gain_pct <- function(en,other) ifelse(en>0,100*(en-other)/en,NA_real_)
is_braf <- function(features) grepl("^BRAF_mut(\\.|$)",features)
holdout_row <- function(unit,f) {
  z <- unit[c("drug","heldout_tissue","h","n_tissues","n_test","original_e5_subset",
              "in_e5_1622","is_mapk_skin","canonical")]
  z$n_train <- unit$n-unit$n_test
  z$base_compound <- base_compound(z$drug)
  for (a in config$arms) {
    tag <- suffix(a)
    z[[paste0("mse_",a)]] <- f$mse[[a]]
    if (a!="en") z[[paste0("gain_pct_",tag)]] <- gain_pct(f$mse[["en"]],f$mse[[a]])
    if (a %in% names(config$rules)) z[[paste0("use_",a)]] <- f$decisions$use_dsen[[a]]
    if (a!="train_mean") {
      z[[paste0("shared_nonzero_",tag)]] <- f$shared_nonzero[[a]]
      z[[paste0("const_pred_",tag)]] <- f$const_pred[[a]]
      z[[paste0("BRAF_mut_",tag)]] <- any(is_braf(f$fits[[a]]$shared$feature))
    }
  }
  z$BRAF_mut_screened <- any(is_braf(names(f$mu)))
  z$p_screen <- length(f$mu)
  z$mutations_dropped <- tail(f$screen$mutations_dropped,1L)
  z$d_bar <- f$decisions$d_bar
  z$se_d <- f$decisions$se_d
  for (stage in names(f$timing)) z[[paste0(stage,"_seconds")]] <- f$timing[[stage]]
  z
}
# Include per-drug averages of the binary diagnostics, so a drug with eight
# tissues and a drug with three tissues have equal weight in drug summaries.
per_drug <- function(h) {
  rows(lapply(split(h,h$drug),function(z) {
    r <- z[1,c("drug","base_compound","canonical","original_e5_subset","in_e5_1622")]
    r$n_tissues <- nrow(z)
    r$n_test <- sum(z$n_test)
    r$is_mapk_skin <- any(z$is_mapk_skin)
    for (a in config$arms) {
      tag <- suffix(a)
      mse <- paste0("mse_",a)
      r[[mse]] <- mean(z[[mse]])
      if (a!="en") r[[paste0("gain_pct_",tag)]] <- gain_pct(r$mse_en,r[[mse]])
      if (a %in% names(config$rules)) r[[paste0("finite_rate_",tag)]] <- mean(z[[paste0("use_",a)]])
      if (a!="train_mean") {
        r[[paste0("empty_rate_",tag)]] <- mean(z[[paste0("shared_nonzero_",tag)]]==0L)
        r[[paste0("constant_rate_",tag)]] <- mean(z[[paste0("const_pred_",tag)]])
      }
    }
    r
  }))
}
paired_stats <- function(en,other) {
  stopifnot(length(en)==length(other),all(is.finite(en)),all(is.finite(other)))
  wins <- sum(other<en)
  losses <- sum(other>en)
  ties <- sum(other==en)
  g <- gain_pct(en,other)
  g <- g[is.finite(g)]
  p <- if (!length(en)) NA_real_ else if (ties==length(en)) 1 else
    wilcox.test(en,other,paired=TRUE,alternative="two.sided",exact=FALSE)$p.value
  data.frame(n_pairs=length(en),wins=wins,ties=ties,losses=losses,
             non_tied_win_rate=if (wins+losses>0L) wins/(wins+losses) else NA_real_,
             mean_gain_pct=if (length(g)) mean(g) else NA_real_,
             median_gain_pct=if (length(g)) median(g) else NA_real_,wilcoxon_p=p)
}
summarize_group <- function(z,group,level,arms=comparisons) {
  holdout <- level=="holdout"
  rate <- function(what,arm) {
    if (!nrow(z)) return(NA_real_)
    if (what=="finite" && arm=="dsen_finite") return(1)
    if (arm=="train_mean") return(if (what=="constant") 1 else NA_real_)
    tag <- suffix(arm)
    if (!holdout) return(mean(z[[paste0(what,"_rate_",tag)]]))
    switch(what,finite=mean(z[[paste0("use_",arm)]]),
           empty=mean(z[[paste0("shared_nonzero_",tag)]]==0L),
           constant=mean(z[[paste0("const_pred_",tag)]]))
  }
  rows(lapply(arms,function(a) {
    # The E5 audit counted 493 constant/empty DSEN fits among 1,622 holdouts.
    legacy <- if (group=="e5_1622" && a!="train_mean") 493/1622 else NA_real_
    empty <- rate("empty",a)
    constant <- rate("constant",a)
    data.frame(group=group,level=level,arm=a,primary_inference=group=="drugs_224" && a=="dsen",
               n_drugs=length(unique(z$drug)),n_holdouts=if (holdout) nrow(z) else sum(z$n_tissues),
               paired_stats(z$mse_en,z[[paste0("mse_",a)]]),
               finite_selection_rate=rate("finite",a),empty_shared_rate=empty,
               constant_prediction_rate=constant,empty_shared_rate_en=rate("empty","en"),
               constant_prediction_rate_en=rate("constant","en"),legacy_e5_rate=legacy,
               empty_vs_e5_pp=100*(empty-legacy),constant_vs_e5_pp=100*(constant-legacy))
  }))
}
summary_rows <- function(h,d) {
  e <- h[h$in_e5_1622,]
  de <- d[d$in_e5_1622,]
  blocks <- list(summarize_group(h,paste0("all_",nrow(h)),"holdout"),
                 summarize_group(e,paste0("e5_",nrow(e)),"holdout"),
                 summarize_group(d,paste0("drugs_",nrow(d)),"drug"),
                 summarize_group(de,paste0("drugs_",nrow(de)),"drug"),
                 summarize_group(d[d$canonical,],"canonical_compounds","compound"))
  tissues <- lapply(split(h,h$heldout_tissue),function(z)
    summarize_group(z,z$heldout_tissue[1],"holdout"))
  rows(c(blocks,tissues))
}
mechanisms <- function(h) {
  # Keep empty strata, and report both margins as well as the cross-tabulation.
  groups <- list(all=h,e5=h[h$in_e5_1622,])
  rows(lapply(names(groups),function(group) {
    z <- groups[[group]]
    sel <- ifelse(z$use_dsen,"finite","fallback")
    typ <- ifelse(z$const_pred_dsen,
                  ifelse(z$const_pred_en,"both_constant","dsen_constant"),
                  ifelse(z$const_pred_en,"en_constant","both_informative"))
    grid <- expand.grid(selection=c("all","fallback","finite"),
                        prediction=c("all","both_informative","both_constant","dsen_constant","en_constant"),
                        stringsAsFactors=FALSE)
    rows(lapply(seq_len(nrow(grid)),function(i) {
      a <- grid$selection[i]
      b <- grid$prediction[i]
      r <- z[(a=="all" | sel==a) & (b=="all" | typ==b),]
      data.frame(cohort=group,selection=a,prediction=b,paired_stats(r$mse_en,r$mse_dsen),
                 mean_mse_en=if (nrow(r)) mean(r$mse_en) else NA_real_,
                 mean_mse_dsen=if (nrow(r)) mean(r$mse_dsen) else NA_real_,
                 mean_mse_train_mean=if (nrow(r)) mean(r$mse_train_mean) else NA_real_)
    }))
  }))
}
mapk_report <- function(h) {
  z <- h[h$is_mapk_skin,]
  stopifnot(nrow(z)>0L,all(z$heldout_tissue=="SKIN"),!anyDuplicated(z$drug))
  # Recovery columns are 0/1 per drug and counts in the summary row.
  fields <- c("drug","heldout_tissue","n_test","mse_en","mse_dsen","mse_dsen_finite",
              "mse_train_mean","gain_pct_dsen","gain_pct_finite","use_dsen","shared_nonzero_dsen",
              "shared_nonzero_finite","shared_nonzero_en","const_pred_dsen","const_pred_finite","const_pred_en")
  braf <- grep("^BRAF_mut_",names(z),value=TRUE)
  result <- z[c(fields,braf)]
  result[braf] <- lapply(result[braf],as.integer)
  total <- result[NA_integer_,,drop=FALSE]
  total[braf] <- lapply(result[braf],sum)
  total$n_test <- sum(result$n_test)
  score <- paired_stats(z$mse_en,z$mse_dsen)
  data.frame(row_type=c(rep("holdout",nrow(z)),"summary"),rbind(result,total),
             score[c(rep(NA_integer_,nrow(z)),1L),],row.names=NULL)
}
build_reports <- function(h) {
  h <- h[order(h$drug,h$h),]
  rownames(h) <- NULL
  d <- per_drug(h)
  list(per_holdout=h,per_drug=d,summary=summary_rows(h,d),
       mechanism_stratified=mechanisms(h),mapk_skin=mapk_report(h))
}

# Independent replay with a dense shared vector and no tissue columns. All
# selected arms have already been checked for exact identity to their source.
replay_error <- function(f,u,x) {
  raw <- numeric_zero(x[names(u$test_y),names(f$mu),drop=FALSE])
  z <- sweep(sweep(raw,2L,f$mu,"-"),2L,f$sd,"/")
  max(vapply(c("en","dsen_finite"),function(a) {
    model <- f$fits[[a]]
    beta <- setNames(numeric(ncol(z)),colnames(z))
    beta[model$shared$feature] <- model$shared$coef
    max(abs(model$intercept + as.numeric(z %*% beta) - f$pred[,a]))
  },0.0))
}
check_coverage <- function(units,meta,observed) {
  stopifnot(length(observed)==nrow(units),!anyDuplicated(units$key))
  for (drug in unique(units$drug)) {
    ids <- unlist(observed[units$drug==drug],use.names=FALSE)
    if (anyDuplicated(ids) || !setequal(ids,names(meta[[drug]]$y)))
      stop("Missing or repeated predictions for ",drug)
  }
  stopifnot(identical(as.integer(lengths(observed)),as.integer(units$n_test)))
}
validate_reports <- function(tables,units) {
  h <- tables$per_holdout
  d <- tables$per_drug
  s <- tables$summary
  m <- tables$mapk_skin
  ix <- match(unit_key(h$drug,h$heldout_tissue),units$key)
  stopifnot(length(tables)==5L,nrow(h)==nrow(units),!anyNA(ix),!anyDuplicated(ix),
            identical(h$in_e5_1622,units$in_e5_1622[ix]),identical(h$is_mapk_skin,units$is_mapk_skin[ix]),
            identical(h$n_test,units$n_test[ix]),setequal(d$drug,h$drug),!anyDuplicated(d$drug),
            all(d$n_tissues[match(h$drug,d$drug)]==h$n_tissues),
            sum(d$n_test)==sum(h$n_test),sum(d$n_tissues)==nrow(h),
            nrow(s)==(5L+length(unique(h$heldout_tissue)))*length(comparisons),
            !anyDuplicated(s[c("group","arm")]),all(s$n_pairs==s$wins+s$ties+s$losses),
            all(s$wilcoxon_p>=0 & s$wilcoxon_p<=1),nrow(m)==sum(h$is_mapk_skin)+1L,
            setequal(m$drug[m$row_type=="holdout"],h$drug[h$is_mapk_skin]),
            tail(m$n_pairs,1)==sum(h$is_mapk_skin),
            tail(m$BRAF_mut_dsen,1)==sum(h$BRAF_mut_dsen[h$is_mapk_skin]))
  for (a in names(config$rules)) {
    selected <- h[[paste0("use_",a)]]
    stopifnot(all(h[[paste0("mse_",a)]]==ifelse(selected,h$mse_dsen_finite,h$mse_en)))
  }
  mech <- tables$mechanism_stratified
  joint <- mech$selection!="all" & mech$prediction!="all"
  stopifnot(sum(mech$n_pairs[joint & mech$cohort=="all"])==nrow(h),
            sum(mech$n_pairs[joint & mech$cohort=="e5"])==sum(h$in_e5_1622),
            all(mech$wins[mech$selection=="fallback"]==0),
            all(mech$losses[mech$selection=="fallback"]==0))
  invisible(TRUE)
}
# Preserve close MSE differences in the text files. Read back each temporary
# file using its declared types, including all-NA columns in small runs.
write_checked <- function(tab,path) {
  publish(path,function(tmp) {
    types <- vapply(tab,typeof,"")
    types[types=="double"] <- "numeric"
    printable <- tab
    real <- types=="numeric"
    printable[real] <- lapply(tab[real],function(v) ifelse(is.na(v),NA_character_,sprintf("%.17g",v)))
    write.table(printable,tmp,sep=",",row.names=FALSE,quote=which(types=="character"),qmethod="double")
    got <- read.csv(tmp,colClasses=types,check.names=FALSE)
    stopifnot(identical(names(got),names(tab)),nrow(got)==nrow(tab))
    for (nm in names(tab)) {
      if (!isTRUE(all.equal(tab[[nm]],got[[nm]],tolerance=1e-14,check.attributes=FALSE)))
        stop("CSV round trip failed for ",path," column ",nm)
    }
  })
}
write_reports <- function(tables,out) {
  for (nm in names(tables))
    write_checked(tables[[nm]],file.path(out,paste0("lto_",nm,".csv")))
  message("PASS all five CSV round trips in ",out)
}
timing_report <- function(h,units,inventory) {
  for (i in seq_len(nrow(h)))
    message(sprintf("  %s / %s  %.2f s",h$drug[i],h$heldout_tissue[i],h$total_seconds[i]))
  scale <- sum(h$total_seconds)/sum(units$cost_seconds)
  # Simulate the same descending queue on 24 initially idle workers, including
  # the tail when only a few units remain. No models are run here.
  loads <- numeric(24L)
  for (cost in inventory$cost_seconds) {
    next_worker <- which.min(loads)
    loads[next_worker] <- loads[next_worker]+cost*scale
  }
  hours <- max(loads)/3600
  simple <- mean(h$total_seconds)*nrow(inventory)/(24*3600)
  message(sprintf(paste0("Smoke total %.2f worker-s, mean %.2f s, median %.2f s. ",
                         "24-core ETA %.2f h (calibrated longest-first), %.2f h (flat mean)."),
                  sum(h$total_seconds),mean(h$total_seconds),median(h$total_seconds),hours,simple))
}
collect_reports <- function(units,study,out,fp) {
  smoke <- fp$mode=="smoke"
  expected <- paste0(vapply(units$drug,drug_key,""),"__",units$heldout_tissue,".rds")
  found <- list.files(file.path(out,"checkpoints","units"),pattern="\\.rds$")
  if (!setequal(expected,found))
    stop("Checkpoint inventory mismatch. Missing ",length(setdiff(expected,found)),
         ", unexpected ",length(setdiff(found,expected)))
  observed <- result <- vector("list",nrow(units))
  err <- numeric(nrow(units))
  for (i in seq_len(nrow(units))) {
    unit <- units[i,,drop=FALSE]
    u <- unit_split(study$meta[[unit$drug]],unit$heldout_tissue,fp$config)
    f <- read_unit(out,u,fp)
    observed[[i]] <- rownames(f$pred)
    err[i] <- replay_error(f,u,study$x)
    if (!is.finite(err[i]) || err[i]>1e-12) stop("Replay failed for ",unit$key)
    result[[i]] <- holdout_row(unit,f)
  }
  check_coverage(units,study$meta,observed)
  h <- rows(result)
  stopifnot(sum(h$n_test)==if (smoke) 497L else 85143L,
            sum(h$in_e5_1622)==if (smoke) 7L else 1622L,
            sum(h$is_mapk_skin)==if (smoke) 1L else 11L)
  message("PASS ",nrow(h),"/",nrow(units)," checkpoints, ",sum(h$n_test),
          " observations once per arm (",length(config$arms)," arms), replay maxerr=",format(max(err),digits=4))
  tables <- build_reports(h)
  validate_reports(tables,units)
  write_reports(tables,out)
  if (smoke) timing_report(tables$per_holdout,units,study$units)
  invisible(tables)
}
