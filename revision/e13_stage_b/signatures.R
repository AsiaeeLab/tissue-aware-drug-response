# Cross-cohort comparisons use the two independently trained signatures.
# Use deviation blocks (not shared + deviation) for tissue-specific overlap.
signature_blocks <- function(u,f) {
  lev <- unique(as.character(u$tissue))
  dsen <- function(fit) {
    # A paired-rule EN fallback has an empty deviation in each training tissue.
    dev <- fit$deviations
    if (is.null(dev)) dev <- setNames(rep(list(fit$shared[0,,drop=FALSE]),length(lev)),lev)
    stopifnot(identical(names(dev),lev))
    c(list(Shared=fit$shared),dev)
  }
  list(en=list(EN=f$fits$en$shared),dsen=dsen(f$fits$dsen),
       dsen_finite=dsen(f$fits$dsen_finite))
}
gene_map <- function(features) {
  suffix <- "_Expr$|_CN$|_mut\\.(hsrec|hs|tr|mis)$"
  genes <- ifelse(grepl(suffix,features),toupper(sub(suffix,"",features)),NA_character_)
  rp <- fread(rp_file)
  idx <- match(features,rp$rppa_feature)
  genes[!is.na(idx)] <- toupper(rp$hgnc_symbol[idx[!is.na(idx)]])
  setNames(genes,features)
}
pathway_index <- function(features) {
  map <- gene_map(features)
  universe <- sort(unique(na.omit(unname(map))))
  gs <- as.data.table(readRDS(genesets_file))[collection %in% c("Hallmark","Reactome")]
  stopifnot(identical(unique(gs$db_version),"2026.1.Hs"),
            uniqueN(gs[collection=="Hallmark",gs_name])==50L,
            uniqueN(gs[collection=="Reactome",gs_name])==1839L)
  sets <- lapply(split(gs$gene,paste(gs$collection,gs$gs_name,sep="|")),intersect,y=universe)
  sets <- sets[lengths(sets)>=5L & lengths(sets)<=500L]
  # Sparse pathway incidence avoids recomputing thousands of intersections per block.
  incidence <- Matrix::sparseMatrix(i=rep(seq_along(sets),lengths(sets)),
    j=match(unlist(sets,use.names=FALSE),universe),x=1,dims=c(length(sets),length(universe)),
    dimnames=list(names(sets),universe))
  list(map=map,incidence=incidence,size=lengths(sets),N=length(universe),
       hallmark=startsWith(names(sets),"Hallmark|"))
}
profile <- function(genes,index) {
  if (!length(genes)) return(numeric(length(index$size)))
  k <- Matrix::rowSums(index$incidence[,genes,drop=FALSE])
  p <- phyper(k-1,index$size,index$N-index$size,length(genes),lower.tail=FALSE)
  -log10(pmax(.Machine$double.xmin,p))
}
signature <- function(block,index) {
  gene <- unname(index$map[block$feature])
  ok <- !is.na(gene)
  feature <- setNames(sign(block$coef[ok]),block$feature[ok])
  # Only concordant signs across a gene's selected modalities have a gene sign.
  gs <- vapply(split(feature,gene[ok]),function(x) {
    if (all(x==x[1L])) x[1L] else NA_real_
  },0.0)
  list(genes=names(gs),sign=gs,feature=feature,profile=profile(names(gs),index))
}
jaccard <- function(a,b) {
  overlap <- length(intersect(a,b))
  either <- length(a)+length(b)-overlap
  if (either) overlap/either else NA_real_
}
agreement <- function(a,b) {
  same <- intersect(names(a),names(b))
  ok <- a[same]==b[same]
  list(n=sum(!is.na(ok)),fraction=safe_avg(as.numeric(ok)))
}
block_comparisons <- function(forward,reverse,me,bl,index) {
  # The observed and permuted matrices share a fixed block-complete drug set.
  has_block <- function(z) bl %in% names(z[[me]])
  available <- names(Filter(has_block,reverse))
  ds <- intersect(names(Filter(has_block,forward)),available)
  if (!length(ds)) return(NULL)
  describe <- function(z) signature(z[[me]][[bl]],index)
  g <- lapply(forward[ds],describe)
  ctp <- lapply(reverse[available],describe)
  J <- matrix(NA_real_,length(ds),length(available),dimnames=list(ds,available))
  for (i in seq_along(ds))
    J[i,] <- vapply(ctp,function(z) jaccard(g[[i]]$genes,z$genes),0.0)
  # Matrices retain undefined correlations for empty/constant profiles.
  profiles <- function(z) do.call(cbind,lapply(z,"[[","profile"))
  G <- profiles(g)
  C <- profiles(ctp[ds])
  rho <- function(keep) suppressWarnings(cor(G[keep,,drop=FALSE],C[keep,,drop=FALSE],method="spearman"))
  h <- rho(index$hallmark)
  r <- rho(!index$hallmark)
  rows <- rbindlist(lapply(ds,function(dr) {
    a <- g[[dr]]
    b <- ctp[[dr]]
    sg <- agreement(a$sign,b$sign)
    ft <- agreement(a$feature,b$feature)
    other <- J[dr,base_compound(available)!=base_compound(dr)]
    other <- other[is.finite(other)]
    data.table(drug=dr,method=me,block=bl,n_gdsc=length(a$genes),n_ctrp=length(b$genes),
      n_intersection=length(intersect(a$genes,b$genes)),jaccard=J[dr,dr],
      n_gene_sign_defined=sg$n,gene_sign_concordance=sg$fraction,
      n_common_features=ft$n,feature_sign_concordance=ft$fraction,
      hallmark_profile_rho=h[dr,dr],reactome_profile_rho=r[dr,dr],
      n_null_drugs=length(other),null_mean=safe_avg(other),
      null_tail_fraction=if (is.finite(J[dr,dr]) && length(other)) mean(other>=J[dr,dr]) else NA_real_)
  }))
  list(method=me,block=bl,rows=rows,matrices=list(Genes=J[,ds,drop=FALSE],Hallmark=h,Reactome=r))
}
permutation_reports <- function(groups,canon,B) {
  rows <- list()
  add <- function(z,collection,seed,discard=FALSE) {
    mat <- z$matrices[[collection]]
    ds <- canon[canon %in% rownames(mat)]
    test <- e3b_permutation(mat[ds,ds,drop=FALSE],B)
    if (discard) return(invisible(NULL))
    meta <- data.table(method=z$method,block=z$block,
      metric=if (collection=="Genes") "gene_jaccard" else "pathway_profile_rho",
      collection=collection,seed=seed)
    rows[[length(rows)+1L]] <<- cbind(meta,test$summary)
  }
  global <- vapply(groups,function(z) z$block %in% c("EN","Shared"),TRUE)
  set.seed(7L)
  for (z in groups[global]) for (co in names(z$matrices)) add(z,co,7L)
  set.seed(42L)
  # As in finalized E3b, consume the global gene draws in the tissue RNG stream.
  for (i in seq_along(groups)) add(groups[[i]],"Genes",42L,discard=global[i])
  for (z in groups[!global]) for (co in c("Hallmark","Reactome")) add(z,co,42L)
  ans <- rbindlist(rows)
  ans[,family:=ifelse(metric=="gene_jaccard","gene_blocks","pathway_profiles")]
  ans[,p_bh:=p.adjust(p,method="BH"),by=family]
  ans[]
}
signature_reports <- function(parts,features,B) {
  index <- pathway_index(features)
  get_blocks <- function(way) {
    x <- Filter(function(z) z$diagnostics$direction==way,parts)
    setNames(lapply(x,"[[","blocks"),vapply(x,function(z) z$diagnostics$drug,""))
  }
  fw <- get_blocks("forward")
  rv <- get_blocks("reverse")
  valid <- sort(names(rv))
  stopifnot(all(valid %in% names(fw)),!anyDuplicated(valid))
  fw <- fw[valid]
  rv <- rv[valid]
  groups <- list()
  for (me in c("en","dsen","dsen_finite")) {
    blocks <- unique(unlist(lapply(valid,function(dr)
      intersect(names(fw[[dr]][[me]]),names(rv[[dr]][[me]]))),use.names=FALSE))
    for (bl in blocks) groups[[length(groups)+1L]] <- block_comparisons(fw,rv,me,bl,index)
  }
  sig <- rbindlist(lapply(groups,"[[","rows"))
  sig[,canonical_compound:=drug %in% canonical(valid)]
  perm <- permutation_reports(groups,canonical(valid),B)
  list(signature_reproducibility=sig,permutation_summary=perm)
}
