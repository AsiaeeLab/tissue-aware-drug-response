make_fixture <- function(heterogeneous=TRUE) {
  set.seed(187L)
  n <- 90L
  ids <- sprintf("cell_%03d", seq_len(n))
  tissue <- setNames(rep(c("SKIN", "LUNG", "HAEMATOPOIETIC_AND_LYMPHOID_TISSUE"), 30), ids)
  x <- matrix(rnorm(n*8), n, dimnames=list(ids, paste0("f", 1:8, "_Expr")))
  x[,1] <- as.integer(x[,1] > 0)
  colnames(x)[1] <- "BRAF_mut.hs"
  y <- setNames(2*x[,1] + .8*x[,2] - .6*x[,3] + 2*heterogeneous*(tissue=="LUNG")*x[,2] + rnorm(n, sd=.2), ids)
  foldid <- as.integer(caret::createFolds(tissue, k=5, list=FALSE))
  dd <- list(drug="fixture", x=x, y=y, tissue=tissue, foldid=foldid)
  dd$inner_foldid <- inner_folds(dd)
  dd
}
fixture_config <- function() {
  cfg <- protocol
  cfg$alpha <- c(.3, .8)
  cfg$tau <- c(1, 2)
  cfg$frac <- exp(seq(0, log(.01), length.out=16L))
  cfg
}
