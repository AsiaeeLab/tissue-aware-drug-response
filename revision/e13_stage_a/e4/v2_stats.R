# Infinite odds ratios are valid permutation outcomes under complete separation.
# Only undefined (NA/NaN) statistics may be excluded from the denominator.
v2_perm_p <- function(obs,null) {
  if(is.na(obs))return(NA_real_)
  valid<-!is.na(null)
  if(!any(valid))return(NA_real_)
  (1+sum(null[valid]>=obs-1e-12))/(1+sum(valid))
}
