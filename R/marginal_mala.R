.bnpmccr_marginal_mala_init <- function(kernel,control,responseType,niter,burnin) {
  kernel <- match.arg(kernel,c("legacy","mala"))
  e <- .bnpmccr_binomial_mala_init("legacy",control,responseType,niter,burnin)
  e$kernel <- kernel
  e$enabled <- responseType %in% c("gamma","binomial","negative binomial") & kernel=="mala"
  e$trace <- matrix(NA_real_,niter*sum(e$enabled),ncol(e$trace),dimnames=list(NULL,colnames(e$trace)))
  e
}
.bnpmccr_marginal_mala_finish <- function(e) {
  out <- .bnpmccr_binomial_mala_finish(e)
  out$version <- "three_family_separated_RJ_MALA_v1_20261105"
  out$replaces <- "Gamma, Binomial, NB legacy joint coefficient/optional-knot proposals"
  out$preserves <- "All additional local MH, guided birth/death, swaps, scalar/g and copula updates"
  out$update_order <- "Initial single-knot RJ -> coefficient MALA -> g/scalar and latent/PIT synchronization -> additional knot/swap -> additional local MH"
  out$initial_separated_knot_steps <- as.integer(e$enabled)
  out
}
