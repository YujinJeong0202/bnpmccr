.bnpmccr_marginal_swap_control <- function(steps = 3L, response_type, verify = FALSE) {
  families <- c("Gaussian", "binary", "ordinal", "binomial", "negative binomial")
  if (is.logical(steps) && length(steps) == 1L && !is.na(steps))
    steps <- if (steps) 3L else 0L
  if (!is.numeric(steps) || !length(steps) || any(!is.finite(steps)) ||
      any(steps != floor(steps) | steps < 0 | steps > 50))
    stop("marginal_swap_steps must be FALSE, TRUE, or integers in 0:50.", call. = FALSE)
  if (is.null(names(steps))) {
    if (length(steps) != 1L) stop("Use response names for multiple swap step counts.", call. = FALSE)
    by_family <- setNames(rep(as.integer(steps), length(families)), families)
  } else {
    if (anyNA(names(steps)) || anyDuplicated(names(steps)) || any(!names(steps) %in% families))
      stop("Swap names must be Gaussian, binary, ordinal, binomial, or negative binomial. Gamma uses gamma_swap_steps.", call. = FALSE)
    by_family <- setNames(integer(length(families)), families)
    by_family[names(steps)] <- as.integer(steps)
  }
  if (!is.logical(verify) || length(verify) != 1L || is.na(verify))
    stop("marginal_swap_verify must be TRUE or FALSE.", call. = FALSE)
  by_margin <- unname(by_family[match(response_type, families)])
  by_margin[is.na(by_margin)] <- 0L
  list(version = "native_marginal_single_swap_v1_20261028", steps_by_family = by_family,
       response_type = response_type, steps_by_margin = as.integer(by_margin), verify = verify)
}

.bnpmccr_marginal_swap_finish <- function(control, counts, conjugate) {
  tables <- post <- timing <- list()
  refresh <- data.frame()
  for (kind in c("counts", "conjugate")) {
    handle <- if (kind == "counts") counts else conjugate
    if (is.null(handle)) next
    z <- nativeMarginalSwapInfo(handle)
    wanted <- if (kind == "counts") c("binomial", "negative binomial") else c("Gaussian", "binary", "ordinal")
    keep <- z$summary$response_type %in% wanted
    if (kind == "counts") {
      at <- which(control$response_type %in% wanted)
      refresh <- data.frame(margin=at,response_type=control$response_type[at],
        refreshes=z$count_latent_refreshes[at],
        post_burnin_refreshes=z$post_count_latent_refreshes[at],
        verified=z$count_latent_refresh_checks[at])
    }
    tables[[kind]] <- z$summary[keep, , drop = FALSE]
    post[[kind]] <- z$post_burnin[keep, , drop = FALSE]
    timing[[kind]] <- data.frame(z$summary[keep, c("margin", "response_type", "predictor_block"), drop = FALSE],
                               elapsed_seconds = z$elapsed_seconds[keep])
  }
  bind <- function(x) {
    if (!length(x)) return(data.frame())
    y <- do.call(rbind, x); y <- y[order(y$margin, y$predictor_block), , drop = FALSE]
    rownames(y) <- NULL; y
  }
  c(control, list(scope = "attempts per predictor block per MCMC iteration; Gamma unchanged",
    swap_size = 1L, guided = FALSE, summary = bind(tables), post_burnin = bind(post),
    timing = bind(timing), count_latent_refreshes = refresh,
    count_latent_refresh_policy = "one final conditional draw after all new swaps, before local coefficient MH",
    target_changed = FALSE, prior_changed = FALSE, basis_changed = FALSE,
    uses_R_callbacks = FALSE, state_scope = "fit-owned native state",
    acceptance_denominator = "proposed; skipped attempts are excluded",
    count_updates = "Original knot birth/death or Gibbs updates remain active"))
}
