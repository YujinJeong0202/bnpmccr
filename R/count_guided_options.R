.bnpmccr_count_guided_control <- function(steps = FALSE, response_type) {
  families <- c("binomial", "negative binomial")
  if (is.logical(steps) && length(steps) == 1L && !is.na(steps))
    steps <- if (steps) 3L else 0L
  if (!is.numeric(steps) || !length(steps) || any(!is.finite(steps)) ||
      any(steps != floor(steps) | steps < 0 | steps > 20))
    stop("count_guided_steps must be FALSE, TRUE, or integers in 0:20.", call. = FALSE)
  if (is.null(names(steps))) {
    if (length(steps) != 1L)
      stop("Name multiple counts 'binomial' and/or 'negative binomial'.", call. = FALSE)
    by_family <- setNames(rep(as.integer(steps), 2L), families)
  } else {
    if (anyNA(names(steps)) || anyDuplicated(names(steps)) ||
        any(!names(steps) %in% families))
      stop("count_guided_steps names must be 'binomial' or 'negative binomial'.", call. = FALSE)
    by_family <- setNames(integer(2L), families)
    by_family[names(steps)] <- as.integer(steps)
  }
  by_margin <- unname(by_family[match(response_type, families)])
  by_margin[is.na(by_margin)] <- 0L
  list(version = "native_count_guided_by_family_v1_20261029",
    steps_by_family = by_family, steps_by_margin = as.integer(by_margin),
    response_type = response_type, target_changed = FALSE, prior_changed = FALSE,
    basis_changed = FALSE, likelihood_approximation = FALSE,
    scope = "Replaces extra RJ knot attempts only; uniformly choose one predictor block per attempt. Coefficient MH and per-block swaps are unchanged.",
    proposal = "Existing common-smaller-model local quadratic auxiliary plus prior mixture; exact likelihood, prior, selection and Jacobian MH correction.",
    zero_means = "Keep the existing extra knot kernel and its mh_updates repeat count.")
}
