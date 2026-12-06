.bnpmccr_kswap_init <- function(mprop2, negbin_slope_swap_steps = 0L) {
  steps <- getOption("bnpmccr.knot_swap", FALSE)
  if (is.logical(steps) && length(steps) == 1L && !is.na(steps))
    steps <- if (steps) 5L else 0L
  if (!is.numeric(steps) || length(steps) != 1L || !is.finite(steps) ||
      steps != floor(steps) || steps < 0 || steps > 50)
    stop("bnpmccr.knot_swap must be FALSE, TRUE, or an integer in 0:50.")
  types <- getOption("bnpmccr.knot_swap.types", "gamma")
  if (!is.character(types) || !length(types) || anyNA(types) || anyDuplicated(types) ||
      any(!types %in% c("gamma", "binomial", "negative binomial")))
    stop("Invalid bnpmccr.knot_swap.types.")
  record <- getOption("bnpmccr.knot_swap.record", TRUE)
  if (!is.logical(record) || length(record) != 1L || is.na(record))
    stop("bnpmccr.knot_swap.record must be TRUE or FALSE.")
  s <- new.env(parent = emptyenv())
  s$geometry <- mprop2
  s$steps <- as.integer(steps); s$types <- types; s$record <- record
  s$enabled <- steps > 0 & mprop2$response_type %in% types
  s$steps_by_margin <- as.integer(s$enabled) * as.integer(steps)
  s$block_by_margin <- integer(length(s$enabled)) # 0 = uniform over predictor blocks
  nb <- which(mprop2$response_type == "negative binomial")
  if (negbin_slope_swap_steps > 0L) {
    s$types <- unique(c(s$types, "negative binomial"))
    s$enabled[nb] <- TRUE
    s$steps_by_margin[nb] <- as.integer(negbin_slope_swap_steps)
    s$block_by_margin[nb] <- 2L
  }
  s$intercept_extra_steps <- integer(length(s$enabled))
  gi <- mprop2$gamma_intercept_extra
  if(!is.null(gi) && gi$swap_steps>0L) {
    at <- which(mprop2$response_type=="gamma")
    s$enabled[at] <- TRUE
    s$intercept_extra_steps[at] <- gi$swap_steps
  }
  s$scheduled <- s$skipped <- s$proposed <- s$accepted <- integer(length(s$enabled))
  s$at <- 0L
  s$trace <- vector("list", if (record) mprop2$niter * sum(s$steps_by_margin + s$intercept_extra_steps) else 0L)
  s
}

.bnpmccr_kswap_finish <- function(s) {
  list(version = "count_preserving_projection_swap_v1", steps = s$steps, types = s$types,
       enabled_margins = which(s$enabled), steps_by_margin = s$steps_by_margin,
       block_by_margin = s$block_by_margin, intercept_extra_steps = s$intercept_extra_steps,
       scheduled = s$scheduled, skipped = s$skipped,
       proposed = s$proposed, accepted = s$accepted,
       trace = if (s$at) do.call(rbind, s$trace[seq_len(s$at)]) else data.frame(),
       target_changed = FALSE, prior_changed = FALSE, basis_changed = FALSE,
       update_order = "legacy -> birth/death -> swap -> local coefficient MH",
       selection = "uniform predictor block, active knot and inactive knot; symmetric",
       jacobian = "log(residual_norm_removed) - log(residual_norm_added)",
       interpretation = "relocation on the existing fixed candidate grid; count unchanged")
}

