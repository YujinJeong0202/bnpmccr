.bnpmccr_gamma_guided_version <- function() "gamma_only_guided_swap_v2"

.bnpmccr_gamma_guided_control <- function(enabled = FALSE, swap_steps = 3L, guided_steps = 3L) {
  if (!is.logical(enabled) || length(enabled) != 1L || is.na(enabled))
    stop("gamma_guided_swap must be TRUE or FALSE.", call. = FALSE)
  if (!is.numeric(swap_steps) || length(swap_steps) != 1L ||
      !is.finite(swap_steps) || swap_steps != floor(swap_steps) ||
      swap_steps < 0 || swap_steps > 50)
    stop("gamma_swap_steps must be an integer in 0:50.", call. = FALSE)
  if (!is.numeric(guided_steps) || length(guided_steps) != 1L ||
      !is.finite(guided_steps) || guided_steps != floor(guided_steps) ||
      guided_steps < 0 || guided_steps > 20)
    stop("gamma_guided_steps must be an integer in 0:20.", call. = FALSE)
  list(version = .bnpmccr_gamma_guided_version(), enabled = enabled,
       guided_steps = as.integer(guided_steps),
       swap_steps = as.integer(swap_steps),
       effective_swap_steps = if (enabled) as.integer(swap_steps) else 0L,
       scope = "Gamma responses only; uniformly chosen predictor block per attempt",
       target_changed = FALSE, prior_changed = FALSE)
}

.bnpmccr_gamma_guided_options <- function(control) {
  list(bnpmccr.gamma_guided_swap = control$enabled,
       bnpmccr.gamma_swap_steps = control$swap_steps,
       bnpmccr.gamma_guided_steps = control$guided_steps,
       bnpmccr.birth_death.steps = max(1L, control$guided_steps),
       bnpmccr.birth_death = if (control$enabled) "guided" else "legacy",
       bnpmccr.birth_death.types = "gamma",
       bnpmccr.birth_death.guided_probability = 1,
       bnpmccr.knot_swap = control$effective_swap_steps,
       bnpmccr.knot_swap.types = "gamma")
}

.bnpmccr_gamma_guided_check_state <- function(control, mprop2) {
  if (!control$enabled) return(invisible(TRUE))
  gamma <- which(mprop2$response_type == "gamma")
  if (!length(gamma))
    stop("gamma_guided_swap=TRUE requires a Gamma response.", call. = FALSE)
  if (!all(mprop2$enabled[gamma]) || !length(mprop2$optional))
    stop("gamma_guided_swap=TRUE requires extra Gamma knot updates and optional knots; use mh_updates=c(3L, 3L) and num_basis>=3.",
         call. = FALSE)
  invisible(TRUE)
}

.bnpmccr_gamma_guided_summary <- function(mprop1, mprop2, swap) {
  z <- .bnpmccr_mh_updates_summary(mprop1, mprop2)
  guided <- mprop2$enabled & mprop2$response_type %in% mprop2$birth_death$types &
    mprop2$birth_death$method == "guided"
  z$birth_death_method <- ifelse(z$knot_steps == 0L, "off", ifelse(guided, "guided", "legacy"))
  z$guided_proposed <- as.integer(guided) * mprop2$proposed
  if (!is.null(mprop2$count_guided)) {
    cg <- mprop2$count_guided$steps_by_margin > 0L & mprop2$enabled
    z$birth_death_method[cg] <- "guided"
    z$guided_proposed[cg] <- mprop2$proposed[cg]
  }
  if (isTRUE(mprop2$negbin_slope_guided)) {
    nb <- which(mprop2$response_type == "negative binomial")
    z$birth_death_method[nb] <- "guided_slope_only"
    bd <- if (!is.null(mprop2$bd_at) && mprop2$bd_at > 0L)
      .bnpmccr_speed1_collect(mprop2, "bd", mprop2$bd_at) else data.frame()
    z$guided_proposed[nb] <- vapply(nb, function(k)
      if (nrow(bd)) sum(bd$margin == k & bd$predictor_block == 2L) else 0L, numeric(1L))
  }
  z$swap_steps <- swap$steps_by_margin + swap$intercept_extra_steps
  z$swap_scheduled <- swap$scheduled
  z$swap_skipped <- swap$skipped
  z$swap_proposed <- swap$proposed
  z$swap_accepted <- swap$accepted
  z
}

