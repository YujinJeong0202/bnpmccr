.bnpmccr_bd_control <- function() {
  method <- getOption("bnpmccr.birth_death", "legacy")
  if (!is.character(method) || length(method) != 1L || is.na(method) ||
      !method %in% c("legacy", "balanced", "guided", "mixed"))
    stop("bnpmccr.birth_death must be legacy, balanced, guided or mixed.")
  types <- getOption("bnpmccr.birth_death.types", "gamma")
  if (!is.character(types) || !length(types) || anyNA(types) || anyDuplicated(types) ||
      any(!types %in% c("gamma", "binomial", "negative binomial")))
    stop("Invalid bnpmccr.birth_death.types.")
  probability <- getOption("bnpmccr.birth_death.guided_probability", 0.8)
  if (!is.numeric(probability) || length(probability) != 1L ||
      !is.finite(probability) || probability < 0 || probability > 1)
    stop("bnpmccr.birth_death.guided_probability must be in [0,1].")
  steps <- getOption("bnpmccr.birth_death.steps", NULL)
  if (!is.null(steps) && (!is.numeric(steps) || length(steps) != 1L ||
      !is.finite(steps) || steps != floor(steps) || steps < 1 || steps > 20))
    stop("bnpmccr.birth_death.steps must be NULL or an integer in 1:20.")
  list(method = method, types = types, guided_probability = probability,
       steps = if (is.null(steps)) NULL else as.integer(steps))
}

.bnpmccr_bd_finish <- function(s) {
  ctrl <- s$birth_death
  list(version = "balanced_common_model_guided_mixture_rj_v2", method = ctrl$method,
    types = ctrl$types, guided_probability = ctrl$guided_probability, steps = ctrl$steps,
    mixture = if (ctrl$method == "mixed") "fixed probability mixture of complete MH kernels" else "none",
    target_changed = FALSE, prior_changed = FALSE,
    basis_changed = FALSE, likelihood_approximation = FALSE,
    proposal_uses_local_quadratic = ctrl$method == "guided" ||
      (ctrl$method == "mixed" && ctrl$guided_probability > 0),
    count = if (is.null(s$bd_at)) 0L else s$bd_at,
    trace = if (is.null(s$bd_at)) data.frame() else .bnpmccr_speed1_collect(s, "bd", s$bd_at),
    selection = "uniform block; balanced legal birth/death; uniform candidate in selected pool",
    auxiliary = "normal mixture; guided normal anchored at common smaller model; original prior mixture retained",
    jacobian = "birth -log(residual norm); death +log(residual norm)")
}

