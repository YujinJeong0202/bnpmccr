.bnpmccr_mprop1_version <- function() "coefficient_local_fixed_knot_mprop1_v1"

.bnpmccr_mprop1_stop <- function(...) stop("MPROP1: ", ..., call. = FALSE)

.bnpmccr_mprop1_control <- function(x = list()) {
  defaults <- list(types = c("negative binomial", "gamma"), steps = 1L,
    step_init = 1, target = 0.25, gain = 0.8, gain_offset = 25,
    gain_power = 0.6, step_min = 1e-6, step_max = 100,
    dimension_constant = 2.38, probes = 7L)
  if (!is.list(x) || (length(x) && (is.null(names(x)) || any(!nzchar(names(x))) ||
                                  anyDuplicated(names(x)))))
    .bnpmccr_mprop1_stop("control must be a named list with unique names.")
  if (length(setdiff(names(x), names(defaults))))
    .bnpmccr_mprop1_stop("unknown control: ", paste(setdiff(names(x), names(defaults)), collapse = ", "))
  z <- utils::modifyList(defaults, x, keep.null = TRUE)
  if (!is.character(z$types) || !length(z$types) || anyNA(z$types) ||
      anyDuplicated(z$types) || any(!z$types %in% c("negative binomial", "gamma", "binomial")))
    .bnpmccr_mprop1_stop("types must select negative binomial, gamma, and/or binomial.")
  for (key in setdiff(names(defaults), "types")) {
    v <- z[[key]]
    if (!is.numeric(v) || length(v) != 1L || !is.finite(v) || v <= 0)
      .bnpmccr_mprop1_stop("control$", key, " must be one positive finite number.")
  }
  for (key in c("steps", "probes")) {
    if (z[[key]] != floor(z[[key]]) || z[[key]] > 100L)
      .bnpmccr_mprop1_stop(key, " must be an integer in 1:100.")
    z[[key]] <- as.integer(z[[key]])
  }
  if (z$target >= 1 || z$gain_power <= 0.5 || z$gain_power > 1 ||
      z$step_min >= z$step_max || z$step_init < z$step_min || z$step_init > z$step_max)
    .bnpmccr_mprop1_stop("invalid target, gain_power, or step-size bounds.")
  z
}

.bnpmccr_mprop1_init <- function(response_type, niter, burnin, n, covariate) {
  method <- getOption("bnpmccr.mprop1.method", "off")
  if (!is.character(method) || length(method) != 1L || is.na(method) ||
      !method %in% c("off", "local"))
    .bnpmccr_mprop1_stop("bnpmccr.mprop1.method must be 'off' or 'local'.")
  ctrl <- .bnpmccr_mprop1_control(getOption("bnpmccr.mprop1.control", list()))
  record <- getOption("bnpmccr.mprop1.record", method != "off")
  if (!is.logical(record) || length(record) != 1L || is.na(record))
    .bnpmccr_mprop1_stop("bnpmccr.mprop1.record must be TRUE or FALSE.")
  s <- new.env(parent = emptyenv())
  s$method <- method; s$control <- ctrl; s$response_type <- as.character(response_type)
  s$niter <- as.integer(niter); s$burnin <- as.integer(burnin); s$n <- as.integer(n)
  s$selected <- which(response_type %in% ctrl$types)
  s$enabled <- seq_along(response_type) %in% s$selected & method == "local"
  s$record <- record
  .bnpmccr_speed1_record_init(s)
  s$log_step <- rep(log(ctrl$step_init), length(response_type))
  s$adapt_count <- integer(length(response_type))
  s$local_count <- integer(length(response_type)); s$local_accept <- integer(length(response_type))
  s$frozen <- if (burnin == 0L || method == "off") s$log_step else rep(NA_real_, length(response_type))
  s$local <- vector("list", if (record && !s$speed1_records && method == "local") niter * length(s$selected) * ctrl$steps else 0L)
  s$joint <- vector("list", if (record && !s$speed1_records) niter * sum(response_type %in% c("gamma", "binomial", "negative binomial")) else 0L)
  s$predictor <- vector("list", if (record && !s$speed1_records) niter * length(s$selected) else 0L)
  s$local_at <- s$joint_at <- s$predictor_at <- 0L
  ordering <- order(covariate, seq_len(n))
  s$probe_rows <- unique(ordering[as.integer(round(seq(1, n, length.out = min(ctrl$probes, n))))])
  s
}

.bnpmccr_mprop1_finish <- function(s) {
  bind <- function(slot, at) .bnpmccr_speed1_collect(s, slot, at)
  freeze_ok <- all(vapply(which(s$enabled), function(k) identical(s$log_step[k], s$frozen[k]), logical(1L)))
  if (!freeze_ok) .bnpmccr_mprop1_stop("local scale was not frozen after burn-in.")
  list(version = .bnpmccr_mprop1_version(), method = s$method, control = s$control,
    enabled_margins = which(s$enabled), selected_margins = s$selected, record = s$record,
    final_step = exp(s$log_step), frozen_step = exp(s$frozen),
    final_log_step_matches_frozen = freeze_ok, adapt_count = s$adapt_count,
    local_proposed = s$local_count, local_accepted = s$local_accept,
    local_trace = bind("local", s$local_at), joint_trace = bind("joint", s$joint_at),
    predictor_trace = bind("predictor", s$predictor_at), probe_rows = s$probe_rows,
    joint_tuning_unchanged = TRUE, coefficient_acceptance_legacy_only = TRUE,
    target_changed = FALSE, transition_changed = s$method == "local",
    update_order = "legacy joint MH -> extra knot birth/death and swaps -> fixed-knot local MH -> final latent refresh",
    metric = "prior + reference marginal Fisher weighted design; independent of current beta and own latent",
    no_posterior_convergence_claim = TRUE)
}

