.bnpmccr_psbprop1_version <- function() "membership_collapsed_psbp_psbprop1_v1"

.bnpmccr_psbprop1_control <- function(x = list()) {
  defaults <- list(every = 5L, steps = 1L, block_size = 2L,
    rho_init = 0.05, target = 0.25, gain = 0.8, gain_offset = 25,
    gain_power = 0.6, rho_min = 1e-5, rho_max = 0.95,
    model_steps = 1L, model_prior_probability = 0.3,
    model_scale = 1, model_prior_mix = 0.1, factor_cache = 32L,
    probes = 7L, record_every = 5L)
  if (!is.list(x) || (length(x) && (is.null(names(x)) ||
      any(!nzchar(names(x))) || anyDuplicated(names(x)))))
    stop("PSBPROP1 control must be a named list.", call. = FALSE)
  unknown <- setdiff(names(x), names(defaults))
  if (length(unknown)) stop("Unknown PSBPROP1 control: ", paste(unknown, collapse = ", "))
  defaults[names(x)] <- x
  d <- defaults
  scalar <- function(v) is.numeric(v) && length(v) == 1L && is.finite(v)
  for (nm in names(d)) if (!scalar(d[[nm]])) stop("Invalid PSBPROP1 control: ", nm)
  for (nm in c("every", "steps", "block_size", "factor_cache", "probes", "record_every")) {
    if (d[[nm]] < 1 || d[[nm]] != floor(d[[nm]]) || d[[nm]] > 1e6)
      stop("PSBPROP1 requires a positive integer: ", nm)
    d[[nm]] <- as.integer(d[[nm]])
  }
  if (d$model_steps < 0 || d$model_steps > 100 || d$model_steps != floor(d$model_steps))
    stop("model_steps must be an integer in 0:100.")
  d$model_steps <- as.integer(d$model_steps)
  if (!(0 < d$rho_min && d$rho_min <= d$rho_init && d$rho_init <= d$rho_max && d$rho_max < 1))
    stop("Require 0 < rho_min <= rho_init <= rho_max < 1.")
  if (d$target <= 0 || d$target >= 1 || d$gain <= 0 || d$gain_offset <= 0 ||
      d$gain_power <= 0.5 || d$gain_power > 1 || d$model_scale <= 0)
    stop("Invalid PSBPROP1 scale/adaptation controls.")
  if (d$model_prior_probability <= 0 || d$model_prior_probability > 1 ||
      d$model_prior_mix <= 0 || d$model_prior_mix >= 1)
    stop("Invalid PSBPROP1 model proposal mixture probabilities.")
  d
}

.bnpmccr_psbprop1_init <- function(B, H, S, burnin, omega, covariate) {
  e <- new.env(parent = emptyenv())
  method <- getOption("bnpmccr.psbprop1.method", "collapsed")
  if (!is.character(method) || length(method) != 1L || is.na(method) ||
      !method %in% c("off", "collapsed")) stop("Invalid bnpmccr.psbprop1.method.")
  e$method <- method; e$enabled <- identical(method, "collapsed") && H > 1L
  e$control <- .bnpmccr_psbprop1_control(getOption("bnpmccr.psbprop1.control", list()))
  e$record <- isTRUE(getOption("bnpmccr.psbprop1.record", e$enabled))
  .bnpmccr_speed1_record_init(e)
  if (!is.numeric(omega) || length(omega) != 1L || !is.finite(omega) || omega <= 0 || omega >= 1)
    stop("Invalid PSBP knot prior parameter.")
  e$B <- B; e$H <- as.integer(H); e$p <- ncol(B); e$n <- nrow(B)
  e$S <- S; e$burnin <- burnin; e$omega <- omega
  e$cache <- new.env(hash = TRUE, parent = emptyenv()); e$cache_order <- character()
  e$factor_hits <- e$factor_misses <- 0L
  e$logrho <- log(e$control$rho_init); e$adapt_count <- 0L
  e$frozen <- NULL; e$attempts <- list(); e$trace_count <- 0L; e$cycles <- list()
  e$record_idx <- 0L; e$weights <- e$mixture <- e$states <- list()
  ord <- order(as.numeric(covariate))
  probe_idx <- unique(as.integer(round(seq(1, length(ord), length.out = min(e$n, e$control$probes)))))
  e$probe_rows <- ord[probe_idx]
  e$probe_t <- as.numeric(covariate[e$probe_rows])
  e$due <- FALSE
  e
}

.bnpmccr_psbprop1_finish <- function(e) {
  bind <- function(slot) .bnpmccr_speed1_collect(e, slot)
  list(version = .bnpmccr_psbprop1_version(), method = e$method, enabled = e$enabled,
    control = e$control, niter = e$S, burnin = e$burnin,
    probe_rows = e$probe_rows, probe_t = e$probe_t,
    final_rho = exp(e$logrho), adaptation_count = e$adapt_count,
    rho_frozen = is.null(e$frozen) || identical(e$logrho,e$frozen),
    factor_hits = e$factor_hits, factor_misses = e$factor_misses,
    trace = bind("attempts"), cycle_trace = bind("cycles"), weight_trace = bind("weights"),
    mixture_trace = bind("mixture"), state_trace = bind("states"),
    note = "Labels and z_star marginalized only in added moves; both resampled before use. Full H weights, not selected/relabelled weights.")
}

