.bnpmccr_psbprop2_version <- function() "adjacent_joint_order_psbprop2_v1"

.bnpmccr_psbprop2_control <- function(x = list()) {
  d <- list(every = 5L, steps = 1L, transport_probability = 0.8,
    proposal_scale = 1, prior_mix = 0.1, factor_cache = 32L,
    probes = 7L, record_every = 5L)
  if (!is.list(x) || (length(x) && (is.null(names(x)) ||
      any(!nzchar(names(x))) || anyDuplicated(names(x)))))
    stop("PSBPROP2 control must be a named list.", call. = FALSE)
  bad <- setdiff(names(x), names(d))
  if (length(bad)) stop("Unknown PSBPROP2 control: ", paste(bad, collapse = ", "))
  d[names(x)] <- x
  for (nm in names(d)) if (!is.numeric(d[[nm]]) || length(d[[nm]]) != 1L ||
      !is.finite(d[[nm]])) stop("Invalid PSBPROP2 control: ", nm)
  for (nm in c("every", "steps", "factor_cache", "probes", "record_every")) {
    if (d[[nm]] < 1 || d[[nm]] > 1e6 || d[[nm]] != floor(d[[nm]]))
      stop("PSBPROP2 requires a positive integer: ", nm)
    d[[nm]] <- as.integer(d[[nm]])
  }
  if (d$transport_probability < 0 || d$transport_probability > 1 ||
      d$proposal_scale <= 0 || d$prior_mix < 0 || d$prior_mix >= 1)
    stop("Invalid PSBPROP2 proposal scale or mixture probabilities.")
  d
}

.bnpmccr_psbprop2_init <- function(B, H, S, burnin, omega, covariate) {
  method <- getOption("bnpmccr.psbprop2.method", "adjacent")
  if (!is.character(method) || length(method) != 1L || is.na(method) ||
      !method %in% c("off", "adjacent")) stop("Invalid bnpmccr.psbprop2.method.")
  e <- new.env(parent = emptyenv())
  e$method <- method; e$enabled <- identical(method, "adjacent") && H >= 3L
  e$control <- .bnpmccr_psbprop2_control(getOption("bnpmccr.psbprop2.control", list()))
  e$record <- isTRUE(getOption("bnpmccr.psbprop2.record", e$enabled))
  .bnpmccr_speed1_record_init(e)
  if (!is.matrix(B) || !is.numeric(B) || !nrow(B) || !ncol(B) ||
      any(!is.finite(B)) || length(covariate) != nrow(B) ||
      any(!is.finite(covariate)) || !is.finite(omega) || omega <= 0 || omega >= 1)
    stop("Invalid PSBPROP2 design or knot prior.")
  e$B <- B; e$n <- nrow(B); e$p <- ncol(B); e$H <- as.integer(H)
  e$S <- S; e$burnin <- burnin; e$omega <- omega
  e$cache <- new.env(hash = TRUE, parent = emptyenv()); e$cache_order <- character()
  e$factor_hits <- e$factor_misses <- 0L
  e$attempts <- e$cycles <- e$states <- e$probits <- list()
  e$ids <- seq_len(H) # diagnostic lineage of covariance blocks, NOT true labels
  e$last_iteration <- 0L
  ord <- order(as.numeric(covariate))
  ii <- unique(as.integer(round(seq(1, e$n, length.out = min(e$n, e$control$probes)))))
  e$probe_rows <- ord[ii]; e$probe_t <- as.numeric(covariate[e$probe_rows])
  e
}

.bnpmccr_psbprop2_finish <- function(e) {
  bind <- function(slot) .bnpmccr_speed1_collect(e, slot)
  list(version = .bnpmccr_psbprop2_version(), method = e$method, enabled = e$enabled,
    control = e$control, niter = e$S, burnin = e$burnin,
    eligible_pairs = if(e$H >= 3L) cbind(left = seq_len(e$H - 2L), right = 2:(e$H - 1L)) else matrix(integer(), 0L, 2L),
    residual_component_excluded = e$H, prior_changed = FALSE,
    target_changed = FALSE, transition_changed = e$enabled,
    probe_rows = e$probe_rows, probe_t = e$probe_t, final_lineages = e$ids,
    factor_hits = e$factor_hits, factor_misses = e$factor_misses,
    trace = bind("attempts"), cycle_trace = bind("cycles"),
    state_trace = bind("states"), probit_trace = bind("probits"),
    note = paste("Adjacent real-stick/atom MH; full priors and both Gaussian-mixture proposal densities.",
      "The true order is not imposed. Covariance lineage is only a swap-tracking token, not a true-component label.",
      "Ordinary R updates and empty-component prior redraws do not reset these diagnostic tokens.",
      "Immediately redraw allocations and stick auxiliaries before use; inherited kernels retained."))
}

