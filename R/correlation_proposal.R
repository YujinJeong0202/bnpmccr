.bnpmccr_rprop1_version <- function() "correlation_local_iw_adapt_rprop1_v1"

.bnpmccr_rprop1_control <- function(H, m, niter, burnin,
                                   method = getOption("bnpmccr.rprop1.method", "adaptive_local"),
                                   settings = getOption("bnpmccr.rprop1.control", list()),
                                   record = getOption("bnpmccr.rprop1.record", TRUE)) {
  if (!is.character(method) || length(method) != 1L || is.na(method) ||
      !method %in% c("scatter", "local", "adaptive_local"))
    stop("bnpmccr.rprop1.method must be scatter, local, or adaptive_local.", call. = FALSE)
  if (!is.list(settings) || (length(settings) &&
      (is.null(names(settings)) || any(!nzchar(names(settings))) || anyDuplicated(names(settings)))))
    stop("bnpmccr.rprop1.control must be a uniquely named list.", call. = FALSE)
  defaults <- list(target = 0.25, initial_multiplier = 1,
                   min_multiplier = 0.001, max_multiplier = 1e5,
                   gain = 0.8, decay = 0.6, time_scale = 25)
  bad <- setdiff(names(settings), names(defaults))
  if (length(bad)) stop("Unknown RPROP1 control: ", paste(bad, collapse = ", "), call. = FALSE)
  for (key in names(settings)) defaults[[key]] <- settings[[key]]
  scalar <- function(x) is.numeric(x) && length(x) == 1L && is.finite(x)
  for (key in setdiff(names(defaults), "initial_multiplier"))
    if (!scalar(defaults[[key]])) stop("RPROP1 control ", key, " must be a finite scalar.", call. = FALSE)
  if (defaults$target <= 0 || defaults$target >= 1 || defaults$gain <= 0 ||
      defaults$decay <= 0.5 || defaults$decay > 1 || defaults$time_scale <= 0 ||
      defaults$min_multiplier <= 0 || defaults$max_multiplier < defaults$min_multiplier)
    stop("Invalid RPROP1 target/gain/decay/multiplier bounds.", call. = FALSE)
  if (!is.numeric(defaults$initial_multiplier) ||
      !length(defaults$initial_multiplier) %in% c(1L, H) ||
      any(!is.finite(defaults$initial_multiplier)) ||
      any(defaults$initial_multiplier < defaults$min_multiplier) ||
      any(defaults$initial_multiplier > defaults$max_multiplier))
    stop("initial_multiplier must have length 1 or H and be inside its bounds.", call. = FALSE)
  if (!is.logical(record) || length(record) != 1L || is.na(record))
    stop("bnpmccr.rprop1.record must be TRUE or FALSE.", call. = FALSE)
  if (any(!is.finite(c(H, m, niter, burnin))) || H < 1 || m < 1 || niter < 1 ||
      burnin < 0 || burnin >= niter || any(c(H, m, niter, burnin) != floor(c(H, m, niter, burnin))))
    stop("Invalid fit dimensions for RPROP1.", call. = FALSE)
  if (record && as.double(H) * niter > 2e6)
    stop("RPROP1 detailed trace would exceed 2 million rows; set bnpmccr.rprop1.record=FALSE.", call. = FALSE)
  e <- new.env(parent = emptyenv())
  e$method <- method; e$settings <- defaults; e$H <- H; e$m <- m
  e$niter <- niter; e$burnin <- burnin; e$record <- record
  e$log_multiplier <- log(rep(defaults$initial_multiplier, length.out = H))
  e$initial_multiplier <- exp(e$log_multiplier)
  e$adaptation_updates <- integer(H)
  e$bound_hits <- integer(H)
  e$frozen <- FALSE; e$frozen_log_multiplier <- NULL
  e$observations <- integer(H)
  fields <- c("iteration", "component", "n_h", "nu", "multiplier_before",
              "accepted", "proposed", "exact_prior_draw", "acceptance_probability",
              "log_ratio", "log_likelihood", "log_prior", "log_proposal",
              "proposal_jump_sq", "accepted_jump_sq", "adapt_gain", "multiplier_after")
  .bnpmccr_speed1_record_init(e)
  e$speed1_trace_fields <- fields
  e$trace <- if (record && !e$speed1_records) matrix(NA_real_, niter * H, length(fields),
                               dimnames = list(NULL, fields)) else NULL
  e
}

.bnpmccr_rprop1_freeze <- function(control, iteration) {
  if (iteration > control$burnin) {
    if (!control$frozen) {
      control$frozen_log_multiplier <- control$log_multiplier
      control$frozen <- TRUE
    }
    if (!identical(control$log_multiplier, control$frozen_log_multiplier,
                   num.eq = FALSE, single.NA = FALSE))
      stop("RPROP1 tuning changed after burn-in.", call. = FALSE)
  }
  invisible(NULL)
}

.bnpmccr_rprop1_finish <- function(control) {
  .bnpmccr_rprop1_freeze(control, control$niter)
  if (any(control$observations != control$niter))
    stop("RPROP1 component trace is incomplete.", call. = FALSE)
  tr <- if (!control$record) NULL else if (control$speed1_records)
    .bnpmccr_speed1_collect(control, "trace", control$niter * control$H) else as.data.frame(control$trace)
  if (!is.null(tr)) tr$phase <- ifelse(tr$iteration <= control$burnin, "burnin", "sampling")
  list(version = .bnpmccr_rprop1_version(), method = control$method,
       correlation_proposal_changed = control$method != "scatter", target_changed = FALSE,
       prior_and_target = "unchanged C1 IW_kappa(I)(Sigma) times fixed-standard-latent Gaussian likelihood",
       proposal = if (control$method == "scatter") "legacy scatter IW" else
         "IW_nu((nu-m-1)*Sigma_current); existing C1 forward/reverse density",
       settings = control$settings, n_steps = 1L, burnin = control$burnin,
       adaptation_only_during_burnin = TRUE, adaptation_frozen = control$frozen,
       final_multiplier = exp(control$log_multiplier),
       # Frozen tuning multiplier, not a constant df: n_h remains a valid
       # conditioning input and may change when membership changes.
       df_rule = if (control$method == "scatter") "kappa + n_h" else
         "m+1+max(4,max(n_h,m+2)*frozen_multiplier_h)",
       adaptation_updates = control$adaptation_updates, bound_hits = control$bound_hits,
       final_log_multiplier_matches_frozen = identical(control$log_multiplier, control$frozen_log_multiplier),
       trace = tr,
       note = "Acceptance target 0.25 is a tuning choice, not a claim of optimality or convergence.")
}

