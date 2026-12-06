.bnpmccr_as_matrix <- function(x) {
  if (is.data.frame(x)) {
    x <- as.matrix(x)
  }
  if (is.vector(x)) {
    x <- matrix(x, ncol = 1L)
  }
  if (!is.matrix(x)) {
    stop("Input must be coercible to a matrix.", call. = FALSE)
  }
  storage.mode(x) <- "double"
  x
}

.bnpmccr_scale_nonbinary <- function(x) {
  out <- x
  for (j in seq_len(ncol(out))) {
    vals <- unique(stats::na.omit(out[, j]))
    if (length(vals) != 2L) {
      out[, j] <- as.numeric(base::scale(out[, j]))
    }
  }
  out
}

.bnpmccr_center_columns <- function(x) {
  sweep(x, 2L, colMeans(x), FUN = "-")
}

.bnpmccr_require_backend <- function() {
  if (!identical(nativeSamplerVersion(), "native_esjd_weight_block_v1_20261106"))
    stop("Reinstall the complete bnpmccr source package in a fresh R session.", call. = FALSE)
  invisible(TRUE)
}

fit_bnpmccr <- function(
    Y,
    covT,
    predX,
    responseType,
    niter,
    burnin,
    tau = 1,
    nTrial = NULL,
    negBinomParInit = NULL,
    AlphaInit = NULL,
    mean_alpha = 1,
    std = TRUE,
    num_basis,
    initH = 10,
    num_basis2 = 10,
    tau2 = 10,
    sdbeta1 = 0.1,
    initAlpha = 1e10,
    gaussian_variance_prior_eps = 0.001,
    log_additional_param_prior_sd = 1000,
    ordinal_threshold_prior_sd = 1000,
    adapt_ordinal_cutpoint_proposals = TRUE,
    ordinal_cutpoint_adapt_batch = 50L,
    ordinal_cutpoint_adapt_delay = 300L,
    ordinal_cutpoint_proposal_sd_init = sqrt(0.1),
    ordinal_cutpoint_target_accept = 0.30,
    ordinal_cutpoint_accept_tol = 0.05,
    ordinal_cutpoint_adapt_log_step = 0.05,
    ordinal_cutpoint_min_proposal_sd = 0.01,
    ordinal_cutpoint_max_proposal_sd = 2,
    adapt_additional_params = TRUE,
    additional_param_adapt_batch = 50L,
    additional_param_adapt_delay = 300L,
    gamma_additional_proposal_sd_init = 0.2,
    negbin_additional_proposal_sd_init = 0.05,
    gamma_additional_target_accept = 0.35,
    negbin_additional_target_accept = 0.35,
    additional_param_accept_tol = 0.05,
    additional_param_adapt_log_step = 0.1,
    additional_param_min_proposal_sd = 0.01,
    additional_param_max_proposal_sd = 2,
    joint_esjd_control = list(),
    weight_block_control = list(),
    adapt_coefficient_proposals = FALSE,
    coefficient_adapt_batch = 50L,
    coefficient_adapt_delay = 300L,
    coefficient_adapt_log_step = 0.05,
    coefficient_proposal_var_min = 0,
    binomial_coefficient_proposal_var_min = NULL,
    coefficient_proposal_var_max = 10,
    gamma_coefficient_proposal_var_init = 1.5,
    binomial_coefficient_proposal_var_init = 1.4,
    negbin_coefficient_proposal_var_init = 4,
    gamma_coefficient_target_accept = 0.20,
    gamma_coefficient_accept_tol = c(0.02, 0.05),
    binomial_coefficient_target_accept = 0.07,
    binomial_coefficient_accept_tol = c(0.03, 0.03),
    negbin_coefficient_target_accept = 0.04,
    negbin_coefficient_accept_tol = c(0.01, 0.03),
    negbin_coefficient_proposal_var_reset = NULL,
    omegaM = 0.1,
    omegaC = 0.1,
    verbose = interactive(),
    progress_every = 100L,
    keep_burnin = TRUE,
    mh_updates = c(coefficient = 3L, knot = 3L),
    gamma_guided_swap = any(responseType == "gamma") && num_basis >= 3L &&
      (is.null(mh_updates) || .bnpmccr_mh_updates_steps(mh_updates)[["knot"]] > 0L),
    gamma_swap_steps = 0L,
    gamma_guided_steps = if (is.null(mh_updates)) 3L else .bnpmccr_mh_updates_steps(mh_updates)[["knot"]],
    gaussian_dense_start = TRUE,
    threads = 2L,
    negbin_slope_guided = FALSE,
    negbin_slope_swap_steps = 0L,
    marginal_swap_steps = 3L,
    marginal_swap_verify = FALSE,
    gaussian_bridge_steps = if (any(responseType == "Gaussian") && num_basis >= 3L) 1L else 0L,
    gaussian_bridge_inner = 3L,
    gaussian_bridge_every = 1L,
    gaussian_bridge_blocks = NULL,
    gaussian_bridge_verify = FALSE,
    gaussian_bridge_record = TRUE,
    gaussian_tempered_steps = if (any(responseType == "Gaussian") && num_basis >= 3L) 1L else 0L,
    gaussian_tempered_every = 1L,
    gaussian_tempered_temperatures = c(1, 1.5, 2.5, 4),
    gaussian_tempered_inner = 3L,
    gaussian_tempered_blocks = NULL,
    gaussian_tempered_verify = FALSE,
    gaussian_tempered_record = TRUE,
    gaussian_bridge_probability = if (gaussian_bridge_steps == 1L && gaussian_tempered_steps == 1L) 0.5 else NULL,
    count_guided_steps = if (is.null(mh_updates)) 3L else .bnpmccr_mh_updates_steps(mh_updates)[["knot"]],
    gamma_intercept_updates = FALSE,
    gamma_tempered_control = TRUE,
    binomial_coefficient_kernel = c("legacy", "mala"),
    binomial_mala_control = list(),
    marginal_coefficient_kernel = c("legacy", "mala"),
    marginal_mala_control = list(),
    gaussian_latent_transport = FALSE
){

  if (!is.numeric(threads) || length(threads) != 1L || is.na(threads) ||
      !is.finite(threads) || threads != floor(threads) || threads < 1L || threads > 8L)
    stop("threads must be an integer in 1:8.", call. = FALSE)
  previous_threads <- options(bnpmccr.opt11.threads = as.integer(threads))
  on.exit(options(previous_threads), add = TRUE)
  if (identical(RNGkind()[1L], "user-supplied"))
    stop("The native sampler requires a built-in R RNG.", call. = FALSE)

  # Scope the convenience override to this fit, including the error path.
  # NULL leaves the uploaded sampler's low-level defaults untouched.
  mh_update_setting <- mh_updates
  if (!is.logical(gaussian_dense_start) || length(gaussian_dense_start) != 1L ||
      is.na(gaussian_dense_start))
    stop("gaussian_dense_start must be TRUE or FALSE.", call. = FALSE)
  mh_override <- .bnpmccr_mh_updates_options(mh_update_setting)
  if (length(mh_override)) {
    mh_previous_options <- options(mh_override)
    on.exit(options(mh_previous_options), add = TRUE)
  }
  gamma_moves <- .bnpmccr_gamma_guided_control(gamma_guided_swap, gamma_swap_steps, gamma_guided_steps)
  if (!identical(gamma_intercept_updates, FALSE) && !identical(as.numeric(gamma_intercept_updates), c(0, 0)))
    stop("Gamma-intercept-only extra updates were removed from this release. Use mh_updates for common local/guided updates.")
  if (gamma_swap_steps != 0L)
    stop("Gamma-only extra swaps are disabled in this release; use common guided knot updates.")
  gamma_intercept_control <- .bnpmccr_gamma_intercept_control(gamma_intercept_updates,responseType,gamma_moves)
  if(!exists("nativeGammaInterceptExtraVersion",mode="function") ||
     !identical(nativeGammaInterceptExtraVersion(),gamma_intercept_control$version))
    stop("Reinstall the native Gamma intercept experiment patch in a fresh R session.",call.=FALSE)
  gamma_previous_options <- options(.bnpmccr_gamma_guided_options(gamma_moves))
  on.exit(options(gamma_previous_options), add = TRUE)
  if (!is.logical(negbin_slope_guided) || length(negbin_slope_guided) != 1L ||
      is.na(negbin_slope_guided))
    stop("negbin_slope_guided must be TRUE or FALSE.", call. = FALSE)
  if (!is.numeric(negbin_slope_swap_steps) || length(negbin_slope_swap_steps) != 1L ||
      !is.finite(negbin_slope_swap_steps) || negbin_slope_swap_steps != floor(negbin_slope_swap_steps) ||
      negbin_slope_swap_steps < 0 || negbin_slope_swap_steps > 50)
    stop("negbin_slope_swap_steps must be an integer in 0:50.", call. = FALSE)
  if (negbin_slope_guided || negbin_slope_swap_steps > 0) {
    if (!any(responseType == "negative binomial") || num_basis < 3L ||
        ncol(.bnpmccr_as_matrix(predX)) < 1L)
      stop("Negbin slope moves require a negative binomial response, a predictor, and num_basis >= 3.")
  }
  count_guided_control <- .bnpmccr_count_guided_control(count_guided_steps, responseType)
  if (negbin_slope_guided && any(count_guided_control$steps_by_margin[responseType == "negative binomial"] > 0L))
    stop("Choose count_guided_steps or the legacy negbin_slope_guided option, not both.", call. = FALSE)
  .bnpmccr_require_backend()
  if (!exists("nativeCountGuidedVersion", mode = "function") ||
      !identical(nativeCountGuidedVersion(), count_guided_control$version))
    stop("Reinstall the count-guided native patch in a fresh R session.", call. = FALSE)
  if (!identical(nativeMarginalSwapVersion(), "native_marginal_single_swap_v1_20261028"))
    stop("Reinstall the native marginal-swap patch in a fresh R session.", call. = FALSE)
  marginal_swap_control <- .bnpmccr_marginal_swap_control(
    marginal_swap_steps, responseType, marginal_swap_verify)
  if (negbin_slope_swap_steps > 0L &&
      any(marginal_swap_control$steps_by_margin[responseType == "negative binomial"] > 0L))
    stop("Use either marginal_swap_steps for negative binomial or negbin_slope_swap_steps, not both.", call. = FALSE)
  gaussian_bridge_control <- .bnpmccr_gaussian_bridge_control(
    gaussian_bridge_steps, gaussian_bridge_inner, gaussian_bridge_every,
    gaussian_bridge_blocks, gaussian_bridge_verify, gaussian_bridge_record,
    ncol(.bnpmccr_as_matrix(predX)) + 1L)
  if (!identical(nativeGaussianBridgeVersion(), gaussian_bridge_control$version))
    stop("Reinstall the native Gaussian bridge patch in a fresh R session.", call. = FALSE)
  gaussian_tempered_control <- .bnpmccr_gaussian_tempered_control(
    gaussian_tempered_steps, gaussian_tempered_every, gaussian_tempered_temperatures,
    gaussian_tempered_inner, gaussian_tempered_blocks, gaussian_tempered_verify,
    gaussian_tempered_record, ncol(.bnpmccr_as_matrix(predX)) + 1L)
  if (!identical(nativeGaussianTemperedVersion(), gaussian_tempered_control$version))
    stop("Reinstall the native Gaussian tempered-knot patch in a fresh R session.", call. = FALSE)
  gaussian_mixture_control <- .bnpmccr_gaussian_mixture_control(
    gaussian_bridge_probability, gaussian_bridge_control, gaussian_tempered_control)
  gamma_tempered_state <- .bnpmccr_gamma_tempered_state(
    gamma_tempered_control,responseType,ncol(.bnpmccr_as_matrix(predX))+1L,burnin)
  if (!identical(nativeGaussianMixtureVersion(), gaussian_mixture_control$version))
    stop("Reinstall the native Gaussian knot-mixture patch in a fresh R session.", call. = FALSE)
  if (gaussian_mixture_control$enabled && !any(responseType == "Gaussian"))
    stop("Gaussian knot mixture requires a Gaussian response.", call. = FALSE)
  opt9_initial_rng <- if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
    unserialize(serialize(get(".Random.seed", envir = .GlobalEnv), NULL)) else NULL
  opt7_mode <- "fast"
  stopifnot(identical(coefficientMHOptimizationVersion(),
                      "coefficient_mh_precision_opt7_v1"))
  opt7_on <- TRUE
  opt7_verify <- FALSE
  opt8_membership_mode <- .bnpmccr_opt8_mode("membership")
  opt8_modes <- setNames(lapply(c("prior", "tails", "membership"), .bnpmccr_opt8_mode),
                        c("prior", "tails", "membership"))
  if (!identical(optimization8Version(), "fixed_prior_tail_membership_opt8_v1"))
    stop("Rebuild all OPT8 source files in a new R session.", call. = FALSE)
  opt9_modes <- setNames(lapply(c("iw", "normal", "bounds", "design", "intervals"), .bnpmccr_opt9_mode),
                        c("iw", "normal", "bounds", "design", "intervals"))
  if (!identical(optimization9Version(), "reuse_logtails_current_opt9_v1"))
    stop("Rebuild all OPT9 source files in a new R session.", call. = FALSE)
  opt10_modes <- setNames(lapply(c("gram", "bounds", "intervals"), .bnpmccr_opt10_mode),
                           c("gram", "bounds", "intervals"))
  if (!identical(optimization10Version(), "gram_bounds_quadrature_opt10_v1"))
    stop("The loaded OPT10 backend is stale; rebuild the entire package.")
  opt11_modes <- setNames(lapply(c("gram", "bounds", "intervals"), .bnpmccr_opt11_mode),
                           c("gram", "bounds", "intervals"))
  if (!identical(optimization11Version(), "spline_pairs_parallel_opt11_v1"))
    stop("The loaded OPT11 backend is stale; rebuild the entire package.")
  speed1_info <- .bnpmccr_speed1_fit_start()
  speed1_likelihood_hits <- speed1_likelihood_misses <- speed1_emission_builds <- 0L
  speed1_buffers <- speed1_info$modes[["buffers"]] != "off"
  profile_on <- isTRUE(getOption("bnpmccr.profile", FALSE))
  opt7TimingStart(profile_on)
  opt7_timing_finished <- FALSE
  on.exit(if (!opt7_timing_finished) opt7TimingFinish(FALSE), add = TRUE)
  if (profile_on) {opt7TimingEnter("fit"); opt7TimingEnter("initialization")}
  opt4_mode <- "fast"
  opt4_on <- TRUE
  opt4_verify <- FALSE

  # OPT3-D: a separate exact-matrix cache owned by this fit, never by output.
  # This preparation cache is independent of the likelihood cache.
  opt3d_mode <- "fast"
  opt3d_cache <- createCorrelationPreparationCache()

  response_matrix <- .bnpmccr_as_matrix(Y)
  varying_covariate <- as.numeric(covT)
  predictor_matrix <- .bnpmccr_as_matrix(predX)

  n <- nrow(response_matrix)
  m <- ncol(response_matrix)
  if (length(varying_covariate) != n) {
    stop("`covT` must have length equal to nrow(Y).", call. = FALSE)
  }
  if (nrow(predictor_matrix) != n) {
    stop("`predX` must have nrow equal to nrow(Y).", call. = FALSE)
  }
  if (length(responseType) != m) {
    stop("`responseType` must have length equal to ncol(Y).", call. = FALSE)
  }
  allowed_response <- c("Gaussian", "gamma", "binary", "binomial", "negative binomial", "ordinal")
  bad_response <- setdiff(unique(responseType), allowed_response)
  if (length(bad_response) > 0L) {
    stop("Unsupported response type(s): ", paste(bad_response, collapse = ", "), call. = FALSE)
  }
  .bnpmccr_validate_knot_omega(omegaM, "omegaM")
  .bnpmccr_validate_knot_omega(omegaC, "omegaC")
  for (arg in c("num_basis", "num_basis2", "initH")) {
    value <- get(arg, inherits = FALSE)
    if (!is.numeric(value) || length(value) != 1L || !is.finite(value) ||
        value != floor(value) || value < 1 || value >= .Machine$integer.max) {
      stop(sprintf("`%s` must be a positive integer.", arg), call. = FALSE)
    }
  }
  if (num_basis < 2L) {
    stop("`num_basis` must be at least 2.", call. = FALSE)
  }
  if (num_basis2 < 2L) {
    stop("`num_basis2` must be at least 2.", call. = FALSE)
  }
  if (burnin >= niter) {
    stop("`burnin` must be smaller than `niter`.", call. = FALSE)
  }
  if (!is.numeric(progress_every) || length(progress_every) != 1L || !is.finite(progress_every) || progress_every <= 0) {
    stop("`progress_every` must be a positive scalar.", call. = FALSE)
  }
  progress_every <- as.integer(progress_every)
  if (!is.numeric(gaussian_variance_prior_eps) || length(gaussian_variance_prior_eps) != 1L ||
      !is.finite(gaussian_variance_prior_eps) || gaussian_variance_prior_eps <= 0) {
    stop("`gaussian_variance_prior_eps` must be a positive finite scalar.", call. = FALSE)
  }
  if (!is.numeric(log_additional_param_prior_sd) || length(log_additional_param_prior_sd) != 1L ||
      !is.finite(log_additional_param_prior_sd) || log_additional_param_prior_sd <= 0) {
    stop("`log_additional_param_prior_sd` must be a positive finite scalar.", call. = FALSE)
  }
  if (!is.numeric(ordinal_threshold_prior_sd) || length(ordinal_threshold_prior_sd) != 1L ||
      !is.finite(ordinal_threshold_prior_sd) || ordinal_threshold_prior_sd <= 0) {
    stop("`ordinal_threshold_prior_sd` must be a positive finite scalar.", call. = FALSE)
  }
  if (!is.logical(adapt_ordinal_cutpoint_proposals) || length(adapt_ordinal_cutpoint_proposals) != 1L || is.na(adapt_ordinal_cutpoint_proposals)) {
    stop("`adapt_ordinal_cutpoint_proposals` must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is.numeric(ordinal_cutpoint_adapt_batch) || length(ordinal_cutpoint_adapt_batch) != 1L ||
      !is.finite(ordinal_cutpoint_adapt_batch) || ordinal_cutpoint_adapt_batch <= 0) {
    stop("`ordinal_cutpoint_adapt_batch` must be a positive scalar.", call. = FALSE)
  }
  ordinal_cutpoint_adapt_batch <- as.integer(ordinal_cutpoint_adapt_batch)
  if (!is.numeric(ordinal_cutpoint_adapt_delay) || length(ordinal_cutpoint_adapt_delay) != 1L ||
      !is.finite(ordinal_cutpoint_adapt_delay) || ordinal_cutpoint_adapt_delay < 0) {
    stop("`ordinal_cutpoint_adapt_delay` must be a non-negative scalar.", call. = FALSE)
  }
  ordinal_cutpoint_adapt_delay <- as.integer(ordinal_cutpoint_adapt_delay)
  if (!is.numeric(ordinal_cutpoint_proposal_sd_init) || length(ordinal_cutpoint_proposal_sd_init) != 1L ||
      !is.finite(ordinal_cutpoint_proposal_sd_init) || ordinal_cutpoint_proposal_sd_init <= 0) {
    stop("`ordinal_cutpoint_proposal_sd_init` must be a positive finite scalar.", call. = FALSE)
  }
  if (!is.numeric(ordinal_cutpoint_target_accept) || length(ordinal_cutpoint_target_accept) != 1L ||
      !is.finite(ordinal_cutpoint_target_accept) || ordinal_cutpoint_target_accept <= 0 || ordinal_cutpoint_target_accept >= 1) {
    stop("`ordinal_cutpoint_target_accept` must be a scalar in (0, 1).", call. = FALSE)
  }
  if (!is.numeric(ordinal_cutpoint_accept_tol) || length(ordinal_cutpoint_accept_tol) != 1L ||
      !is.finite(ordinal_cutpoint_accept_tol) || ordinal_cutpoint_accept_tol < 0) {
    stop("`ordinal_cutpoint_accept_tol` must be a non-negative finite scalar.", call. = FALSE)
  }
  if (!is.numeric(ordinal_cutpoint_adapt_log_step) || length(ordinal_cutpoint_adapt_log_step) != 1L ||
      !is.finite(ordinal_cutpoint_adapt_log_step) || ordinal_cutpoint_adapt_log_step <= 0) {
    stop("`ordinal_cutpoint_adapt_log_step` must be a positive finite scalar.", call. = FALSE)
  }
  if (!is.numeric(ordinal_cutpoint_min_proposal_sd) || length(ordinal_cutpoint_min_proposal_sd) != 1L ||
      !is.finite(ordinal_cutpoint_min_proposal_sd) || ordinal_cutpoint_min_proposal_sd <= 0) {
    stop("`ordinal_cutpoint_min_proposal_sd` must be a positive finite scalar.", call. = FALSE)
  }
  if (!is.numeric(ordinal_cutpoint_max_proposal_sd) || length(ordinal_cutpoint_max_proposal_sd) != 1L ||
      !is.finite(ordinal_cutpoint_max_proposal_sd) || ordinal_cutpoint_max_proposal_sd <= 0) {
    stop("`ordinal_cutpoint_max_proposal_sd` must be a positive finite scalar.", call. = FALSE)
  }
  if (ordinal_cutpoint_min_proposal_sd >= ordinal_cutpoint_max_proposal_sd) {
    stop("`ordinal_cutpoint_min_proposal_sd` must be smaller than `ordinal_cutpoint_max_proposal_sd`.", call. = FALSE)
  }
  if (!is.logical(adapt_additional_params) || length(adapt_additional_params) != 1L || is.na(adapt_additional_params)) {
    stop("`adapt_additional_params` must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is.numeric(additional_param_adapt_batch) || length(additional_param_adapt_batch) != 1L ||
      !is.finite(additional_param_adapt_batch) || additional_param_adapt_batch <= 0) {
    stop("`additional_param_adapt_batch` must be a positive scalar.", call. = FALSE)
  }
  additional_param_adapt_batch <- as.integer(additional_param_adapt_batch)
  if (!is.numeric(additional_param_adapt_delay) || length(additional_param_adapt_delay) != 1L ||
      !is.finite(additional_param_adapt_delay) || additional_param_adapt_delay < 0) {
    stop("`additional_param_adapt_delay` must be a non-negative scalar.", call. = FALSE)
  }
  additional_param_adapt_delay <- as.integer(additional_param_adapt_delay)
  if (!is.numeric(gamma_additional_proposal_sd_init) || length(gamma_additional_proposal_sd_init) != 1L ||
      !is.finite(gamma_additional_proposal_sd_init) || gamma_additional_proposal_sd_init <= 0) {
    stop("`gamma_additional_proposal_sd_init` must be a positive finite scalar.", call. = FALSE)
  }
  if (!is.numeric(negbin_additional_proposal_sd_init) || length(negbin_additional_proposal_sd_init) != 1L ||
      !is.finite(negbin_additional_proposal_sd_init) || negbin_additional_proposal_sd_init <= 0) {
    stop("`negbin_additional_proposal_sd_init` must be a positive finite scalar.", call. = FALSE)
  }
  if (!is.numeric(gamma_additional_target_accept) || length(gamma_additional_target_accept) != 1L ||
      !is.finite(gamma_additional_target_accept) || gamma_additional_target_accept <= 0 || gamma_additional_target_accept >= 1) {
    stop("`gamma_additional_target_accept` must be a scalar in (0, 1).", call. = FALSE)
  }
  if (!is.numeric(negbin_additional_target_accept) || length(negbin_additional_target_accept) != 1L ||
      !is.finite(negbin_additional_target_accept) || negbin_additional_target_accept <= 0 || negbin_additional_target_accept >= 1) {
    stop("`negbin_additional_target_accept` must be a scalar in (0, 1).", call. = FALSE)
  }
  if (!is.numeric(additional_param_accept_tol) || length(additional_param_accept_tol) != 1L ||
      !is.finite(additional_param_accept_tol) || additional_param_accept_tol < 0) {
    stop("`additional_param_accept_tol` must be a non-negative finite scalar.", call. = FALSE)
  }
  if (!is.numeric(additional_param_adapt_log_step) || length(additional_param_adapt_log_step) != 1L ||
      !is.finite(additional_param_adapt_log_step) || additional_param_adapt_log_step <= 0) {
    stop("`additional_param_adapt_log_step` must be a positive finite scalar.", call. = FALSE)
  }
  if (!is.numeric(additional_param_min_proposal_sd) || length(additional_param_min_proposal_sd) != 1L ||
      !is.finite(additional_param_min_proposal_sd) || additional_param_min_proposal_sd <= 0) {
    stop("`additional_param_min_proposal_sd` must be a positive finite scalar.", call. = FALSE)
  }
  if (!is.numeric(additional_param_max_proposal_sd) || length(additional_param_max_proposal_sd) != 1L ||
      !is.finite(additional_param_max_proposal_sd) || additional_param_max_proposal_sd <= 0) {
    stop("`additional_param_max_proposal_sd` must be a positive finite scalar.", call. = FALSE)
  }
  if (additional_param_min_proposal_sd >= additional_param_max_proposal_sd) {
    stop("`additional_param_min_proposal_sd` must be smaller than `additional_param_max_proposal_sd`.", call. = FALSE)
  }
  if (!is.logical(adapt_coefficient_proposals) || length(adapt_coefficient_proposals) != 1L || is.na(adapt_coefficient_proposals)) {
    stop("`adapt_coefficient_proposals` must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is.numeric(coefficient_adapt_batch) || length(coefficient_adapt_batch) != 1L ||
      !is.finite(coefficient_adapt_batch) || coefficient_adapt_batch <= 0) {
    stop("`coefficient_adapt_batch` must be a positive scalar.", call. = FALSE)
  }
  coefficient_adapt_batch <- as.integer(coefficient_adapt_batch)
  if (!is.numeric(coefficient_adapt_delay) || length(coefficient_adapt_delay) != 1L ||
      !is.finite(coefficient_adapt_delay) || coefficient_adapt_delay < 0) {
    stop("`coefficient_adapt_delay` must be a non-negative scalar.", call. = FALSE)
  }
  coefficient_adapt_delay <- as.integer(coefficient_adapt_delay)
  if (!is.numeric(coefficient_adapt_log_step) || length(coefficient_adapt_log_step) != 1L ||
      !is.finite(coefficient_adapt_log_step) || coefficient_adapt_log_step <= 0) {
    stop("`coefficient_adapt_log_step` must be a positive finite scalar.", call. = FALSE)
  }
  if (!is.numeric(coefficient_proposal_var_min) || length(coefficient_proposal_var_min) != 1L ||
      !is.finite(coefficient_proposal_var_min) || coefficient_proposal_var_min < 0) {
    stop("`coefficient_proposal_var_min` must be a nonnegative finite scalar.", call. = FALSE)
  }
  if (!is.numeric(coefficient_proposal_var_max) || length(coefficient_proposal_var_max) != 1L ||
      !is.finite(coefficient_proposal_var_max) || coefficient_proposal_var_max <= 0) {
    stop("`coefficient_proposal_var_max` must be a positive finite scalar.", call. = FALSE)
  }
  if (!is.null(binomial_coefficient_proposal_var_min) &&
      (!is.numeric(binomial_coefficient_proposal_var_min) ||
       length(binomial_coefficient_proposal_var_min) != 1L ||
       !is.finite(binomial_coefficient_proposal_var_min) ||
       binomial_coefficient_proposal_var_min < 0 ||
       binomial_coefficient_proposal_var_min >= coefficient_proposal_var_max)) {
    stop("`binomial_coefficient_proposal_var_min` must be NULL or a finite value in [0, maximum).", call. = FALSE)
  }
  if (coefficient_proposal_var_min >= coefficient_proposal_var_max) {
    stop("`coefficient_proposal_var_min` must be smaller than `coefficient_proposal_var_max`.", call. = FALSE)
  }
  if (!is.numeric(gamma_coefficient_proposal_var_init) || length(gamma_coefficient_proposal_var_init) != 1L ||
      !is.finite(gamma_coefficient_proposal_var_init) || gamma_coefficient_proposal_var_init <= 0) {
    stop("`gamma_coefficient_proposal_var_init` must be a positive finite scalar.", call. = FALSE)
  }
  if (!is.numeric(binomial_coefficient_proposal_var_init) || length(binomial_coefficient_proposal_var_init) != 1L ||
      !is.finite(binomial_coefficient_proposal_var_init) || binomial_coefficient_proposal_var_init <= 0) {
    stop("`binomial_coefficient_proposal_var_init` must be a positive finite scalar.", call. = FALSE)
  }
  if (!is.numeric(negbin_coefficient_proposal_var_init) || length(negbin_coefficient_proposal_var_init) != 1L ||
      !is.finite(negbin_coefficient_proposal_var_init) || negbin_coefficient_proposal_var_init <= 0) {
    stop("`negbin_coefficient_proposal_var_init` must be a positive finite scalar.", call. = FALSE)
  }
  if (!is.numeric(gamma_coefficient_target_accept) || length(gamma_coefficient_target_accept) != 1L ||
      !is.finite(gamma_coefficient_target_accept) || gamma_coefficient_target_accept <= 0 || gamma_coefficient_target_accept >= 1) {
    stop("`gamma_coefficient_target_accept` must be a scalar in (0, 1).", call. = FALSE)
  }
  if (!is.numeric(binomial_coefficient_target_accept) || length(binomial_coefficient_target_accept) != 1L ||
      !is.finite(binomial_coefficient_target_accept) || binomial_coefficient_target_accept <= 0 || binomial_coefficient_target_accept >= 1) {
    stop("`binomial_coefficient_target_accept` must be a scalar in (0, 1).", call. = FALSE)
  }
  if (!is.numeric(negbin_coefficient_target_accept) || length(negbin_coefficient_target_accept) != 1L ||
      !is.finite(negbin_coefficient_target_accept) || negbin_coefficient_target_accept <= 0 || negbin_coefficient_target_accept >= 1) {
    stop("`negbin_coefficient_target_accept` must be a scalar in (0, 1).", call. = FALSE)
  }
  validate_coefficient_tol <- function(x, arg_name) {
    if (!is.numeric(x) || length(x) != 2L || any(!is.finite(x)) || any(x < 0)) {
      stop(sprintf("`%s` must be a length-2 non-negative numeric vector.", arg_name), call. = FALSE)
    }
    unname(as.numeric(x))
  }
  gamma_coefficient_accept_tol <- validate_coefficient_tol(gamma_coefficient_accept_tol, "gamma_coefficient_accept_tol")
  binomial_coefficient_accept_tol <- validate_coefficient_tol(binomial_coefficient_accept_tol, "binomial_coefficient_accept_tol")
  negbin_coefficient_accept_tol <- validate_coefficient_tol(negbin_coefficient_accept_tol, "negbin_coefficient_accept_tol")
  if (gamma_coefficient_target_accept - gamma_coefficient_accept_tol[1] <= 0 ||
      gamma_coefficient_target_accept + gamma_coefficient_accept_tol[2] >= 1) {
    stop("`gamma_coefficient_target_accept` and `gamma_coefficient_accept_tol` must define bounds inside (0, 1).", call. = FALSE)
  }
  if (binomial_coefficient_target_accept - binomial_coefficient_accept_tol[1] <= 0 ||
      binomial_coefficient_target_accept + binomial_coefficient_accept_tol[2] >= 1) {
    stop("`binomial_coefficient_target_accept` and `binomial_coefficient_accept_tol` must define bounds inside (0, 1).", call. = FALSE)
  }
  if (negbin_coefficient_target_accept - negbin_coefficient_accept_tol[1] <= 0 ||
      negbin_coefficient_target_accept + negbin_coefficient_accept_tol[2] >= 1) {
    stop("`negbin_coefficient_target_accept` and `negbin_coefficient_accept_tol` must define bounds inside (0, 1).", call. = FALSE)
  }
  if (!is.null(negbin_coefficient_proposal_var_reset) &&
      (!is.numeric(negbin_coefficient_proposal_var_reset) || length(negbin_coefficient_proposal_var_reset) != 1L ||
       !is.finite(negbin_coefficient_proposal_var_reset) || negbin_coefficient_proposal_var_reset <= 0)) {
    stop("`negbin_coefficient_proposal_var_reset` must be NULL or a positive finite scalar.", call. = FALSE)
  }

  original_response_matrix <- response_matrix
  original_predictor_matrix <- predictor_matrix
  if (std) {
    predictor_matrix <- .bnpmccr_scale_nonbinary(predictor_matrix)
  }
  if (std) {
    gaussian_idx <- which(responseType == "Gaussian")
    if (length(gaussian_idx) > 0L) {
      for (k in gaussian_idx) {
        response_matrix[, k] <- as.numeric(base::scale(response_matrix[, k]))
      }
    }
  }

  Y <- response_matrix
  X <- varying_covariate
  X3 <- predictor_matrix
  negBinomPar <- negBinomParInit
  H <- initH
  Xmat <- cbind(`(Intercept)` = 1, X3)
  blockPriorInv <- diag(1 / initAlpha, ncol(Xmat))

  S <- niter
  p <- ncol(Xmat)
  mC <- sum(responseType == "Gaussian")

  psbp_basis_matrix <- .bnpmccr_center_columns(
    as.matrix(NaturalCubicBasis(X, select_knots(X, num_basis2 - 1L)))
  )
  marginal_basis_matrix <- .bnpmccr_center_columns(
    as.matrix(NaturalCubicBasis(X, select_knots(X, num_basis - 2L)))
  )

  WXB_blocks <- lapply(seq_len(ncol(Xmat)), function(j) Xmat[, j] * marginal_basis_matrix)
  W <- do.call(cbind, WXB_blocks)
  p2 <- ncol(psbp_basis_matrix)
  totalW <- cbind(Xmat, W)
  opt11_spline <- NULL

  # Fit-owned exact caches and immutable prior design.
  opt2_cache <- createOptimizationCache()
  opt9_design <- createPriorDesignOpt9(W, num_basis - 1L)
  # PSBP prior uses the full design, never a reached subset. Stop rather than
  # changing the basis/prior when it cannot be numerically represented.
  if (H > 1L) validatePSBPDesignCpp(psbp_basis_matrix)
  optional_knot_indices <- .bnpmccr_optional_knot_indices(num_basis, p)

  g <- rep(tau, p * m)
  negind <- which(responseType == "negative binomial")
  gamind <- which(responseType == "gamma")
  binomind <- which(responseType == "binomial")
  coefficient_proposal_var <- rep(1, m)
  if (length(negind) > 0L) {
    coefficient_proposal_var[negind] <- negbin_coefficient_proposal_var_init
  }
  if (length(binomind) > 0L) {
    coefficient_proposal_var[binomind] <- binomial_coefficient_proposal_var_init
  }
  if (length(gamind) > 0L) {
    coefficient_proposal_var[gamind] <- gamma_coefficient_proposal_var_init
  }
  if (!is.null(negbin_coefficient_proposal_var_reset) && coefficient_adapt_delay == 0L && length(negind) > 0L) {
    coefficient_proposal_var[negind] <- negbin_coefficient_proposal_var_reset
  }
  var_z <- matrix(rep(coefficient_proposal_var, each = n), nrow = n, ncol = m)
  coefficient_accept_batch <- numeric(m)
  coefficient_accept_total <- numeric(m)
  coefficient_proposal_total <- numeric(m)
  coefficient_target_accept <- rep(NA_real_, m)
  coefficient_accept_tol_lower <- rep(NA_real_, m)
  coefficient_accept_tol_upper <- rep(NA_real_, m)
  if (length(gamind) > 0L) {
    coefficient_target_accept[gamind] <- gamma_coefficient_target_accept
    coefficient_accept_tol_lower[gamind] <- gamma_coefficient_accept_tol[1]
    coefficient_accept_tol_upper[gamind] <- gamma_coefficient_accept_tol[2]
  }
  if (length(binomind) > 0L) {
    coefficient_target_accept[binomind] <- binomial_coefficient_target_accept
    coefficient_accept_tol_lower[binomind] <- binomial_coefficient_accept_tol[1]
    coefficient_accept_tol_upper[binomind] <- binomial_coefficient_accept_tol[2]
  }
  if (length(negind) > 0L) {
    coefficient_target_accept[negind] <- negbin_coefficient_target_accept
    coefficient_accept_tol_lower[negind] <- negbin_coefficient_accept_tol[1]
    coefficient_accept_tol_upper[negind] <- negbin_coefficient_accept_tol[2]
  }
  additional_param_accept_count <- numeric(m)
  additional_param_accept_total <- numeric(m)
  additional_param_proposal_total <- numeric(m)
  additional_param_proposal_sd <- rep(NA_real_, m)
  additional_param_target_accept <- rep(NA_real_, m)
  if (length(gamind) > 0L) {
    additional_param_proposal_sd[gamind] <- gamma_additional_proposal_sd_init
    additional_param_target_accept[gamind] <- gamma_additional_target_accept
  }
  if (length(negind) > 0L) {
    additional_param_proposal_sd[negind] <- negbin_additional_proposal_sd_init
    additional_param_target_accept[negind] <- negbin_additional_target_accept
  }
  ordind <- which(responseType == "ordinal")
  ordinal_cutpoint_accept_batch <- numeric(m)
  ordinal_cutpoint_accept_total <- numeric(m)
  ordinal_cutpoint_proposal_total <- numeric(m)
  ordinal_cutpoint_proposal_sd <- rep(NA_real_, m)
  if (length(ordind) > 0L) {
    ordinal_cutpoint_proposal_sd[ordind] <- ordinal_cutpoint_proposal_sd_init
  }

  if (length(negind) == 0L) {
    negBinomPar <- numeric(0L)
  } else if (is.null(negBinomPar)) {
    negBinomPar <- rep(1, length(negind))
  } else if (length(negBinomPar) == 1L) {
    negBinomPar <- rep(negBinomPar, length(negind))
  } else if (length(negBinomPar) != length(negind)) {
    stop("`negBinomParInit` must have length equal to the number of negative-binomial margins.", call. = FALSE)
  }

  if (length(gamind) == 0L) {
    gammaAlpha <- numeric(0L)
  } else if (is.null(AlphaInit)) {
    gammaAlpha <- rep(10, length(gamind))
  } else if (length(AlphaInit) == 1L) {
    gammaAlpha <- rep(AlphaInit, length(gamind))
  } else if (length(AlphaInit) != length(gamind)) {
    stop("`AlphaInit` must have length equal to the number of gamma margins.", call. = FALSE)
  } else {
    gammaAlpha <- AlphaInit
  }

  if (length(binomind) == 0L) {
    nTrial <- numeric(0L)
  } else if (is.null(nTrial)) {
    stop("`nTrial` must be supplied for binomial margins.", call. = FALSE)
  } else if (length(nTrial) == 1L) {
    nTrial <- rep(nTrial, length(binomind))
  } else if (length(nTrial) != length(binomind)) {
    stop("`nTrial` must have length equal to the number of binomial margins.", call. = FALSE)
  }



  if (speed1_buffers) {
    # Preserve R's zero-width replacement type exactly for models without NB.
    speed1_neg_kind <- 1L
    if (!length(negBinomPar)) {
      speed1_empty_neg <- matrix(NA, 1L, 0L)
      speed1_empty_neg[1L, ] <- unlist(negBinomPar)
      speed1_neg_kind <- match(typeof(speed1_empty_neg), c("logical", "integer", "double"))
      if (is.na(speed1_neg_kind)) stop("Unsupported zero-width NB storage type.")
    }
    speed1_samples <- speed1SamplesCreate(S, c(
      beta=as.integer((ncol(W)+ncol(Xmat))*m), beta_x=as.integer(p2*H),
      gamma=as.integer((ncol(W)+ncol(Xmat))*m), g=as.integer(p*m), g_h=as.integer(H),
      numPI=as.integer(H), d=as.integer(m), alpha_h=as.integer(H), neg=as.integer(length(negBinomPar))),
      c(1L,1L,1L,3L,3L,1L,1L,1L,speed1_neg_kind), c(NA_real_,NA_real_,NA_real_,0,0,NA_real_,NA_real_,NA_real_,NA_real_))
    posterior_samples <- NULL
  } else {
  posterior_samples <- list()
  posterior_samples$beta <- matrix(NA, S, (ncol(W) + ncol(Xmat))*m )
  posterior_samples$beta_x <- matrix(NA, S, p2*H)
  posterior_samples$gamma <- matrix(NA, S, (ncol(W) + ncol(Xmat))*m )
  posterior_samples$g <- matrix(0, S, p*m )
  posterior_samples$g_h <- matrix(0, S, H)
  posterior_samples$numPI <- matrix(NA, S, H)
  posterior_samples$d <- matrix(NA, S, m)
  posterior_samples$alpha_h <- matrix(NA, S, H)
  posterior_samples$neg <- matrix(NA, S, length(negBinomPar))
  }
  Rsave <- if (opt4_on) vector("list", S) else list()
  cutpointsave <- if (opt4_on) vector("list", S) else list()
  negparsave <- if (opt4_on) vector("list", S) else list()
  gammaparsave <- if (opt4_on) vector("list", S) else list()
  gh <- rep(tau2, H)
  dpropormat <- matrix(1,n,m)



  gamma_current <- c(rep(1,ncol(Xmat)),rbinom( ncol(W), 1, 0.1)  )
  for(j in 1:ncol(Xmat)){
    gamma_current[(ncol(Xmat) + 1 + (num_basis-1)*(j-1))] <- 1
  }

  gamma_current <- rep( gamma_current , m)

  # Gaussian(0.5)/gamma(0.1) start: preserve the legacy initialization above
  # for other families, then independently redraw optional spline indicators
  # for each Gaussian/gamma margin. Mandatory fixed/linear terms remain one.
  # This changes the initial state only; omegaM and the update kernels retain
  # their existing meaning. Draw coefficients AFTER the final mask is chosen.
  initial_block_size <- ncol(Xmat) + ncol(W)
  initial_required_indices <- c(
    seq_len(ncol(Xmat)),
    ncol(Xmat) + 1L + (num_basis - 1L) * (seq_len(ncol(Xmat)) - 1L)
  )
  initial_optional_indices <- setdiff(seq_len(initial_block_size),
                                      initial_required_indices)
  initial_redraw_margins <- which(responseType %in% c("Gaussian", "gamma"))
  for (initial_k in initial_redraw_margins) {
    initial_idx <- (initial_k - 1L) * initial_block_size +
      initial_optional_indices
    initial_inclusion_prob <- if (responseType[initial_k] == "Gaussian") 0.5 else 0.1
    gamma_current[initial_idx] <- rbinom(length(initial_idx), 1L, initial_inclusion_prob)
  }

  # Retain all preceding initialization RNG draws so that other margins' initial
  # masks remain identical for the same seed. Only Gaussian optional indicators
  # are overridden, before coefficients are drawn for the final active mask.
  if (gaussian_dense_start) for (initial_k in which(responseType == "Gaussian")) {
    initial_idx <- (initial_k - 1L) * initial_block_size + initial_optional_indices
    gamma_current[initial_idx] <- 1L
  }

  psbp_gamma_current <- rbinom(p2 * H, 1, 0.1)
  psbp_gamma_current[1L + (seq_len(H) - 1L) * p2] <- 1L

  # Snapshot before any MCMC update; posterior G rows are not initial states.
  initialization <- list(
    version = if (gaussian_dense_start) "gaussian_dense_gamma_tenth_v1" else
      "gaussian_half_gamma_tenth_v1",
    responseType = responseType,
    marginal_optional_inclusion_prob = ifelse(
      responseType == "Gaussian", if (gaussian_dense_start) 1 else 0.5, 0.1),
    required_indices = initial_required_indices,
    optional_indices = initial_optional_indices,
    marginal_indicator = matrix(gamma_current, nrow = initial_block_size,
                                ncol = m),
    psbp_optional_inclusion_prob = 0.1,
    gaussian_dense_start = gaussian_dense_start,
    gaussian_dense_start_ignored = FALSE
  )

  beta_current <- rep(0, (ncol(Xmat) + ncol(W)) * m)
  beta_current[gamma_current != 0] <- rnorm(sum(gamma_current != 0), 0, 0.01)

  linear_predictor_current <- totalW %*% matrix(
    beta_current,
    nrow = ncol(totalW),
    ncol = m
  )

  psbp_beta_current <- rep(0, p2 * H)
  psbp_beta_current[psbp_gamma_current != 0] <- rnorm(sum(psbp_gamma_current != 0), 0, sdbeta1)
  psbp_beta_matrix <- matrix(psbp_beta_current, nrow = H, ncol = p2, byrow = TRUE)
  psbp_linear_predictor <- psbp_basis_matrix %*% t(psbp_beta_matrix)

  acceptratio <- rep(0, m)


  D <- list()
  RCurr <- list()
  invRCurr <- list()
  invSigma <- list()
  Sigma <- list()
  Wmat <- list()

  for( h in 1:H ){
    D[[h]] <- diag(rep(1,m))
    RCurr[[h]] <- diag(rep(1,m))
    invRCurr[[h]] <- solve(RCurr[[h]])
    invSigma[[h]] <- diag(1/ diag(D[[h]])) %*% invRCurr[[h]] %*% diag(1/ diag(D[[h]]))
    Sigma[[h]] <- solve(matrix(invSigma[[h]],m,m))
  }

  d<-rep(1,m)
  d2 <- rep(1,m)
  cutPoint <- list()
  nCat<- NULL

  for (k in 1 : m)
  {
    if ((responseType[k] == "Gaussian") | (responseType[k] == "binomial") | (responseType[k] == "negative binomial")| (responseType[k] == "gamma"))
    {
      cutPoint[[k]] <- NA
    }
    if (responseType[k] == "binary")
    {
      cutPoint[[k]] <- c(-Inf, 0, Inf)
    }
    if (responseType[k] == "ordinal")
    {
      nOlvs <- max(Y[, k], na.rm = TRUE) + 1
      nCat[k] <- nOlvs
      cutPoint[[k]] <- rep(NA, nOlvs + 1)
      cutPoint[[k]][c(1, 2, nOlvs + 1)] <- c(-Inf, 0, Inf)
      countCat <- 0
      for(kk in 3 : nOlvs)
      {
        cutPoint[[k]][kk] <- 0.5 + countCat
        countCat <- countCat + 1.5
      }
    }
  }


  latent_z <- matrix(0, n, m)
  if (mC > 0)
  {
    latent_z[, which(responseType == "Gaussian")] <- Y[, which(responseType == "Gaussian")] - linear_predictor_current[, which(responseType == "Gaussian")]
    latent_z[, which(responseType == "Gaussian")] <- latent_z[, which(responseType == "Gaussian")]/sqrt(d[which(responseType == "Gaussian")])
  }

  TU <- TL <- matrix(NA, n, m)
  TUProp <- TLProp <- rep(NA, n)

  latent_linear_predictor <- latent_z + linear_predictor_current
  z_star <- matrix(NA_real_, n, max(H - 1L, 0L))

  component_membership <- rep(1,n)
  num_pi <- rep(0, H)
  num_pi2 <- rep(0,H)
  alpha_h <- rnorm(H, mean_alpha, 0.1)


  dpropor <- matrix(1,n,m)

  # C1 IW-MH integration. The public function arguments are unchanged.
  # Correlation transitions are implemented by native_correlation.cpp.
  # This file also includes the C2 input-preservation correction below.
  # C3/C4 and the PSBP/knot/log-weight revision are applied below.
  # SCALARFIX uses the existing adaptive_local correlation proposal by default.
  # Explicit bnpmccr.rprop1.method options still take precedence.
  rprop1 <- .bnpmccr_rprop1_control(H = H, m = m, niter = S, burnin = burnin)
  scalarfix_diag <- .bnpmccr_scalarfix_init(responseType, S, burnin)

  # MPROP1: distinct local-kernel tuning; legacy coefficient adaptation is untouched.
  joint_esjd_state <- .bnpmccr_joint_esjd_init(joint_esjd_control,responseType,burnin,
    match.arg(marginal_coefficient_kernel),match.arg(binomial_coefficient_kernel),adapt_coefficient_proposals)
  mprop1 <- .bnpmccr_mprop1_init(responseType, S, burnin, n, X)
  if (.bnpmccr_speed1_on("geometry"))
    mprop1$speed1_design <- .bnpmccr_speed1_design(totalW, W, blockPriorInv)
  # SPEED5_BEGIN: deterministic shared selection cache; no sampler state.
  speed5_design <- .bnpmccr_speed5_design_token(mprop1$speed1_design)
  # SPEED8 + SCALARFIX: retain the uploaded scalar kernel and initialization.
  speed6_mode <- match.arg("fast",
                           c("off", "verify", "fast"))
  speed6_on <- speed6_mode != "off"
  speed8_mode <- .bnpmccr_speed8_mode()
  speed8_on <- speed8_mode != "off"
  if (speed8_on && (!exists("speed8Version", mode = "function") ||
      !identical(speed8Version(), .bnpmccr_speed8_version())))
    stop("Rebuild the SPEED8 C++ backend before enabling bnpmccr.speed8.mode.")
  speed7_mode <- match.arg("fast",
                           c("off", "verify", "fast"))
  if (speed7_mode != "off" && (!exists("speed7Version", mode = "function") ||
      !identical(speed7Version(), "paired_exact_interval_arithmetic_speed7_v1")))
    stop("Rebuild the SPEED7 C++ backend before enabling bnpmccr.speed7.mode.")
  if (speed6_on && (!exists("speed6Version", mode = "function") ||
      !identical(speed6Version(), "conjugate_call_local_handoff_speed6_v1")))
    stop("Rebuild the SPEED6 C++ backend before enabling bnpmccr.speed6.mode.")
  # SPEED5_END
  # MPROP2_BEGIN_INIT
  mprop2 <- .bnpmccr_mprop2_init(responseType, S, burnin, totalW, W,
    num_basis, p, omegaM, mprop1)
  .bnpmccr_gamma_guided_check_state(gamma_moves, mprop2)
  mprop2$birth_death <- .bnpmccr_bd_control()
  mprop2$count_guided <- count_guided_control
  mprop2$gamma_intercept_extra <- gamma_intercept_control
  selected_count_guided <- which(count_guided_control$steps_by_margin > 0L)
  if (length(selected_count_guided) && (!length(mprop2$optional) ||
      any(!mprop2$enabled[selected_count_guided])))
    stop("count_guided_steps requires optional knots and positive local coefficient/knot MH updates.", call. = FALSE)
  if ((negbin_slope_guided || negbin_slope_swap_steps > 0) &&
      any(!mprop2$enabled[responseType == "negative binomial"]))
    stop("Negbin slope moves require extra knot and local coefficient MH updates.")
  mprop2$negbin_slope_guided <- negbin_slope_guided
  knot_swap <- .bnpmccr_kswap_init(mprop2, negbin_slope_swap_steps)
  # MPROP2_END_INIT
  # PSBPROP1_BEGIN_INIT
  psbprop1 <- .bnpmccr_psbprop1_init(psbp_basis_matrix, H, S, burnin, omegaC, X)
  # PSBPROP1_END_INIT
  # PSBPROP2_BEGIN_INIT
  psbprop2 <- .bnpmccr_psbprop2_init(psbp_basis_matrix, H, S, burnin, omegaC, X)
  # PSBPROP2_END_INIT
  c1_proposal <- if (rprop1$method == "scatter") "scatter" else "local"
  c1_n_steps <- 1L
  c1_nu <- NULL  # Adaptive/local df is recorded per call in output$rprop1$trace.
  c1_accept_count <- numeric(H)
  c1_proposal_count <- numeric(H)
  c1_empty_draw_count <- numeric(H)
  c1_accept_count_post <- numeric(H)
  c1_proposal_count_post <- numeric(H)
  c1_empty_draw_count_post <- numeric(H)
  c1_latent_check_count <- 0L

  # C2_state_copy_v1: optional deep-copy audits, without changing the public API.
  # Enable with options(bnpmccr.c2.check_state = TRUE) for small validation runs.
  # FALSE avoids repeated whole-state serialization in production-size runs.
  c2_check_state <- isTRUE(getOption("bnpmccr.c2.check_state", FALSE))
  c2_coefficient_backend_checks <- numeric(m)
  c2_coefficient_transform_checks <- numeric(m)
  c2_shape_transform_checks <- numeric(m)
  c2_coefficient_rejection_checks <- numeric(m)
  c2_shape_rejection_checks <- numeric(m)
  # C3_working_response_v1: always refresh the binary/ordinal working response
  # immediately before the knot update. Audits are optional, the fix is not.
  # Enable options(bnpmccr.c3.check_state = TRUE) for small validation runs.
  c3_check_state <- isTRUE(getOption("bnpmccr.c3.check_state", FALSE))
  c3_margins <- which(responseType %in% c("binary", "ordinal"))
  c3_tolerance <- 64 * .Machine$double.eps
  c3_refresh_count <- numeric(m)
  c3_refresh_count_post <- numeric(m)
  c3_check_count <- numeric(m)
  c3_check_count_post <- numeric(m)
  c3_max_abs_difference <- rep(NA_real_, m)
  c3_max_abs_difference_post <- rep(NA_real_, m)

  # PSBP_knot_logweights_v1: counts refer to A_h={i:s_i>=h}, not to
  # observations assigned exactly to component h. There are H-1 real sticks.
  psbp_active <- seq_len(H - 1L)
  psbp_empty_count <- psbp_single_count <- psbp_multiple_count <- numeric(H - 1L)
  psbp_empty_count_post <- psbp_single_count_post <- psbp_multiple_count_post <- numeric(H - 1L)
  psbp_reached_history <- matrix(0L, S, H - 1L)
  psbp_knot_history <- matrix(0L, S, H - 1L)
  psbp_check_state <- isTRUE(getOption("bnpmccr.psbp.check_state", FALSE))
  psbp_check_count <- psbp_check_count_post <- 0L
  psbp_max_predictor_error <- psbp_max_predictor_error_post <- NA_real_
  psbp_min_log_weight <- psbp_min_log_weight_post <- Inf
  psbp_below_old_floor <- psbp_below_old_floor_post <- 0

  marginal_mala_state <- .bnpmccr_marginal_mala_init(
    marginal_coefficient_kernel,marginal_mala_control,responseType,niter,burnin)
  if(any(marginal_mala_state$enabled & !mprop2$enabled))
    stop("Marginal MALA requires enabled knot birth/death updates for its selected margins.")
  if(any(marginal_mala_state$enabled) && match.arg(binomial_coefficient_kernel)!="legacy")
    stop("Select the all-family marginal MALA or the earlier Binomial-only MALA, not both.")
  binomial_mala_state <- .bnpmccr_binomial_mala_init(
    binomial_coefficient_kernel,binomial_mala_control,responseType,niter,burnin)

  gaussian_latent_transport_control <- .bnpmccr_joint_transport_control(gaussian_latent_transport,responseType)

  # One native driver owns the complete chain. There is no alternate R loop.
  native_gamma_handle <- if (any(responseType == "gamma")) nativeGammaCreate(environment()) else NULL
  native_counts_handle <- if (any(responseType %in% c("binomial", "negative binomial")))
    nativeCountsCreate(environment()) else NULL
  if (negbin_slope_guided || negbin_slope_swap_steps > 0) {
    if (!identical(nativeCountsInfo(native_counts_handle)$negbin_slope_experiment_version,
                   "negbin_slope_moves_v1_20261027"))
      stop("The loaded native backend does not implement the requested slope moves.")
  }
  native_conjugate_handle <- if (any(responseType %in% c("Gaussian", "binary", "ordinal")))
    nativeConjugateCreate(environment()) else NULL
  native_correlation_handle <- nativeCorrelationCreate()
  native_psbp_handle <- nativePsbpCreate(environment())
  opt4_margin <- NULL
  on.exit(if (!is.null(opt4_margin)) releaseMarginMoments(opt4_margin), add = TRUE)
  if (profile_on) {opt7TimingExit(); opt7TimingEnter("mcmc")}
  weight_block_state <- .bnpmccr_weight_block_init(environment(), weight_block_control)
  on.exit(weight_block_state$close(), add = TRUE)
  weight_block_callback <- weight_block_state$callback
  weight_block_every <- weight_block_state$control$every
  weight_block_start <- weight_block_state$control$start
  native_sampler_info <- nativeSamplerRun(environment())
  weight_block_state$close()
  if (profile_on) {opt7TimingExit(); opt7TimingEnter("output_assembly")}

  if (speed1_buffers) posterior_samples <- speed1SamplesFinish(speed1_samples)
  margin_labels <- paste0("margin", seq_len(m), "_", responseType)
  additional_param_acceptance_rate <- rep(NA_real_, m)
  additional_param_updated <- additional_param_proposal_total > 0
  additional_param_acceptance_rate[additional_param_updated] <-
    additional_param_accept_total[additional_param_updated] /
    additional_param_proposal_total[additional_param_updated]
  coefficient_acceptance_rate <- rep(NA_real_, m)
  coefficient_updated <- coefficient_proposal_total > 0
  coefficient_acceptance_rate[coefficient_updated] <-
    coefficient_accept_total[coefficient_updated] /
    coefficient_proposal_total[coefficient_updated]
  ordinal_cutpoint_acceptance_rate <- rep(NA_real_, m)
  ordinal_cutpoint_updated <- ordinal_cutpoint_proposal_total > 0
  ordinal_cutpoint_acceptance_rate[ordinal_cutpoint_updated] <-
    ordinal_cutpoint_accept_total[ordinal_cutpoint_updated] /
    ordinal_cutpoint_proposal_total[ordinal_cutpoint_updated]
  names(additional_param_proposal_sd) <- margin_labels
  names(additional_param_accept_total) <- margin_labels
  names(additional_param_proposal_total) <- margin_labels
  names(additional_param_acceptance_rate) <- margin_labels
  names(ordinal_cutpoint_proposal_sd) <- margin_labels
  names(ordinal_cutpoint_accept_total) <- margin_labels
  names(ordinal_cutpoint_proposal_total) <- margin_labels
  names(ordinal_cutpoint_acceptance_rate) <- margin_labels
  names(coefficient_proposal_var) <- margin_labels
  names(coefficient_accept_total) <- margin_labels
  names(coefficient_proposal_total) <- margin_labels
  names(coefficient_acceptance_rate) <- margin_labels

  output <- list(
    B = posterior_samples$beta,
    G = posterior_samples$gamma,
    cutPoint = cutpointsave,
    negPar = negparsave,
    W = W,
    g = posterior_samples$g,
    numPi = posterior_samples$numPI,
    R = RCurr,
    D = D,
    d = posterior_samples$d,
    gh = posterior_samples$g_h,
    alpha_h = posterior_samples$alpha_h,
    beta2 = posterior_samples$beta_x,
    neg = posterior_samples$neg,
    Rmat = Rsave,
    gammaPar = gammaparsave,
    var_z = var_z,
    dpropormat = dpropormat,
    acceptratio = acceptratio,
    covT = X,
    predX = original_predictor_matrix,
    Y = original_response_matrix,
    burnin = burnin,
    niter = niter,
    responseType = responseType,
    initialization = initialization,
    prior_settings = list(
      gaussian_variance_prior_eps = gaussian_variance_prior_eps,
      log_additional_param_prior_sd = log_additional_param_prior_sd,
      ordinal_threshold_prior_sd = ordinal_threshold_prior_sd
    ),
    proposal_settings = list(
      additional_parameter_families = c("gamma", "negative binomial"),
      binomial_has_additional_parameter = FALSE,
      adapt_additional_params = adapt_additional_params,
      additional_param_adapt_batch = additional_param_adapt_batch,
      additional_param_adapt_delay = additional_param_adapt_delay,
      gamma_additional_proposal_sd_init = gamma_additional_proposal_sd_init,
      negbin_additional_proposal_sd_init = negbin_additional_proposal_sd_init,
      gamma_additional_target_accept = gamma_additional_target_accept,
      negbin_additional_target_accept = negbin_additional_target_accept,
      additional_param_accept_tol = additional_param_accept_tol,
      additional_param_adapt_log_step = additional_param_adapt_log_step,
      additional_param_min_proposal_sd = additional_param_min_proposal_sd,
      additional_param_max_proposal_sd = additional_param_max_proposal_sd,
      ordinal_parameter_family = "ordinal cutpoints",
      adapt_ordinal_cutpoint_proposals = adapt_ordinal_cutpoint_proposals,
      ordinal_cutpoint_adapt_batch = ordinal_cutpoint_adapt_batch,
      ordinal_cutpoint_adapt_delay = ordinal_cutpoint_adapt_delay,
      ordinal_cutpoint_proposal_sd_init = ordinal_cutpoint_proposal_sd_init,
      ordinal_cutpoint_target_accept = ordinal_cutpoint_target_accept,
      ordinal_cutpoint_accept_tol = ordinal_cutpoint_accept_tol,
      ordinal_cutpoint_adapt_log_step = ordinal_cutpoint_adapt_log_step,
      ordinal_cutpoint_min_proposal_sd = ordinal_cutpoint_min_proposal_sd,
      ordinal_cutpoint_max_proposal_sd = ordinal_cutpoint_max_proposal_sd,
      coefficient_parameter_families = c("gamma", "binomial", "negative binomial"),
      adapt_coefficient_proposals = adapt_coefficient_proposals,
      coefficient_adapt_batch = coefficient_adapt_batch,
      coefficient_adapt_delay = coefficient_adapt_delay,
      coefficient_adapt_log_step = coefficient_adapt_log_step,
      coefficient_proposal_var_min = coefficient_proposal_var_min,
      binomial_coefficient_proposal_var_min = binomial_coefficient_proposal_var_min,
      coefficient_proposal_var_max = coefficient_proposal_var_max,
      gamma_coefficient_proposal_var_init = gamma_coefficient_proposal_var_init,
      binomial_coefficient_proposal_var_init = binomial_coefficient_proposal_var_init,
      negbin_coefficient_proposal_var_init = negbin_coefficient_proposal_var_init,
      gamma_coefficient_target_accept = gamma_coefficient_target_accept,
      gamma_coefficient_accept_tol = gamma_coefficient_accept_tol,
      binomial_coefficient_target_accept = binomial_coefficient_target_accept,
      binomial_coefficient_accept_tol = binomial_coefficient_accept_tol,
      negbin_coefficient_target_accept = negbin_coefficient_target_accept,
      negbin_coefficient_accept_tol = negbin_coefficient_accept_tol,
      negbin_coefficient_proposal_var_reset = negbin_coefficient_proposal_var_reset
    ),
    additional_param_proposal_sd = additional_param_proposal_sd,
    additional_param_acceptance_rate = additional_param_acceptance_rate,
    additional_param_accept_total = additional_param_accept_total,
    additional_param_proposal_total = additional_param_proposal_total,
    ordinal_cutpoint_proposal_sd = ordinal_cutpoint_proposal_sd,
    ordinal_cutpoint_acceptance_rate = ordinal_cutpoint_acceptance_rate,
    ordinal_cutpoint_accept_total = ordinal_cutpoint_accept_total,
    ordinal_cutpoint_proposal_total = ordinal_cutpoint_proposal_total,
    coefficient_proposal_var = coefficient_proposal_var,
    coefficient_acceptance_rate = coefficient_acceptance_rate,
    coefficient_accept_total = coefficient_accept_total,
    coefficient_proposal_total = coefficient_proposal_total
  )

  if (!keep_burnin && burnin > 0L) {
    keep_idx <- seq.int(burnin + 1L, niter)
    output$B <- output$B[keep_idx, , drop = FALSE]
    output$G <- output$G[keep_idx, , drop = FALSE]
    output$g <- output$g[keep_idx, , drop = FALSE]
    output$numPi <- output$numPi[keep_idx, , drop = FALSE]
    output$d <- output$d[keep_idx, , drop = FALSE]
    output$gh <- output$gh[keep_idx, , drop = FALSE]
    output$alpha_h <- output$alpha_h[keep_idx, , drop = FALSE]
    if (length(output$neg) > 0L) {
      output$neg <- output$neg[keep_idx, , drop = FALSE]
    }
    output$beta2 <- output$beta2[keep_idx, , drop = FALSE]
    output$cutPoint <- output$cutPoint[keep_idx]
    output$negPar <- output$negPar[keep_idx]
    output$gammaPar <- output$gammaPar[keep_idx]
    output$Rmat <- output$Rmat[keep_idx]
  }

  # C1 diagnostics. The legacy saving scheme and burn-in slicing above are
  # unchanged, not the sample values. Main counters include burn-in;
  # post_burnin excludes it.
  c1_acceptance_rate <- rep(NA_real_, H)
  c1_attempted <- c1_proposal_count > 0
  c1_acceptance_rate[c1_attempted] <-
    c1_accept_count[c1_attempted] / c1_proposal_count[c1_attempted]
  c1_acceptance_rate_post <- rep(NA_real_, H)
  c1_attempted_post <- c1_proposal_count_post > 0
  c1_acceptance_rate_post[c1_attempted_post] <-
    c1_accept_count_post[c1_attempted_post] / c1_proposal_count_post[c1_attempted_post]
  output$c1 <- list(
    version = "iw_mh_C1_only_v1",
    driver_version = "C1_integrated_v1",
    proposal = c1_proposal,
    n_steps = c1_n_steps,
    nu = c1_nu,
    kappa = m + 1,
    counter_scope = "all_iterations_including_burnin",
    niter = S,
    burnin = burnin,
    accepted = c1_accept_count,
    proposed = c1_proposal_count,
    acceptance_rate = c1_acceptance_rate,
    exact_empty_component_draws = c1_empty_draw_count,
    diagnostics = data.frame(
      component = seq_len(H),
      accepted = c1_accept_count,
      proposed = c1_proposal_count,
      acceptance_rate = c1_acceptance_rate,
      exact_empty_component_draws = c1_empty_draw_count
    ),
    post_burnin = data.frame(
      component = seq_len(H),
      accepted = c1_accept_count_post,
      proposed = c1_proposal_count_post,
      acceptance_rate = c1_acceptance_rate_post,
      exact_empty_component_draws = c1_empty_draw_count_post
    ),
    latent_rescaling = FALSE,
    latent_check_count = c1_latent_check_count,
    other_known_mcmc_issues_fixed = FALSE
  )

  speed1_info$design_cache <- .bnpmccr_speed1_design_stats(mprop1$speed1_design)
  speed1_info$current_likelihood_cache <- list(hits=speed1_likelihood_hits,misses=speed1_likelihood_misses)
  speed1_info$shared_psbp_emission_builds <- speed1_emission_builds
  output$speed1 <- speed1_info
  output$rprop1 <- .bnpmccr_rprop1_finish(rprop1)
  output$mprop1 <- .bnpmccr_mprop1_finish(mprop1)
  # MPROP2_BEGIN_FINISH
  output$mprop2 <- .bnpmccr_mprop2_finish(mprop2)
  output$knot_swap <- .bnpmccr_kswap_finish(knot_swap)
  output$birth_death <- .bnpmccr_bd_finish(mprop2)
  output$count_guided <- count_guided_control
  output$count_guided$updates <- .bnpmccr_mh_updates_summary(mprop1, mprop2)
  output$count_guided$updates <- output$count_guided$updates[
    output$count_guided$updates$response_type %in% c("binomial", "negative binomial"), , drop = FALSE]
  output$birth_death$count_override <- count_guided_control
  if (length(selected_count_guided))
    output$mprop2$index_selection <- "Count override: uniform block, balanced birth/death, uniform candidate; see count_guided and birth_death. Other families retain their existing selection."
  output$negbin_slope_moves <- list(
    version = "negbin_slope_moves_v1_20261027", predictor_block = 2L,
    guided = negbin_slope_guided, swap_steps = as.integer(negbin_slope_swap_steps),
    scope = "Legacy negative-binomial first-slope controls; new per-block swaps are reported separately in marginal_swaps",
    knot_steps = mprop2$control$steps,
    target_changed = FALSE, prior_changed = FALSE, basis_changed = FALSE)
  if (negbin_slope_guided)
    output$birth_death$additional_guided_blocks <- data.frame(
      response_type = "negative binomial", predictor_block = 2L,
      total_knot_attempts_per_margin_iteration = mprop2$control$steps)
  if (output$birth_death$method != "legacy") {
    output$mprop2$additional_variant <- output$birth_death[c("version", "method", "types")]
    output$mprop2$index_selection <- "See birth_death for selected families; legacy uniform for other families."
  }
  output$gamma_intercept_extra <- gamma_intercept_control
  output$gamma_knot_moves <- c(gamma_moves, list(
    updates = .bnpmccr_gamma_guided_summary(mprop1, mprop2, knot_swap)))
  # PSBPROP1_BEGIN_OUTPUT
  output$psbprop1 <- .bnpmccr_psbprop1_finish(psbprop1)
  # PSBPROP1_END_OUTPUT
  # PSBPROP2_BEGIN_OUTPUT
  output$psbprop2 <- .bnpmccr_psbprop2_finish(psbprop2)
  # PSBPROP2_END_OUTPUT
  # MPROP2_END_FINISH
  if (rprop1$method != "scatter") output$c1$driver_version <- "RPROP1_integrated_v1"

  # C2 metadata is additive; output$c1 continues to identify the C1 kernel only.
  # Zero audit counts with checks_enabled=FALSE mean not checked, not passed.
  output$c2 <- list(
    version = "C2_state_copy_v1",
    gamma_margins = gamind,
    checks_enabled = c2_check_state,
    counter_scope = "all_iterations_including_burnin",
    diagnostics = data.frame(
      margin = gamind,
      coefficient_backend_checks = c2_coefficient_backend_checks[gamind],
      coefficient_transform_checks = c2_coefficient_transform_checks[gamind],
      shape_transform_checks = c2_shape_transform_checks[gamind],
      coefficient_rejection_checks = c2_coefficient_rejection_checks[gamind],
      shape_rejection_checks = c2_shape_rejection_checks[gamind]
    ),
    current_gamma_refresh = "before_coefficient_proposal",
    tail_policies_unchanged = FALSE, # C4 replaces the two former policies by one helper.
    other_known_mcmc_issues_fixed = FALSE
  )

  # C3 counts describe this run; a disabled audit reports NA differences,
  # not a zero difference or a claim that the backend has been checked.
  output$c3 <- list(
    version = "C3_working_response_v1",
    margins = c3_margins,
    refresh_enabled = TRUE,
    checks_enabled = c3_check_state,
    refresh_location = "immediately_before_sampleGammaCpp2",
    comparison = "knot_input_vs_updateCoefficients2_returned_ZTilde",
    relative_tolerance = c3_tolerance,
    counter_scope = "all_iterations_including_burnin",
    niter = S,
    burnin = burnin,
    diagnostics = data.frame(
      margin = c3_margins,
      response_type = responseType[c3_margins],
      refresh_count = c3_refresh_count[c3_margins],
      check_count = c3_check_count[c3_margins],
      max_abs_difference = c3_max_abs_difference[c3_margins],
      stringsAsFactors = FALSE
    ),
    post_burnin = data.frame(
      margin = c3_margins,
      response_type = responseType[c3_margins],
      refresh_count = c3_refresh_count_post[c3_margins],
      check_count = c3_check_count_post[c3_margins],
      max_abs_difference = c3_max_abs_difference_post[c3_margins],
      stringsAsFactors = FALSE
    ),
    other_known_mcmc_issues_fixed = FALSE
  )

  # Policy metadata, not a claim that a long-chain validation was run.
  output$c4 <- list(
    version = "C4_tail_numerics_v1",
    backend_version = c4NumericsVersion(),
    truncated_normal = "shared normal/uniform/exponential rejection sampler",
    interval_likelihood = "log tails; scaled 16-point quadrature for short intervals",
    count_bounds = "shared complementary-tail CDF-to-normal transform",
    gamma_transform = "shared unit-scale Gamma log-tail transform",
    gamma_density = "unit-scale Gamma density plus log Jacobian",
    interval_probability_floor = FALSE,
    artificial_count_intervals = FALSE,
    gamma_cdf_clipping = FALSE,
    input_copy_C2_preserved = TRUE,
    unresolved_numerics = "stop with error, never substitute a bound/probability/draw",
    psbp_sampler_updated = TRUE,
    psbp_weight_floor_unchanged = FALSE, # updated in PSBP_knot_logweights_v1
    psbp_and_knot_prior_fixed = TRUE     # scoped changes; not whole-sampler certification
  )

  # PSBP and knot metadata are additive. Existing C1-C4 diagnostics and saved
  # draws retain their names. New histories follow keep_burnin like other draws.
  psbp_keep <- if (!keep_burnin && burnin > 0L) seq.int(burnin + 1L, S) else seq_len(S)
  output$psbp <- list(
    version = "PSBP_knot_logweights_v1",
    backend_version = psbpKnotVersion(),
    active_sticks = psbp_active,
    last_component_has_stick = FALSE,
    empty_rule = "joint prior draw of optional knots, g, intercept, active coefficients",
    singleton_rule = "same collapsed-Gibbs and Gaussian update as any nonempty reached set",
    full_design_prior = TRUE,
    g_prior_shape = 0.5,
    g_prior_scale = n / 2,
    weight_floor = FALSE,
    weight_arithmetic = "log lower/upper normal tails, residual last component, log-sum-exp allocation",
    checks_enabled = psbp_check_state,
    check_count = psbp_check_count,
    check_count_post_burnin = psbp_check_count_post,
    max_predictor_error = psbp_max_predictor_error,
    max_predictor_error_post_burnin = psbp_max_predictor_error_post,
    min_log_weight = psbp_min_log_weight,
    min_log_weight_post_burnin = psbp_min_log_weight_post,
    below_legacy_floor_count = psbp_below_old_floor,
    below_legacy_floor_count_post_burnin = psbp_below_old_floor_post,
    counter_scope = "all_iterations_including_burnin; post_burnin excludes burnin",
    diagnostics = data.frame(stick = psbp_active,
      empty_prior_draws = psbp_empty_count,
      singleton_updates = psbp_single_count,
      multiple_updates = psbp_multiple_count),
    post_burnin = data.frame(stick = psbp_active,
      empty_prior_draws = psbp_empty_count_post,
      singleton_updates = psbp_single_count_post,
      multiple_updates = psbp_multiple_count_post),
    reached_history = psbp_reached_history[psbp_keep, , drop = FALSE],
    selected_knot_history = psbp_knot_history[psbp_keep, , drop = FALSE],
    history_iteration = psbp_keep,
    final_gamma = matrix(psbp_gamma_current, nrow = p2, ncol = H)[, psbp_active, drop = FALSE]
  )
  output$knot_prior <- list(
    version = "PSBP_knot_logweights_v1",
    marginal_backend_version = marginalKnotVersion(),
    count_distribution = "geometric on 0,...,L, normalized after truncation",
    conditional_subset = "uniform among subsets of the drawn size",
    optional_only = TRUE,
    marginal_independent_predictor_blocks = TRUE,
    omegaM = omegaM, omegaC = omegaC,
    marginal_optional_per_block = num_basis - 2L,
    psbp_optional_per_stick = p2 - 1L,
    coefficient_dimension_in_g_includes_linear = TRUE,
    legacy_omega_parameter_values_unchanged = TRUE
  )

  class(output) <- "bnpmccr_fit"
  if (profile_on) {opt7TimingExit(); opt7TimingExit()}
  opt7TimingFinish(TRUE)
  opt7_timing_finished <- TRUE
  output$opt7 <- list(version = coefficientMHOptimizationVersion(), mode = opt7_mode,
    bit_identical_to_opt6 = FALSE, response_types_optimized = c("gamma", "binomial", "negative binomial"))
  output$opt8 <- list(version = optimization8Version(), modes = opt8_modes)
  output$opt9 <- list(version = optimization9Version(), modes = opt9_modes,
    immutable_prior_design = !is.null(opt9_design),
    initial_rng_state = opt9_initial_rng,
    final_rng_state = if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
      get(".Random.seed", envir = .GlobalEnv) else NULL,
    roundoff_tolerated = TRUE, target_or_proposal_changed = rprop1$method != "scatter" || mprop1$method == "local")
  output$opt10 <- list(version = optimization10Version(), modes = opt10_modes,
    initial_rng_state = output$opt9$initial_rng_state,
    final_rng_state = output$opt9$final_rng_state)
  output$opt11 <- list(version = optimization11Version(), modes = opt11_modes,
    spline_representation = !is.null(opt11_spline), spline_min_n = .bnpmccr_opt11_spline_min_n(), requested_threads = getOption("bnpmccr.opt11.threads", 2L),
    initial_rng_state = output$opt9$initial_rng_state,
    final_rng_state = output$opt9$final_rng_state)
  output$speed6 <- list(mode = speed6_mode,
    version = "conjugate_call_local_handoff_speed6_v1")
  output$speed7 <- list(mode = speed7_mode,
    version = "paired_exact_interval_arithmetic_speed7_v1")
  output$speed8 <- list(mode = speed8_mode, version = .bnpmccr_speed8_version(),
    column_moves = .bnpmccr_speed8_columns(), target_changed = FALSE,
    transition_changed = FALSE, scope = "SPEED8 deterministic calculations only")
  output$implementation <- if (gaussian_dense_start) "speed8_scalarfix_gdense_gamma01_mh_v1" else
    "speed8_scalarfix_g05_gamma01_v1"
  output$gamma_parallel <- gammaParallelInfo(as.integer(threads), as.integer(nrow(Y)))
  output$block_timing <- opt7TimingSnapshot()
  output$scalar_fix <- .bnpmccr_scalarfix_finish(scalarfix_diag, output$rprop1$method)
  output$mh_update_setting <- mh_update_setting
  output$mh_updates <- .bnpmccr_mh_updates_summary(mprop1, mprop2)
  if(any(marginal_mala_state$enabled)) {
    selected <- which(marginal_mala_state$enabled)
    output$mh_updates$knot_steps[selected] <- output$mh_updates$knot_steps[selected]+1L
    output$mh_updates$knot_steps_include_initial_separated <- marginal_mala_state$enabled
  }
  .bnpmccr_mh_updates_check_fit(output)
  output$opt9$target_or_proposal_changed <- isTRUE(output$opt9$target_or_proposal_changed) || any(responseType == "Gaussian")
  if (!is.null(native_gamma_handle)) output$native_gamma <- nativeGammaInfo(native_gamma_handle)
  output$gamma_tempered <- .bnpmccr_gamma_tempered_finish(gamma_tempered_state)
  if (!is.null(native_counts_handle)) output$native_counts <- nativeCountsInfo(native_counts_handle)
  if (!is.null(native_conjugate_handle)) output$native_conjugate <- nativeConjugateInfo(native_conjugate_handle)
  if (!is.null(native_correlation_handle)) output$native_correlation <- nativeCorrelationInfo(native_correlation_handle)
  if (!is.null(native_psbp_handle)) output$native_psbp <- nativePsbpInfo(native_psbp_handle)
  output$marginal_swaps <- .bnpmccr_marginal_swap_finish(
    marginal_swap_control, native_counts_handle, native_conjugate_handle)
  output$gaussian_bridge <- if (!is.null(native_conjugate_handle))
    nativeGaussianBridgeInfo(native_conjugate_handle) else c(gaussian_bridge_control,
      list(summary=data.frame(),post_burnin=data.frame(),trace=data.frame()))
  output$gaussian_tempered <- if (!is.null(native_conjugate_handle))
    nativeGaussianTemperedInfo(native_conjugate_handle) else c(gaussian_tempered_control,
      list(summary=data.frame(),post_burnin=data.frame(),trace=data.frame()))
  output$gaussian_mixture <- if (!is.null(native_conjugate_handle))
    nativeGaussianMixtureInfo(native_conjugate_handle) else c(gaussian_mixture_control,
      list(summary=data.frame(),post_burnin=data.frame(),trace=data.frame()))
  output$binomial_mala <- .bnpmccr_binomial_mala_finish(binomial_mala_state)
  output$proposal_settings$binomial_coefficient_kernel <- binomial_mala_state$kernel
  if(any(binomial_mala_state$enabled)) {
    output$mprop1$coefficient_acceptance_legacy_only <- FALSE
    output$mprop1$joint_tuning_unchanged <- FALSE
    output$mprop1$update_order <- "Binomial MALA replaces legacy joint step; additional moves unchanged"
    output$opt9$target_or_proposal_changed <- TRUE
  }
  output$marginal_mala <- .bnpmccr_marginal_mala_finish(marginal_mala_state)
  output$proposal_settings$marginal_coefficient_kernel <- marginal_mala_state$kernel
  if(any(marginal_mala_state$enabled)) {
    selected <- which(marginal_mala_state$enabled)
    output$mprop1$coefficient_acceptance_legacy_only <- FALSE
    output$mprop1$joint_tuning_unchanged <- FALSE
    output$mprop2$legacy_joint_unchanged <- FALSE
    output$mprop2$initial_separated_steps <- as.integer(marginal_mala_state$enabled)
    output$mprop1$update_order <- output$marginal_mala$update_order
    output$mprop2$update_order <- output$marginal_mala$update_order
    output$opt9$target_or_proposal_changed <- TRUE
  }
  output$joint_esjd <- .bnpmccr_joint_esjd_finish(joint_esjd_state,coefficient_proposal_var)
  if(joint_esjd_state$enabled) {
    output$mprop1$joint_tuning_unchanged <- FALSE
    output$proposal_settings$joint_tuning <- "ESJD warm-up selection"
  }
  output$weight_block <- .bnpmccr_weight_block_finish(weight_block_state, burnin)
  output$mh_updates$initial_joint_steps <- as.integer(responseType %in% c("gamma", "binomial", "negative binomial"))
  output$update_schedule <- list(nonconjugate = "one legacy joint coefficient/knot MH; guided knot birth/death; optional non-Gamma swaps; fixed-knot local MH",
    gamma_intercept_extra = FALSE, gamma_extra_swaps = 0L,
    local_steps = output$mh_updates$coefficient_steps, guided_steps = output$mh_updates$knot_steps,
    marginal_swap_steps = marginal_swap_control$steps_by_family)
  output$native_sampler <- native_sampler_info
  output$native_correlation$outer_loop_in_R <- FALSE
  output$native_psbp$outer_loop_in_R <- FALSE
  return(output)



}

