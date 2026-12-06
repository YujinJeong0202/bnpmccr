.bnpmccr_mprop2_version <- function() "single_knot_projection_rj_mprop2_v1"

.bnpmccr_mprop2_stop <- function(...) stop("MPROP2: ", ..., call. = FALSE)

.bnpmccr_mprop2_control <- function(x = list()) {
  defaults <- list(types = c("negative binomial", "gamma"), steps = 1L,
                   birth_scale = 1, prior_mix = 0.1, cache_entries = 128L)
  if (!is.list(x) || (length(x) && (is.null(names(x)) || anyNA(names(x)) ||
      any(!nzchar(names(x))) || anyDuplicated(names(x)))))
    .bnpmccr_mprop2_stop("control must be a uniquely named list.")
  if (length(setdiff(names(x), names(defaults))))
    .bnpmccr_mprop2_stop("unknown control: ", paste(setdiff(names(x), names(defaults)), collapse = ", "))
  z <- utils::modifyList(defaults, x, keep.null = TRUE)
  if (!is.character(z$types) || !length(z$types) || anyNA(z$types) || anyDuplicated(z$types) ||
      any(!z$types %in% c("negative binomial", "gamma", "binomial")))
    .bnpmccr_mprop2_stop("types must select negative binomial, gamma and/or binomial.")
  for (key in c("steps", "cache_entries")) {
    a <- z[[key]]
    if (!is.numeric(a) || length(a) != 1L || !is.finite(a) || a != floor(a) || a < 1 ||
        a > (if (key == "steps") 20 else 1024))
      .bnpmccr_mprop2_stop("invalid ", key, ".")
    z[[key]] <- as.integer(a)
  }
  if (!is.numeric(z$birth_scale) || length(z$birth_scale) != 1L ||
      !is.finite(z$birth_scale) || z$birth_scale <= 0)
    .bnpmccr_mprop2_stop("birth_scale must be positive and finite.")
  if (!is.numeric(z$prior_mix) || length(z$prior_mix) != 1L ||
      !is.finite(z$prior_mix) || z$prior_mix < 0 || z$prior_mix > 1)
    .bnpmccr_mprop2_stop("prior_mix must be in [0,1].")
  z
}

.bnpmccr_mprop2_init <- function(response_type, niter, burnin, totalW, W,
                                num_basis, p, omega, local_state) {
  method <- getOption("bnpmccr.mprop2.method", "off")
  if (!is.character(method) || length(method) != 1L || is.na(method) ||
      !method %in% c("off", "birth_death"))
    .bnpmccr_mprop2_stop("bnpmccr.mprop2.method must be off or birth_death.")
  ctrl <- .bnpmccr_mprop2_control(getOption("bnpmccr.mprop2.control", list()))
  record <- getOption("bnpmccr.mprop2.record", method != "off")
  if (!is.logical(record) || length(record) != 1L || is.na(record))
    .bnpmccr_mprop2_stop("record must be TRUE or FALSE.")
  .bnpmccr_validate_knot_omega(omega)
  if (!is.matrix(totalW) || !is.matrix(W) || any(!is.finite(totalW)) ||
      any(!is.finite(W)) || nrow(totalW) != nrow(W) ||
      ncol(W) != p * (num_basis - 1L) || ncol(totalW) != p * num_basis)
    .bnpmccr_mprop2_stop("invalid fixed design dimensions or values.")
  s <- new.env(parent = emptyenv())
  s$method <- method; s$control <- ctrl; s$response_type <- as.character(response_type)
  s$niter <- as.integer(niter); s$burnin <- as.integer(burnin); s$n <- nrow(totalW)
  s$p <- as.integer(p); s$num_basis <- as.integer(num_basis); s$omega <- omega
  s$selected <- which(response_type %in% ctrl$types)
  s$enabled <- seq_along(response_type) %in% s$selected & method == "birth_death"
  s$optional <- .bnpmccr_optional_knot_indices(num_basis, p)
  # Fit owns these designs. The cache is local to this fit and excludes R/g/Y/Z.
  s$totalW <- totalW; s$W <- W
  s$cache <- new.env(hash = TRUE, parent = emptyenv()); s$cache_order <- character()
  s$cache_hits <- s$cache_misses <- 0L
  s$record <- record; s$attempt_at <- s$state_at <- 0L
  .bnpmccr_speed1_record_init(s)
  s$speed1_design <- local_state$speed1_design
  if (.bnpmccr_speed1_on("geometry") && is.null(s$speed1_design))
    s$speed1_design <- .bnpmccr_speed1_design(totalW,W)
  s$attempts <- vector("list", if (record && !s$speed1_records && method != "off") niter * length(s$selected) * ctrl$steps else 0L)
  s$states <- vector("list", if (record && !s$speed1_records) niter * length(s$selected) else 0L)
  s$proposed <- s$accepted <- s$births <- s$deaths <- integer(length(response_type))
  s
}

.bnpmccr_mprop2_finish <- function(s) {
  bind <- function(slot, n) .bnpmccr_speed1_collect(s, slot, n)
  list(version = .bnpmccr_mprop2_version(), method = s$method, control = s$control,
    selected_margins = s$selected, enabled_margins = which(s$enabled), record = s$record,
    proposed = s$proposed, accepted = s$accepted, accepted_births = s$births, accepted_deaths = s$deaths,
    trace = bind("attempts", s$attempt_at), state_trace = bind("states", s$state_at),
    optional_columns = s$optional, cache_hits = s$cache_hits, cache_misses = s$cache_misses,
    legacy_joint_unchanged = TRUE, mprop1_local_unchanged = TRUE, target_changed = FALSE,
    transition_changed = s$method != "off", auxiliary_scale_adapted = FALSE,
    update_order = "legacy complete margin -> single-knot RJ -> own-latent refresh/PIT -> MPROP1 local -> own-latent refresh/PIT",
    index_selection = "uniform among all optional columns; forward/reverse probabilities identical",
    jacobian = "birth: -log(residual_norm); death: +log(residual_norm)",
    no_model_exploration_or_convergence_guarantee = TRUE)
}

