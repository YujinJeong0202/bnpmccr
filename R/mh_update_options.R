.bnpmccr_mh_updates_steps <- function(x) {
  if (is.null(x)) return(NULL)
  if (is.logical(x) && length(x) == 1L && !is.na(x))
    return(c(coefficient = as.integer(x), knot = as.integer(x)))
  if (!is.numeric(x) || length(x) != 2L || anyNA(x) ||
      any(!is.finite(x)) || any(x < 0) || any(x != floor(x)))
    stop("mh_updates must be NULL, TRUE, FALSE, or c(coefficient, knot) with nonnegative integer counts.", call. = FALSE)
  if (!is.null(names(x))) {
    if (anyNA(names(x)) || anyDuplicated(names(x)) ||
        !setequal(names(x), c("coefficient", "knot")))
      stop("Named mh_updates must use exactly 'coefficient' and 'knot'.", call. = FALSE)
    x <- x[c("coefficient", "knot")]
  }
  if (x[1L] > 100L || x[2L] > 20L)
    stop("mh_updates allows coefficient = 0:100 and knot = 0:20.", call. = FALSE)
  stats::setNames(as.integer(x), c("coefficient", "knot"))
}

.bnpmccr_mh_updates_options <- function(x, base = options()) {
  steps <- .bnpmccr_mh_updates_steps(x)
  if (is.null(steps)) return(list()) # Preserve every legacy option and default.
  types <- c("negative binomial", "binomial", "gamma")
  local <- base[["bnpmccr.mprop1.control"]]
  knot <- base[["bnpmccr.mprop2.control"]]
  if (is.null(local)) local <- list()
  if (is.null(knot)) knot <- list()
  if (!is.list(local) || !is.list(knot))
    stop("bnpmccr.mprop1.control and bnpmccr.mprop2.control must be lists.", call. = FALSE)
  # Keep tuning parameters; only change the selected families and repeat counts.
  local$types <- knot$types <- types
  # Disabled kernels still need a valid underlying control object.
  local$steps <- max(1L, steps[["coefficient"]])
  knot$steps <- max(1L, steps[["knot"]])
  list(bnpmccr.mprop1.method = if (steps[["coefficient"]]) "local" else "off",
       bnpmccr.mprop1.control = .bnpmccr_mprop1_control(local),
       bnpmccr.mprop2.method = if (steps[["knot"]]) "birth_death" else "off",
       bnpmccr.mprop2.control = .bnpmccr_mprop2_control(knot))
}

.bnpmccr_mh_updates_summary <- function(mprop1, mprop2) {
  knot_steps <- as.integer(mprop2$enabled & length(mprop2$optional) > 0L) * mprop2$control$steps
  bd <- mprop2$birth_death
  if (!is.null(bd) && bd$method != "legacy" && !is.null(bd$steps)) {
    selected <- mprop2$enabled & mprop2$response_type %in% bd$types & length(mprop2$optional) > 0L
    knot_steps[selected] <- bd$steps
  }
  cg <- mprop2$count_guided
  if (!is.null(cg)) {
    selected <- mprop2$enabled & cg$steps_by_margin > 0L & length(mprop2$optional) > 0L
    knot_steps[selected] <- cg$steps_by_margin[selected]
  }
  gi <- mprop2$gamma_intercept_extra
  if(!is.null(gi)) {
    at <- mprop2$enabled & mprop2$response_type=="gamma" & length(mprop2$optional)>0L
    knot_steps[at] <- knot_steps[at] + gi$guided_steps
  }
  data.frame(
    margin = seq_along(mprop1$response_type),
    response_type = mprop1$response_type,
    coefficient_steps = as.integer(mprop1$enabled) * mprop1$control$steps,
    knot_steps = knot_steps,
    coefficient_proposed = mprop1$local_count,
    knot_proposed = mprop2$proposed,
    stringsAsFactors = FALSE
  )
}

.bnpmccr_mh_updates_check_fit <- function(fit) {
  allowed <- c("gamma", "negative binomial", "binomial")
  for (name in c("mprop1", "mprop2")) {
    a <- fit[[name]]
    enabled <- if (identical(a$method, "off")) integer() else
      which(fit$responseType %in% a$control$types)
    if (!identical(as.integer(a$enabled_margins), as.integer(enabled)) ||
        any(!fit$responseType[enabled] %in% allowed))
      stop("Unexpected extra MH update scope in ", name, ".", call. = FALSE)
  }
  if (!is.null(fit$mh_updates)) {
    z <- fit$mh_updates
    if (any(z$coefficient_proposed != fit$niter * z$coefficient_steps) ||
        any(z$knot_proposed != fit$niter * z$knot_steps))
      stop("Extra MH proposal counts do not match the requested iterations.", call. = FALSE)
  }
  invisible(TRUE)
}

