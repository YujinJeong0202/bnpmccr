.bnpmccr_scalarfix_version <- function() "gaussian_exact_conditional_local_R_v1"

.bnpmccr_scalarfix_init <- function(responseType, niter, burnin) {
  e <- new.env(parent = emptyenv())
  e$responseType <- responseType
  e$niter <- niter
  e$burnin <- burnin
  e$updates <- e$attempts <- e$max_attempts <- numeric(length(responseType))
  e$post_updates <- e$post_attempts <- numeric(length(responseType))
  e
}

.bnpmccr_scalarfix_finish <- function(control, correlation_method) {
  j <- which(control$responseType == "Gaussian")
  if (any(control$updates[j] != control$niter) ||
      any(control$post_updates[j] != control$niter - control$burnin))
    stop("SCALARFIX: Gaussian variance update counts are incomplete.", call. = FALSE)
  diagnostics <- data.frame(
    margin = j, response = control$responseType[j],
    updates = control$updates[j], proposals = control$attempts[j],
    mean_envelope_attempts = control$attempts[j] / control$updates[j],
    max_envelope_attempts = control$max_attempts[j],
    post_burnin_updates = control$post_updates[j],
    post_burnin_proposals = control$post_attempts[j],
    post_burnin_mean_attempts = control$post_attempts[j] / control$post_updates[j]
  )
  list(version = .bnpmccr_scalarfix_version(), source_patch = "scalarfix_source_v1",
       gaussian = "Exact rejection draw from the full conditional of inverse SD",
       gaussian_diagnostics = diagnostics,
       mean_envelope_attempts = if (length(j))
         sum(control$attempts[j]) / sum(control$updates[j]) else NA_real_,
       correlation_method = correlation_method,
       gaussian_transition_changed = length(j) > 0L,
       transition_changed = length(j) > 0L || correlation_method != "scatter",
       target_changed = FALSE, prior_changed = FALSE,
       variance_parameter = "v = d^2; d remains the stored Gaussian SD",
       note = "Envelope acceptance is not an MH acceptance rate or convergence diagnostic.")
}

