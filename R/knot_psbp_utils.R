.bnpmccr_validate_knot_omega <- function(omega, name = "omega") {
  if (!is.numeric(omega) || length(omega) != 1L || !is.finite(omega) ||
      omega <= 0 || omega >= 1) {
    stop(sprintf("`%s` must lie strictly between 0 and 1.", name), call. = FALSE)
  }
  invisible(TRUE)
}

.bnpmccr_knot_log_prior <- function(omega, L, J) {
  .bnpmccr_validate_knot_omega(omega)
  if (!is.numeric(L) || length(L) != 1L || !is.finite(L) || L < 0 ||
      L != floor(L) || L >= .Machine$integer.max || !is.numeric(J) ||
      any(!is.finite(J)) || any(J != floor(J)) || any(J < 0 | J > L)) {
    stop("Invalid optional knot counts.", call. = FALSE)
  }
  # Includes the finite-count normalization; it cancels in a fixed-L MH ratio.
  knotLogPriorCpp(omega, as.integer(L), as.integer(J))
}

.bnpmccr_optional_knot_indices <- function(num_basis, p) {
  stride <- num_basis - 1L
  L <- num_basis - 2L
  if (L == 0L) return(integer(0L))
  as.integer(unlist(lapply(seq_len(p), function(j) {
    p + (j - 1L) * stride + seq.int(2L, stride)
  }), use.names = FALSE))
}

