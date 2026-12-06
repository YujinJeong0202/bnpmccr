# Experimental, exact-target joint Gaussian/latent proposal. Disabled by default.
.bnpmccr_joint_transport_control <- function(x, responseType) {
  defaults <- list(enabled = FALSE, every = 1L, start = 1L, local_probability = 0.8,
                   radius = 1L, max_swaps = 1L, coefficient_blocks = "intercept", verify = FALSE)
  if (is.logical(x) && length(x) == 1L && !is.na(x)) x <- list(enabled = x)
  if (!is.list(x) || is.null(names(x)) || anyDuplicated(names(x)) ||
      any(!names(x) %in% names(defaults))) stop("Invalid gaussian_latent_transport control.")
  defaults[names(x)] <- x
  z <- defaults
  if (!is.character(z$coefficient_blocks) || length(z$coefficient_blocks) != 1L ||
      !z$coefficient_blocks %in% c("intercept", "all"))
    stop("coefficient_blocks must be 'intercept' or 'all'.")
  for (nm in c("enabled", "verify"))
    if (!is.logical(z[[nm]]) || length(z[[nm]]) != 1L || is.na(z[[nm]]))
      stop(nm, " must be TRUE or FALSE.")
  for (nm in c("every", "start", "radius", "max_swaps")) {
    v <- z[[nm]]
    if (!is.numeric(v) || length(v) != 1L || !is.finite(v) || v < 1 || v != floor(v))
      stop(nm, " must be a positive integer.")
    z[[nm]] <- as.integer(v)
  }
  if (!is.numeric(z$local_probability) || length(z$local_probability) != 1L ||
      !is.finite(z$local_probability) || z$local_probability < 0 || z$local_probability > 1)
    stop("local_probability must be in [0,1].")
  if (z$enabled && (sum(responseType == "Gaussian") != 1L ||
      !any(responseType %in% c("binary", "ordinal", "binomial", "negative binomial"))))
    stop("Joint transport currently requires exactly one Gaussian and at least one discrete margin.")
  z$version <- "gaussian_discrete_rank_transport_v1_20261031"
  if (z$enabled) {
    native_version <- tryCatch(nativeJointTransportVersion(),error=function(e)NA_character_)
    if (!identical(native_version,z$version))
      stop("Recompile and install the joint-transport patch in a fresh R session before enabling it.")
  }
  z
}
