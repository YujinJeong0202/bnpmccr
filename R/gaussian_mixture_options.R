.bnpmccr_gaussian_mixture_control <- function(probability, bridge, tempered) {
  enabled <- !is.null(probability)
  if (enabled) {
    if (!is.numeric(probability) || length(probability) != 1L ||
        !is.finite(probability) || probability < 0 || probability > 1)
      stop("gaussian_bridge_probability must be NULL or a fixed number in [0,1].", call. = FALSE)
    if (bridge$steps != 1L || tempered$steps != 1L ||
        bridge$every != tempered$every || !identical(sort(bridge$blocks), sort(tempered$blocks)))
      stop("Mixture mode requires both Gaussian steps=1, equal every, and matching blocks.", call. = FALSE)
  } else {
    probability <- .5
    if (bridge$steps > 0L && tempered$steps > 0L)
      stop("Set gaussian_bridge_probability to mix the two Gaussian kernels, or enable only one.", call. = FALSE)
  }
  list(version="native_gaussian_bridge_tempered_mixture_v1_20261029", enabled=enabled,
       bridge_probability=as.double(probability), record=bridge$record || tempered$record)
}
