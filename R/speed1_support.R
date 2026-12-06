.bnpmccr_speed1_version <- function() "psbprop2_storage_reuse_speed1_v1"

.bnpmccr_speed1_mode <- function(part = NULL) {
  "fast"
}

.bnpmccr_speed1_on <- function(part = NULL) .bnpmccr_speed1_mode(part) != "off"

.bnpmccr_speed1_row <- function(..., stringsAsFactors = FALSE, row.names = NULL) list(...)

.bnpmccr_speed1_record_init <- function(e) {
  e$speed1_records <- .bnpmccr_speed1_on("buffers")
  e$speed1_row <- if (e$speed1_records) .bnpmccr_speed1_row else data.frame
  e$speed1_tables <- new.env(hash = TRUE, parent = emptyenv())
  e$speed1_counts <- new.env(hash = TRUE, parent = emptyenv())
  invisible(NULL)
}

.bnpmccr_speed1_collect <- function(e, slot, at = NULL) {
  if (e$speed1_records) {
    if (!exists(slot, e$speed1_tables, inherits = FALSE)) return(data.frame())
    n <- get(slot, e$speed1_counts, inherits = FALSE)
    if (!is.null(at) && at != n) stop("SPEED1 incomplete trace: ", slot)
    return(speed1TableFinish(get(slot, e$speed1_tables, inherits = FALSE)))
  }
  x <- e[[slot]]
  if (!is.null(at)) x <- x[seq_len(at)]
  if (!length(x)) return(data.frame())
  rows <- lapply(x, function(a) if (is.data.frame(a)) a else as.data.frame(a, stringsAsFactors = FALSE))
  out <- do.call(rbind, rows); rownames(out) <- NULL; out
}

.bnpmccr_speed1_design <- function(totalW, W, fixed_prior = NULL) {
  e <- new.env(parent = emptyenv()); e$totalW <- totalW; e$W <- W
  e$fixed_prior <- fixed_prior
  e$values <- new.env(hash = TRUE, parent = emptyenv()); e$order <- character()
  e$bytes <- 0; e$hits <- e$misses <- e$evictions <- 0L
  e$cap <- getOption("bnpmccr.speed1.cache_bytes", 64 * 1024^2)
  if (!is.numeric(e$cap) || length(e$cap) != 1L || !is.finite(e$cap) || e$cap < 0)
    stop("bnpmccr.speed1.cache_bytes must be one nonnegative number.")
  e$speed5_selected <- if (.bnpmccr_speed5_mode("selected") != "off")
    speed5SelectedCreate(.bnpmccr_speed5_cache_bytes(),totalW,W) else NULL
  e
}

.bnpmccr_speed1_design_stats <- function(e) {
  if (is.null(e)) return(NULL)
  ans <- list(hits=e$hits, misses=e$misses, evictions=e$evictions, bytes=e$bytes, cap=e$cap)
  if (!is.null(e$speed5_selected)) ans$speed5 <- speed5SelectedStats(e$speed5_selected)
  ans
}

.bnpmccr_speed1_fit_start <- function() {
  speed4_info <- .bnpmccr_speed4_fit_start()
  speed5_info <- .bnpmccr_speed5_fit_start()
  parts <- c("buffers","iw","geometry","current","columns","emissions","timer")
  modes <- setNames(vapply(parts,.bnpmccr_speed1_mode,character(1L)),parts)
  if (any(modes != "off") &&
      (!exists("speed1BufferVersion", mode="function") || !identical(speed1BufferVersion(),.bnpmccr_speed1_version())))
    stop("SPEED1 native backend is missing. Rebuild the package once before fitting.")
  if (exists("speed1TimerMode",mode="function")) speed1TimerMode(modes[["timer"]] != "off")
  speed2_parts <- c("iw","metric","context","storage")
  speed2_modes <- setNames(vapply(speed2_parts,.bnpmccr_speed2_mode,character(1L)),speed2_parts)
  if(any(speed2_modes != "off") &&
      (!exists("speed2Version",mode="function") || !identical(speed2Version(),.bnpmccr_speed2_version())))
    stop("SPEED2 native backend is missing. Restart and clean-rebuild the package.")
  list(version=.bnpmccr_speed1_version(), modes=modes, speed4=speed4_info, speed5=speed5_info,
       speed2=list(version=.bnpmccr_speed2_version(),modes=speed2_modes), target_changed=FALSE,
       transition_changed=FALSE, thinning_added=FALSE, full_posterior_and_records_retained=TRUE)
}

