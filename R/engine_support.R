# Fixed numerical policy and native design/trace initialization.

.bnpmccr_opt8_mode <- function(part = NULL) {
  "fast"
}


.bnpmccr_opt9_mode <- function(part = NULL) {
  "fast"
}


.bnpmccr_opt10_mode <- function(part = NULL) {
  "fast"
}


.bnpmccr_opt11_mode <- function(part = NULL) {
  if (!is.null(part) && part %in% c("gram", "bounds")) "off" else "fast"
}

.bnpmccr_opt11_spline_min_n <- function() {
  n <- getOption("bnpmccr.opt11.spline.min_n", 4096L)
  if (!is.numeric(n) || length(n) != 1L || !is.finite(n) || n < 0 || n != floor(n))
    stop("bnpmccr.opt11.spline.min_n must be a nonnegative integer.")
  n
}


.bnpmccr_speed2_version <- function() "psbprop2_numeric_storage_speed2_v1"

.bnpmccr_speed2_mode <- function(part = NULL) {
  "fast"
}


.bnpmccr_speed4_version <- function() "compact_geometry_timing_speed4_v1"

.bnpmccr_speed4_mode <- function(part = NULL) {
  "fast"
}

.bnpmccr_speed4_fit_start <- function() {
  mode <- setNames(vapply(c("geometry", "context"), .bnpmccr_speed4_mode, character(1L)),
                   c("geometry", "context"))
  detail <- getOption("bnpmccr.profile.detail", "coarse")
  if (!is.character(detail) || length(detail) != 1L || is.na(detail) ||
      !detail %in% c("coarse", "full")) stop("bnpmccr.profile.detail must be coarse or full.")
  if (!exists("speed4Version", mode = "function") ||
      !identical(speed4Version(), .bnpmccr_speed4_version()))
    stop("SPEED4 DLL is missing/stale. Restart R and clean-rebuild once.")
  speed4TimingDetail(detail == "full")
  list(version = .bnpmccr_speed4_version(), modes = mode, timing_detail = detail,
       target_changed = FALSE, transition_changed = FALSE,
       note = "Coarse suppresses native fine scopes/work counters, not R-level block elapsed times or MH diagnostics.")
}


.bnpmccr_speed5_version <- function() "selected_design_marginal_pipeline_speed5_v1"

.bnpmccr_speed5_mode <- function(part = NULL) {
  "fast"
}

.bnpmccr_speed5_cache_bytes <- function() {
  x <- getOption("bnpmccr.speed5.cache_bytes",16*1024^2)
  if (!is.numeric(x) || length(x)!=1L || !is.finite(x) || x<0 || x!=floor(x) || x>2^30)
    stop("SPEED5 cache_bytes must be a whole number in [0,2^30].")
  as.double(x)
}

.bnpmccr_speed5_design_token <- function(cache) {
  if (is.null(cache) || .bnpmccr_speed5_mode("selected")=="off") return(NULL)
  cache$speed5_selected
}

.bnpmccr_speed5_fit_start <- function() {
  parts <- c("selected","likelihood","knots")
  modes <- setNames(vapply(parts,.bnpmccr_speed5_mode,character(1)),parts)
  if (!exists("speed5Version",mode="function") || !identical(speed5Version(),.bnpmccr_speed5_version()))
    stop("SPEED5 native backend is missing/stale. Restart R and perform one clean release rebuild.")
  list(version=.bnpmccr_speed5_version(),modes=modes,selected_cache_bytes=.bnpmccr_speed5_cache_bytes(),
    target_changed=FALSE,transition_changed=FALSE,
    note="No prior QR re-expression, tail approximation, proposal change or altered latent schedule.")
}


.bnpmccr_speed8_version <- function() "column_owned_marginal_pipeline_speed8_v1"

.bnpmccr_speed8_mode <- function() {
  "fast"
}

.bnpmccr_speed8_columns <- function() {
  .bnpmccr_speed8_mode() != "off" &&
    .bnpmccr_speed1_mode("columns") == "fast" &&
    .bnpmccr_speed1_mode("current") == "fast" &&
    .bnpmccr_speed5_mode("likelihood") == "fast"
}

