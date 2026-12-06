# Nonadjacent weight-order block, using the previously tested numerical kernel.
.bnpmccr_weight_runtime_cache <- new.env(parent = emptyenv())

.bnpmccr_weight_python <- function(python = NULL, refresh = FALSE) {
  if (is.null(python)) python <- getOption("bnpmccr.weight_block.python", Sys.getenv("BNPMCCR_PYTHON", ""))
  if (!is.character(python) || length(python) != 1L || is.na(python))
    stop("weight_block_control$python must be an executable path.")
  candidates <- if (nzchar(python)) python else unname(Sys.which(c("python", "python3")))
  candidates <- unique(candidates[nzchar(candidates)])
  for (candidate in candidates) {
    key <- candidate
    if (!refresh && exists(key, .bnpmccr_weight_runtime_cache, inherits = FALSE))
      return(get(key, .bnpmccr_weight_runtime_cache))
    code <- "import sys,numpy,scipy; print(sys.executable); print(sys.version.split()[0]); print(numpy.__version__); print(scipy.__version__)"
    result <- tryCatch(suppressWarnings(system2(candidate, c("-c", shQuote(code)),
      stdout = TRUE, stderr = TRUE)), error = function(e) character())
    if (is.null(attr(result, "status")) && length(result) == 4L && file.exists(result[1L])) {
      answer <- list(python = normalizePath(result[1L], winslash = "/", mustWork = TRUE),
        python_version = result[2L], numpy = result[3L], scipy = result[4L])
      assign(key, answer, .bnpmccr_weight_runtime_cache)
      return(answer)
    }
  }
  stop(paste("Weight block requires Python 3 with NumPy and SciPy.",
    "Set options(bnpmccr.weight_block.python='C:/.../python.exe') or supply",
    "weight_block_control=list(python='C:/.../python.exe').",
    "Install dependencies with that Python: -m pip install numpy scipy.", sep = "\n"), call. = FALSE)
}

.bnpmccr_weight_worker <- function(work, script, python, timeout = 3600) {
  ready <- file.path(work, "ready.txt"); log <- file.path(work, "python.log")
  conn <- NULL; pid <- NA_integer_; sequence <- 0L; healthy <- FALSE; closed <- FALSE
  failure <- function(message) {
    detail <- if (file.exists(log)) paste(tail(readLines(log, warn = FALSE), 12L), collapse = "\n") else ""
    stop(paste(message, detail, sep = "\n"), call. = FALSE)
  }
  cleanup <- function() {
    if (closed) return(invisible(NULL))
    closed <<- TRUE
    if (!is.null(conn)) {
      if (healthy) try({writeLines("STOP", conn); flush(conn)}, silent = TRUE)
      try(close(conn), silent = TRUE)
    }
    if (!healthy && !is.na(pid)) try(tools::pskill(pid), silent = TRUE)
    invisible(NULL)
  }
  ok <- FALSE; on.exit(if (!ok) cleanup(), add = TRUE)
  # Inherited by this child only; restore the parent's environment immediately.
  vars <- c("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS", "PYTHONDONTWRITEBYTECODE")
  old <- Sys.getenv(vars, unset = NA_character_)
  restore <- function() for (nm in vars) {
    if (is.na(old[[nm]])) Sys.unsetenv(nm) else do.call(Sys.setenv, setNames(list(old[[nm]]), nm))
  }
  do.call(Sys.setenv, setNames(as.list(rep("1", length(vars))), vars))
  status <- tryCatch(system2(python, c(shQuote(script), shQuote(work), shQuote(ready), as.character(timeout)),
    stdout = log, stderr = log, wait = FALSE), finally = restore())
  if (status != 0L) failure("Could not start the weight-block worker.")
  deadline <- proc.time()[["elapsed"]] + 30
  while (!file.exists(ready)) {
    if (proc.time()[["elapsed"]] > deadline) failure("Weight-block worker startup timed out.")
    Sys.sleep(.02)
  }
  info <- strsplit(readLines(ready, warn = FALSE)[1L], " ", fixed = TRUE)[[1L]]
  if (length(info) != 3L) failure("Invalid weight-block startup response.")
  pid <- as.integer(info[2L])
  conn <- socketConnection("127.0.0.1", port = as.integer(info[1L]), blocking = TRUE, open = "a+b", timeout = timeout)
  writeLines(paste("HELLO", info[3L]), conn); flush(conn)
  if (!identical(readLines(conn, n = 1L, warn = FALSE), "READY 1")) failure("Weight-block handshake failed.")
  healthy <- TRUE
  request <- function() {
    if (closed) failure("Weight-block worker is closed.")
    sequence <<- sequence + 1L; healthy <<- FALSE
    writeLines(paste("RUN", sequence), conn); flush(conn)
    if (!identical(readLines(conn, n = 1L, warn = FALSE), paste("OK", sequence)))
      failure("Weight-block worker failed; no candidate state was consumed.")
    healthy <<- TRUE
    invisible(NULL)
  }
  ok <- TRUE
  list(request = request, close = cleanup, pid = pid)
}

.bnpmccr_weight_block_init <- function(frame, control) {
  enabled <- !is.null(control) && !identical(control, FALSE)
  defaults <- list(every = 10L, start = 101L, keep_probability = .5,
    df = 5, scale = 1.2, maxiter = 100L, python = NULL, timeout = 3600)
  if (identical(control, TRUE)) control <- list()
  if (enabled && (!is.list(control) || (length(control) &&
      (is.null(names(control)) || anyDuplicated(names(control)) || any(!names(control) %in% names(defaults))))))
    stop("Invalid weight_block_control.")
  ctrl <- if (enabled) utils::modifyList(defaults, control, keep.null = TRUE) else defaults
  for (nm in c("every", "start", "maxiter")) {
    v <- ctrl[[nm]]
    if (!is.numeric(v) || length(v) != 1L || !is.finite(v) || v < 1 || v != floor(v))
      stop("weight_block_control$", nm, " must be a positive integer.")
    ctrl[[nm]] <- as.integer(v)
  }
  for (nm in c("df", "scale", "timeout"))
    if (!is.numeric(ctrl[[nm]]) || length(ctrl[[nm]]) != 1L || !is.finite(ctrl[[nm]]) || ctrl[[nm]] <= 0)
      stop("Invalid weight-block ", nm, ".")
  if (!is.numeric(ctrl$keep_probability) || length(ctrl$keep_probability) != 1L ||
      !is.finite(ctrl$keep_probability) || ctrl$keep_probability < 0 || ctrl$keep_probability > 1)
    stop("keep_probability must be between zero and one.")
  if (enabled && frame$H < 3L) stop("Weight block requires initH >= 3; otherwise set weight_block_control=NULL.")
  e <- new.env(parent = emptyenv()); e$enabled <- enabled; e$control <- ctrl
  e$audits <- list(); e$worker <- NULL; e$work <- NULL; e$runtime <- NULL
  e$close <- function() {
    if (!is.null(e$worker)) e$worker$close()
    # Keep scratch files until R exits: the child writes its shutdown receipt.
    invisible(NULL)
  }
  e$callback <- NULL
  if (!enabled) return(e)
  e$runtime <- .bnpmccr_weight_python(ctrl$python)
  assets <- system.file("python", package = "bnpmccr")
  script <- file.path(assets, "weight_worker.py")
  if (!file.exists(script)) stop("The installed bnpmccr package is missing its Python worker.")
  e$work <- tempfile("bnpmccr_weight_block_"); dir.create(e$work)
  write <- function(x, name) writeBin(as.double(x), file.path(e$work, paste0(name, ".bin")), size = 8L, endian = "little")
  read <- function(name) {
    path <- file.path(e$work, paste0(name, ".bin"))
    readBin(path, "double", n = file.info(path)$size / 8L, size = 8L, endian = "little")
  }
  write(frame$psbp_basis_matrix, "B")
  write(c(frame$omegaC, ctrl$keep_probability, ctrl$df, ctrl$scale, ctrl$maxiter), "config")
  e$callback <- function(f, iteration) {
    started <- proc.time()[["elapsed"]]
    em <- vapply(seq_len(f$H), function(h)
      -.5 * as.numeric(determinant(f$RCurr[[h]], logarithm = TRUE)$modulus) -
        .5 * rowSums((f$latent_z %*% f$invRCurr[[h]]) * f$latent_z), numeric(f$n))
    seed <- sample.int(.Machine$integer.max - 1L, 1L)
    writeBin(as.integer(c(f$n, f$p2, f$H, seed)), file.path(e$work, "header.bin"), size = 4L, endian = "little")
    write(em, "em"); write(f$alpha_h, "alpha"); write(f$psbp_beta_current, "beta")
    write(f$psbp_gamma_current, "mask"); write(f$gh, "gh")
    if (is.null(e$worker)) e$worker <- .bnpmccr_weight_worker(e$work, script, e$runtime$python, ctrl$timeout)
    e$worker$request()
    audit <- read("audit")
    audit_names <- c("accepted", "source", "destination", "log_ratio", "accept_prob", "delta_ll", "delta_prior",
      "mask_q_reverse_minus_forward", "coef_q_reverse_minus_forward", "pair_q_reverse_minus_forward", "destination_knots",
      "proposal_seconds", "keep_selected", "mask_changed", "refreshed_stick", "proposed_first_knots",
      "forward_fit_converged", "reverse_fit_converged")
    if (length(audit) != length(audit_names)) stop("Invalid weight-block audit.")
    names(audit) <- audit_names
    a <- read("alpha_out"); b <- read("beta_out"); mask <- read("mask_out"); g <- read("gh_out")
    order <- as.integer(read("order_out")); real <- seq_len(f$p2 * (f$H - 1L))
    stopifnot(length(a) == f$H, length(g) == f$H, length(b) == f$p2 * f$H,
      length(mask) == length(b), all(is.finite(c(a, b, g))), all(g > 0),
      all(mask %in% c(0, 1)), all(b[real][mask[real] == 0] == 0),
      all(matrix(mask, f$p2, f$H)[1L, seq_len(f$H - 1L)] == 1),
      identical(sort(order), seq_len(f$H)), tail(order, 1L) == f$H)
    f$alpha_h <- a; f$psbp_beta_current <- b; f$psbp_gamma_current <- mask; f$gh <- g
    for (nm in c("RCurr", "invRCurr", "D", "Sigma", "invSigma")) f[[nm]] <- f[[nm]][order]
    f$psbprop2$ids <- f$psbprop2$ids[order]
    f$psbp_linear_predictor <- f$psbp_basis_matrix %*% matrix(b, f$p2, f$H)
    e$audits[[length(e$audits) + 1L]] <- data.frame(iteration = iteration, t(audit),
      wall_seconds = proc.time()[["elapsed"]] - started, seed = seed, row.names = NULL)
    invisible(NULL)
  }
  e
}

.bnpmccr_weight_block_finish <- function(e, burnin) {
  audit <- if (length(e$audits)) do.call(rbind, e$audits) else data.frame()
  post <- if (nrow(audit)) audit[audit$iteration > burnin, , drop = FALSE] else audit
  list(version = "weight_block_keep_redraw_v1_20261106", enabled = e$enabled, control = e$control,
    runtime = e$runtime, attempts = nrow(audit), accepted = if (nrow(audit)) sum(audit$accepted) else 0L,
    post_burnin_attempts = nrow(post), post_burnin_accepted = if (nrow(post)) sum(post$accepted) else 0L,
    wall_seconds = if (nrow(audit)) sum(audit$wall_seconds) else 0, audit = audit,
    nonadjacent_insertion = TRUE, residual_component_fixed = TRUE, truth_used = FALSE,
    coefficient_proposal = "joint fitted Student-t; full forward/reverse density",
    mask_proposal = "fixed mixture: carry masks or redraw one mask in the moved interval",
    placement = "after margins, before collapsed PSBP and fresh allocations/latent gates",
    worker = "one persistent loopback Python process per fit; one R callback per scheduled block")
}
