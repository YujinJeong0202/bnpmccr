
`%||%` <- function(x, y) {
  if (is.null(x)) y else x
}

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
      out[, j] <- as.numeric(stats::scale(out[, j]))
    }
  }
  out
}

.bnpmccr_rinvgamma <- function(n, shape, scale) {
  1 / stats::rgamma(n = n, shape = shape, rate = scale)
}

.bnpmccr_log_prior <- function(omega, M, num_knots) {
  num_knots * log(1 - omega) + log(omega) - log(choose(M, num_knots))
}

.bnpmccr_log_dmvnorm <- function(x, mean, sigma) {
  if (length(x) == 0L) {
    return(0)
  }
  mvtnorm::dmvnorm(as.vector(x), mean = mean, sigma = sigma, log = TRUE)
}


.bnpmccr_normal_prior_ratio <- function(proposed_value, current_value, sd) {
  sum(stats::dnorm(proposed_value, mean = 0, sd = sd, log = TRUE)) -
    sum(stats::dnorm(current_value, mean = 0, sd = sd, log = TRUE))
}

.bnpmccr_adapt_positive_tuning <- function(
    current_value,
    acceptance_rate,
    target_rate,
    lower_tolerance,
    upper_tolerance,
    log_step,
    min_value,
    max_value
) {
  updated_log_value <- log(current_value)

  if (acceptance_rate < target_rate - lower_tolerance) {
    updated_log_value <- updated_log_value - log_step
  } else if (acceptance_rate > target_rate + upper_tolerance) {
    updated_log_value <- updated_log_value + log_step
  }

  updated_value <- exp(updated_log_value)
  max(min(updated_value, max_value), min_value)
}

.bnpmccr_adapt_rw_proposal_sd <- function(
    current_sd,
    acceptance_rate,
    target_rate,
    tolerance,
    log_step,
    min_sd,
    max_sd
) {
  .bnpmccr_adapt_positive_tuning(
    current_value = current_sd,
    acceptance_rate = acceptance_rate,
    target_rate = target_rate,
    lower_tolerance = tolerance,
    upper_tolerance = tolerance,
    log_step = log_step,
    min_value = min_sd,
    max_value = max_sd
  )
}

.bnpmccr_adaptation_batch_size <- function(iteration, burnin, batch_size, start_iteration = 1L) {
  if (iteration < start_iteration || iteration > burnin) {
    return(0L)
  }

  iter_since_start <- iteration - start_iteration + 1L
  if (iter_since_start %% batch_size == 0L) {
    return(as.integer(batch_size))
  }
  if (iteration == burnin) {
    return(as.integer(iter_since_start %% batch_size))
  }
  0L
}

.bnpmccr_softmax_rows <- function(x) {
  row_max <- apply(x, 1L, max)
  z <- exp(x - row_max)
  z / rowSums(z)
}

.bnpmccr_require_backend <- function() {
  needed <- c(
    "NaturalCubicBasis",
    "select_knots",
    "sampleGammaCpp2",
    "updateCoefficients2",
    "updateZCurrGamma",
    "updateDiffLike",
    "updateZCurr",
    "compute_Rh",
    "compute_zeta",
    "computeZetaGamma",
    "computeZetaGamma2",
    "update_Z_star",
    "updateDPParameters"
  )
  missing <- needed[!vapply(
    needed,
    exists,
    logical(1),
    mode = "function",
    inherits = TRUE
  )]
  if (length(missing) > 0L) {
    stop(
      "Missing required backend functions in the package namespace: ",
      paste(missing, collapse = ", "),
      call. = FALSE
    )
  }
}

#' Fit Bayesian nonparametric multivariate conditional copula regression
#'
#' Package-oriented refactoring of the original implementation of the
#' Bayesian nonparametric multivariate conditional copula regression model.
#' The function assumes that the spline basis utilities (`NaturalCubicBasis`,
#' `select_knots`) and all backend update functions are already available in
#' the package namespace.
#'
#' @param Y Response matrix with `n` rows and `m` columns.
#' @param covT Numeric covariate used for varying coefficients / PSBP weights.
#' @param predX Predictor matrix (without intercept).
#' @param responseType Character vector of length `ncol(Y)`.
#' @param niter Total number of MCMC iterations.
#' @param burnin Burn-in iterations.
#' @param tau Global prior scale for spline coefficients.
#' @param nTrial Binomial trial sizes, one entry per binomial margin.
#' @param negBinomParInit Initial size parameter(s) for negative-binomial margins.
#' @param AlphaInit Initial shape parameter(s) for gamma margins.
#' @param mean_alpha Mean used for PSBP intercept initialization.
#' @param std Logical; if `TRUE`, non-binary predictors and Gaussian responses
#'   are standardized as in the original code.
#' @param num_basis Number of marginal basis terms per predictor block,
#'   including the linear term.
#' @param initH Truncation level for the PSBP mixture.
#' @param num_basis2 Number of basis terms for the PSBP weight functions.
#' @param tau2 Prior scale for PSBP spline coefficients.
#' @param sdbeta1 Proposal scale for PSBP spline coefficients.
#' @param initAlpha Prior variance for fixed effects.
#' @param ordinal_threshold_prior_sd Prior standard deviation for the normal
#'   prior on transformed ordinal threshold spacings.
#' @param adapt_ordinal_cutpoint_proposals Logical; if `TRUE`, adapt the
#'   random-walk proposal standard deviation used in the ordinal cutpoint
#'   update during burn-in.
#' @param ordinal_cutpoint_adapt_batch Batch size used to compute observed
#'   acceptance rates for ordinal cutpoint adaptation.
#' @param ordinal_cutpoint_adapt_delay Number of initial iterations held at the
#'   initial ordinal cutpoint proposal scale before adaptation begins.
#' @param ordinal_cutpoint_proposal_sd_init Initial random-walk proposal
#'   standard deviation for the transformed ordinal cutpoint spacings.
#' @param ordinal_cutpoint_target_accept Target acceptance rate used when
#'   adapting the ordinal cutpoint proposal during burn-in.
#' @param ordinal_cutpoint_accept_tol Symmetric tolerance around the target
#'   acceptance rate before ordinal cutpoint adaptation is triggered.
#' @param ordinal_cutpoint_adapt_log_step Log-scale multiplicative step size
#'   used when adapting the ordinal cutpoint proposal standard deviation.
#' @param ordinal_cutpoint_min_proposal_sd,ordinal_cutpoint_max_proposal_sd
#'   Lower and upper bounds for the adaptive ordinal cutpoint proposal
#'   standard deviation.
#' @param omegaM,omegaC Knot-selection hyperparameters for the marginal and
#'   copula components.
#' @param verbose Logical; print progress messages when `TRUE`.
#' @param progress_every Progress frequency.
#' @param keep_burnin Logical; if `FALSE`, only post-burn-in draws are returned.
#'
#' @return An object of class `"bnpmccr_fit"`.
#' @export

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
    omegaM = 0.1,
    omegaC = 0.1,
    verbose = interactive(),
    progress_every = 100L,
    keep_burnin = TRUE
){

  .bnpmccr_require_backend()

  Y <- .bnpmccr_as_matrix(Y)
  X <- as.numeric(covT)
  X3 <- .bnpmccr_as_matrix(predX)

  n <- nrow(Y)
  m <- ncol(Y)
  if (length(X) != n) {
    stop("`covT` must have length equal to nrow(Y).", call. = FALSE)
  }
  if (nrow(X3) != n) {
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
  if (num_basis < 2L) {
    stop("`num_basis` must be at least 2.", call. = FALSE)
  }
  if (num_basis2 < 2L) {
    stop("`num_basis2` must be at least 2.", call. = FALSE)
  }
  if (burnin >= niter) {
    stop("`burnin` must be smaller than `niter`.", call. = FALSE)
  }
  if (!is.numeric(ordinal_threshold_prior_sd) || length(ordinal_threshold_prior_sd) != 1L ||
      !is.finite(ordinal_threshold_prior_sd) || ordinal_threshold_prior_sd <= 0) {
    stop("`ordinal_threshold_prior_sd` must be a positive finite scalar.", call. = FALSE)
  }
  if (!is.logical(adapt_ordinal_cutpoint_proposals) || length(adapt_ordinal_cutpoint_proposals) != 1L ||
      is.na(adapt_ordinal_cutpoint_proposals)) {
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

  log_prior <- .bnpmccr_log_prior
  rinvgamma <- .bnpmccr_rinvgamma
  normal_prior_ratio <- .bnpmccr_normal_prior_ratio
  adapt_positive_tuning <- .bnpmccr_adapt_positive_tuning
  adapt_rw_proposal_sd <- .bnpmccr_adapt_rw_proposal_sd
  adaptation_batch_size <- .bnpmccr_adaptation_batch_size
  dmvnorm <- function(x, mean, sigma, log = TRUE) {
    .bnpmccr_log_dmvnorm(x, mean, sigma)
  }

  originalY <- Y
  originalpredX <- X3
  if (std) {
    X3 <- .bnpmccr_scale_nonbinary(X3)
  }
  negBinomPar <- negBinomParInit
  H <- initH
  Xmat <- cbind(`(Intercept)` = 1, X3)

  blockPriorInv <- diag(1/initAlpha, ncol(Xmat))


  ## Initial values for B, Gamma, Z, sigma
  S <- niter
  mC <- sum(responseType == "Gaussian")
  p <- ncol(Xmat)

  if (std) {
    for (k in seq_len(m)) {
      if (responseType[k] == "Gaussian") {
        Y[, k] <- as.numeric(scale(Y[, k]))
      }
    }
  }

  ## for dependent DP
  W_x <- matrix(NA, n, num_basis2) ## intercept
  W_x[,(1:num_basis2)] <- NaturalCubicBasis(X,select_knots(X, num_basis2-2+1) )
  ## centering
  for(j in 1:ncol(W_x)){
    W_x[,j] <- W_x[,j] - mean(W_x[,j])
  }
  #W_x <- (diag(1,n) - matrix(1/n,n,n))%*% W_x
  ## for dependent DP
  #W_x <- matrix(NA, n, num_basis2) ## intercept
  #W_x[,1]<-X
  #W_x[,(2:num_basis2)] <- splines::bs(X,df=3,select_knots(X, num_basis2-3) )[,-num_basis2]

  #W <- matrix(NA, n, (num_basis-1)) ## w.o. intercept
  Wx <- list()
  Ww <- list()
  #W[,(1:(num_basis-1))] <- NaturalCubicBasis(X,select_knots(X, num_basis) )


  ##
  for(j in 1:ncol(Xmat)){
    Ww[[j]] <- matrix(NA, n, num_basis-1)
    Ww[[j]][,(1:(num_basis-1))] <-  as.matrix( NaturalCubicBasis(X,select_knots(X, num_basis - 2) ))
    for( i in 1:ncol(Ww[[j]]) ){
      Ww[[j]][,i] <- Ww[[j]][,i] - mean(Ww[[j]][,i])
    }
    #Ww[[j]][,(1:(num_basis-1))] <- (diag(1,n) - matrix(1/n, n,n )) %*% Ww[[j]]
  }



  for(j in 1:ncol(Xmat)){
    Wx[[j]] <- Xmat[,j]*Ww[[j]]
  }

  p2 <- ncol(W_x)

  WXBmat <- c()

  for(j in 1:ncol(Xmat)){WXBmat <- cbind(WXBmat, Wx[[j]] )} ## [X1()W1,..,Xp()Wp]

  W <- WXBmat
  ## projection
  #orthX <- Xmat %*% solve( t(Xmat) %*% Xmat ) %*% t(Xmat)
  #W <- (diag(1,n) - orthX ) %*% WXBmat

  g <- rep(tau, p * m)
  var_z <- matrix(1, n,m)
  negind <- which(responseType=="negative binomial")
  gamind <- which(responseType == "gamma")
  binomind <- which(responseType == "binomial")
  var_z[,negind] <- rep(4,n)
  var_z[,binomind] <- rep(1.4,n)
  var_z[,gamind] <- rep(1.5,n)
  accRatiok <- numeric(m)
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

  #den_seq <- expand.grid(seq(0.0001,0.9999,length=20),seq(0.0001,0.9999,length=20))# nx by 2
  #den_seq <- as.matrix(den_seq)


  posterior_samples <- list()
  posterior_samples$beta <- matrix(NA, S, (ncol(W) + ncol(Xmat))*m )
  posterior_samples$beta_x <- matrix(NA, S, p2*H)
  posterior_samples$gamma <- matrix(NA, S, (ncol(W) + ncol(Xmat))*m ) # 1,1,1,1,,,0,1,0,...
  #posterior_samples$gamma2 <- matrix(NA, S, p2*H)
  #posterior_samples$f <- matrix(NA, S , n*m)
  #posterior_samples$beta_x2 <- matrix(NA, S, pFixed2*m)
  #posterior_samples$f2 <- matrix(NA, S , n*m*(ncol(X3)+1))
  #posterior_samples$f3 <- matrix(NA,S,n*m)
  #posterior_samples$fx <- matrix(NA, S, n*H)
  posterior_samples$g <- matrix(0, S, p*m )
  posterior_samples$g_h <- matrix(0, S, H)
  # posterior_samples$zcurr <- matrix(NA, S, n*m)
  #posterior_samples$PI <- matrix(NA, S, n*H)
  #posterior_samples$proposed_beta <- matrix(NA, S, n)
  #posterior_samples$proposed_beta2 <- matrix(NA, S, n)
  #posterior_samples$Rh <- matrix(NA, S, n)
  posterior_samples$numPI <- matrix(NA, S, H)
  #posterior_samples$Rcurr <- matrix(NA,S, m*m)
  posterior_samples$d <- matrix(NA, S, m)
  #posterior_samples$proposed_sigma <-rep(NA,S)
  #posterior_samples$MU_X <- rep(NA, S)
  posterior_samples$alpha_h <- matrix(NA, S, H)
  posterior_samples$neg <- matrix(NA, S, length(negBinomPar))
  #posterior_samples$Zindex <- matrix(NA, S, n)
  Rsave <- list()
  cutpointsave <- list()
  negparsave <- list()
  gammaparsave <- list()
  SS <-0
  gh <- rep(tau2, H)
  dpropormat <- matrix(1,n,m)
  #estimated_density <- matrix(NA, S, nrow(den_seq))

  ############################  Initial values for each parameter
  ## gamma

  ## gamma

  Gammacurr <- c(rep(1,ncol(Xmat)),rbinom( ncol(W), 1, 0.1)  )## intercept + basis mat
  for(j in 1:ncol(Xmat)){
    Gammacurr[(ncol(Xmat) + 1 + (num_basis-1)*(j-1))] <- 1
  } ## t 부분 항상 1이 되게

  Gammacurr <- rep( Gammacurr , m)

  ##

  Gammacurr_x <- rbinom(p2*H,1,0.1) ###########################################3333
  ind <- rep(NA, H )
  if(H == 1){
    for(kk in c(0))
    {
      ind[(kk  + 1) : (kk + 1)] <- 1 + (kk * (p2-1) + kk *1)
    }
  }else{
    for(kk in c(0, 1 : (H - 1)))
    {
      ind[(kk  + 1) : (kk + 1)] <- 1 + (kk * (p2-1) + kk *1)
    }
  }
  Gammacurr_x[ind] <- 1

  ## beta
  BCurr<-rep(0,(ncol(Xmat) + ncol(W))*m )
  BCurr[which(Gammacurr!= 0)] <- rnorm(length(which(Gammacurr != 0)), 0, 0.01)

  #aCurr <- rep(0,m) ## m by 1 vector
  #Bcurrw <- rep(0, p1*m)
  #for(k in 1:m){
  #  Bcurrw[((k-1)*p1+1):(k*p1)] <- BCurr[((k-1)*(p1*(ncol(X3)+1)+1) + 1):((k-1)*(p1*(ncol(X3)+1)+1) + p1 )]
  #}
  WB <- matrix(NA, n, m)
  #aj <- matrix(NA, n, m)

  totalW <- cbind(Xmat, W)

  for(k in 1:m){
    WB[,k] <- totalW %*% BCurr[((k-1)*(p + ncol(W)) + 1):(k*(p + ncol(W)))]
  }

  #  for(k in 1:m){
  #    ind<-1:m
  ## NAInd <- NA_Y[[k]]  ## ?
  #    start <- (k - 1) * (ncol(Xmat) + ncol(W)) + 1
  #    end <- k * (ncol(Xmat) + ncol(W ))

  #    if(responseType[k] == "binomial"){

  #      initW <- totalW[,which(Gammacurr[start:end]==1)]
  #      lm1 <- lm(Y[,k] ~ 0 +initW)
  #      BCurr[which(Gammacurr[start:end]!= 0)]<-  lm1$coefficients
  #    }
  #  }

  #XTX <- (t(Xmat) %*% Xmat)

  #for(k in 1:m){
  #  aj[,k] <- J * BCurr[k]
  #}

  ## beta_x
  BCurr_x<-rep(0,p2*H)
  BCurr_x[which(Gammacurr_x!= 0)] <- rnorm(length(which(Gammacurr_x != 0)), 0 , sdbeta1)
  #BCurr_x[1] <- rnorm(1, 0.3, 0.01)
  BMat_x <- matrix(BCurr_x, nrow= H, ncol= p2, byrow = TRUE)
  WB_x <- matrix(NA, n, H)

  for (i in 1 : n)
  {
    for(h in 1 : H)
    {
      WB_x[i, h] <- sum(W_x[i, ] * BMat_x[h, ])
    }
  }

  acceptratio <- rep(0, m)

  #BCurrfixed <- rnorm(pFixed2*m, 0, 0.01)

  ## H number of Rs
  D <- list()
  RCurr <- list()
  invRCurr <- list()
  invSigma <- list()
  Sigma <- list()
  Wmat <- list()
  #d<-list()

  for( h in 1:H ){
    D[[h]] <- diag(rep(1,m)) # Initial value
    #d[[h]] <- diag(D[[h]])
    RCurr[[h]] <- diag(rep(1,m))
    invRCurr[[h]] <- solve(RCurr[[h]])
    invSigma[[h]] <- diag(1/ diag(D[[h]])) %*% invRCurr[[h]] %*% diag(1/ diag(D[[h]]))
    Sigma[[h]] <- solve(matrix(invSigma[[h]],m,m))
  }

  d<-rep(1,m)
  d2 <- rep(1,m)
  #which(Gammacurr!=0)
  ### Initial value for cut point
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


  ########## Initial values Z ##########
  ZCurr <- matrix(0, n, m)
  if (mC > 0)
  {
    ZCurr[, which(responseType == "Gaussian")] <- Y[, which(responseType == "Gaussian")] - WB[, which(responseType == "Gaussian")]
    ZCurr[, which(responseType == "Gaussian")] <- ZCurr[, which(responseType == "Gaussian")]/sqrt(d[which(responseType == "Gaussian")])
  }

  mu <- sigma <- TU <- TL <- matrix(NA, n, m)
  TUProp <- TLProp <- rep(NA, n)
  #XB <- matrix(NA, n, m)
  #for(k in 1:m){
  #  XB[,k] <- X2 %*% BCurrfixed[(pFixed2*(k-1)+1):(pFixed2*k)]
  #}

  ZTilde <- ZCurr + WB

  Z_star <- matrix(NA, n, H-1)
  ## Indicator variable
  #Z_ind <- sample(1:H, n, replace = TRUE, prob=rep(1/H,H)) ## Initial value
  Z_ind <- rep(1,n)
  copula_prob <- matrix(0, n, H)
  copula_prob[1,] <- c(1,rep(0,H-1))
  #pi_prob <- rep(1/H, H)
  num_pi <- rep(0, H)
  num_pi2 <- rep(0,H)
  Rh <- rep(1, n)
  #alpha_h <- rep(-0.5, H)
  alpha_h <- rnorm(H, mean_alpha, 0.1)
  #dh<-rep(1,n)
  #d2 <- rep(NA,n)


  dpropor <- matrix(1,n,m)
  batch <- 50
  delRate <- 0.05
  #######################################################
  ##
  ##     starting MCMC
  ##
  #######################################################

  for(s in 1: S){
    countbinom = countnegbinom = countgamma= 0


    ## update parameters of marginals
    for(k in 1:m){
      ind<-1:m
      ## NAInd <- NA_Y[[k]]  ## ?
      start <- (k - 1) * (ncol(Xmat) + ncol(W)) + 1
      end <- k * (ncol(Xmat) + ncol(W ))
      gammaind <- which(Gammacurr[start : end] > 0)

      if(responseType[k]=="Gaussian"||responseType[k]=="binary"||responseType[k]=="ordinal" ){

        ## Rh
        Rh <- compute_Rh(invRCurr, Z_ind, k)

        ## zeta
        zeta <- compute_zeta(ZCurr, invRCurr, Z_ind, k)

        # sample gamma
        #totalW <- cbind(Xmat, W)
        # W 만 basis selection하면 됨
        Gammacurr  <- sampleGammaCpp2(Gammacurr, totalW, Xmat, W, blockPriorInv,
                                      d, Y, ZTilde, responseType, g,
                                      num_basis, p, k, start-1, end-1, omegaM, Rh, zeta)

        gammaind <- which(Gammacurr[start : end] > 0)
        Wgamma <- totalW[,gammaind]

      }else{
        ## binomial, negative binomial, gamma
        # propose gamma

        newGamma <- rep(NA, end-start + 1)
        newGamma[1:p] <- rep(1,p)
        ## intercept, t part는 항상 포함
        ind1 <- 1
        ind2 <- p*num_basis
        subGamma <- Gammacurr[start:end]
        subGammaprop <- rep(0, end-start + 1 )
        subGammaprop[1:p] <- rep(1,p)

        ## t term is always included
        lengthGamma <-  end-start + 1 - p*2 ## t part 제외
        subGamma2 <- rep(NA, lengthGamma)

        l<- 1
        for(q in (ind1+p):ind2){
          if( (q-p) %% (num_basis-1) != 1 ){
            subGamma2[l] <- subGamma[q]
            l <- l+1
          }
        }
        propj <- sample(1:lengthGamma, 1 )
        propj_value <- sample(c(0,1),1,0.5)
        subGamma2[propj] <- propj_value
        ##loggammapropratio <- gammaprop[[2]]

        #loggammapropratio <- loggammapropratio + subloggammapropratio
        l <- 1
        ##gammaprop1 <- rep(0, (lengthGamma))
        ##gammaprop1[gammaprop[[1]]] = 1
        gammaprop1 <- subGamma2

        for(q in (ind1+p):ind2){
          if( (q-p) %% (num_basis-1) != 1 ){
            #subGamma2[l] <- subGamma[q - p- start + 1]
            subGammaprop[q] <- gammaprop1[l]
            l <- l+1
          }else{
            subGammaprop[q] <- 1
          }
        }


        # gammaprop[[1]] <- c(1, gammaprop[[1]] + 1)

        logpriorgamma <- log_prior(omegaM,  M = lengthGamma , num_knots= sum(gammaprop1) ) -
          log_prior(omegaM, M = lengthGamma, num_knots = sum( Gammacurr[start:end]) - 2*p  )

        #logpriorgamma <- logpriorgamma + sublogpriorgamma

        newGamma <- subGammaprop


        gammaind <- which(Gammacurr[start : end] > 0)
        gammastar <- which(newGamma > 0)

        # Gammacurr의 X 및 betacurr
        if(length(gammaind)>0){

          Wgamma <- totalW[,gammaind]
          B_k <- BCurr[start:end]
          B_kgamma <- B_k[gammaind]
          WBgamma <- Wgamma %*% as.matrix(B_kgamma)

        } else {
          Wgamma <- matrix(0, nrow = n, ncol = 0)
          B_k <- BCurr[start:end]
          B_kgamma <- numeric(0L)
          WBgamma <- rep(0, n)
        }

        ## proposed된 gamma의 X
        Wgammastar <- totalW[,gammastar]
      }




      ## Rh
      Rh <- compute_Rh(invRCurr, Z_ind, k)


      #####################
      ##  propose beta
      #####################

      #posterior_samples$Rh[s,]<-Rh
      #dpropormat <- matrix(1, n, m)
      dpropormat[,which(responseType=="gamma")] <- dpropor[,which(responseType == "gamma")]
      if(responseType[k] %in% c("Gaussian", "binary", "ordinal")){

        coef_results <- updateCoefficients2(k-1,as.character(responseType[k]), d, ZCurr, WB,
                                            invRCurr, Z_ind, Gammacurr, start-1, end-1,
                                            totalW, Xmat, p, num_basis, g,
                                            blockPriorInv, Rh, Y, var_z, W, rep(0,n),
                                            matrix(0, n, 2), countgamma,  gammaAlpha,
                                            countnegbinom, negBinomPar,
                                            countbinom, nTrial, RCurr, dpropormat, s)

        Bprop <- coef_results[[1]]
        ZTilde[,k] <- coef_results[[2]]


      }else if(responseType[k] %in% c("binomial", "negative binomial")){
        #  Rcpp::sourceCpp("C:/rcpp_project/update_coeff_mod.cpp")

        coef_results <- updateCoefficients2(k-1, as.character(responseType[k]), d, ZCurr, WB,
                                            invRCurr, Z_ind, Gammacurr, start-1, end-1,
                                            totalW, Xmat, p, num_basis, g,
                                            blockPriorInv, Rh, Y, var_z, W, newGamma,
                                            Wgammastar, countgamma, gammaAlpha,
                                            countnegbinom, negBinomPar,
                                            countbinom, nTrial, RCurr, dpropormat, s)

        Bprop <- coef_results[[1]]
        muprop_OLD <- coef_results[[2]]
        inv_V_OLD <- coef_results[[3]]
        inv_bdiagmat_OLD <- coef_results[[4]]
        muprop <- coef_results[[5]]
        inv_V <- coef_results[[6]]
        inv_bdiagmat <- coef_results[[7]]
        ZTilde[,k] <- coef_results[[8]]
        #    var_z <- coef_results[[9]]
        ZTilde_new <- coef_results[[11]]
        countnegbinom <- coef_results[[12]]
        negBinomPar <- coef_results[[13]]
        countbinom <- coef_results[[14]]
        nTrial <- coef_results[[15]]
        TLProp <- coef_results[[16]]
        TUProp <- coef_results[[17]]

      }else{
        ## gamma
        #Rcpp::sourceCpp("C:/rcpp_project/update_coeff_mod.cpp")

        coef_results <- updateCoefficients2(k-1, as.character(responseType[k]), d, ZCurr, WB,
                                            invRCurr, Z_ind, Gammacurr, start-1, end-1,
                                            totalW, Xmat, p, num_basis, g,
                                            blockPriorInv, Rh, Y, var_z, W, newGamma,
                                            Wgammastar, countgamma, gammaAlpha,
                                            countnegbinom, negBinomPar,
                                            countbinom, nTrial, RCurr, dpropormat, s)
        Bprop <- coef_results[[1]]
        muprop_OLD <- coef_results[[2]]
        inv_V_OLD <- coef_results[[3]]
        inv_bdiagmat_OLD <- coef_results[[4]]
        muprop <- coef_results[[5]]
        inv_V <- coef_results[[6]]
        inv_bdiagmat <- coef_results[[7]]
        ZTilde[,k] <- coef_results[[8]]
        # var_z <- coef_results[[9]]
        countgamma <- coef_results[[10]]
        ZTilde_new <- coef_results[[11]]

      }


      ## XB prop계산
      if(responseType[k] %in% c("Gaussian", "binary","ordinal")){
        if (length(gammaind) > 0)
        {
          WBprop<-(as.matrix(totalW[, gammaind]) %*% (Bprop) )[, 1]
        }else {
          WBprop <- rep(0,n)
        }
      }else{ ## binomial, negative binomial

        WBprop<-(as.matrix(totalW[,gammastar]) %*% (Bprop) )[, 1]


      }


      #if(k==1){
      #  posterior_samples$proposed_beta[s,] <- WBprop +alphaProp
      #}else if(k==2){
      #  posterior_samples$proposed_beta2[s,] <- WBprop +alphaProp
      #}



      ##update beta and gamma
      #Gammaprop<-rep(0,length(Gammacurr))
      ##if(responseType[k]=="binomial" || responseType[k]=="negative binomial"){
      ##  gammaprop[setone]<-1
      ##  gammaprop[setzero]<-0
      ##}
      ##


      if(responseType[k]=="Gaussian"){ ## response type
        if(length(gammaind)>0){
          setone <-  (start-1) + which(Gammacurr[start:end]>0)
          BCurr[setone]<-Bprop
        }
        setzero <- (start -1) + which(Gammacurr[start:end]==0)
        BCurr[setzero]<-0
        WBgamma <- WBprop
        WB[,k] <- WBgamma

        ZCurr[,k] <- (Y[,k] - WBgamma)/d[k]
        #for(i in 1:n){
        ##NA 있는 경우....
        #  ZCurr[i,k] <- (Y[i,k]-WBgamma[i] -aj[i,k])/d[k]
        #}
        ## basis부분만..


        ## update gk
        for( q in 1:p ){
          Gammaw <- Gammacurr[(start+ (ncol(Xmat))):end]
          ind1 <- ((num_basis-1)*(q-1)+1)
          ind2 <- ((num_basis-1)*q)
          Gammaw <- Gammaw[ind1:ind2]
          Betaw <- BCurr[(start+ (ncol(Xmat))):end]
          Betaw <- Betaw[ind1:ind2]
          sumgam <- sum(Gammaw)
          WB1 <- W[, ind1:ind2] %*% Betaw

          g[ (k-1)*p + q] <- 1/rgamma(1, sumgam/2+0.5, t(WB1) %*% WB1/2+n/2)

        }


        ## update variance parameter of normal
        SS <- 0
        ## zeta
        zeta2 <- compute_zeta(ZCurr, invRCurr, Z_ind, k)

        ## propose sigma
        SS <- t(Y[,k] - WB[,k]) %*% (Rh*Y[,k] - Rh*(WB[,k]))# + 2*t(ZTilde[,k] - WB[,k]) %*% zeta2
        SS_prop <-  t(Y[,k] - WB[,k] ) %*% (Y[,k] - WB[,k] )
        ##d2_prop <- rnorm(1, d2[k], sd=0.05)
        d2_prop <- rinvgamma(1, (n+0.01)/2, (SS_prop+0.01)/2 )

        LogLikeProp <- (-n/2)*log(d2_prop) -(0.5/d2_prop)*SS -(1/sqrt(d2_prop))*t(Y[,k] - WB[,k]) %*%zeta2
        LogLike <- (-n/2)*log(d2[k]) -(0.5/d2[k])*SS -(1/sqrt(d2[k]))*t(Y[,k] - WB[,k] ) %*%zeta2
        LogPrior <- invgamma::dinvgamma(d2_prop, 0.01/2, 0.01/2, log = TRUE) - invgamma::dinvgamma(d2[k], 0.01/2, 0.01/2, log = TRUE)
        LogProp <- invgamma::dinvgamma(d2[k], (n+0.01)/2, (SS_prop+0.01)/2, log = TRUE) - invgamma::dinvgamma(d2_prop, (n+0.01)/2, (SS_prop+0.01)/2 , log = TRUE)
        LogAccRatio <- LogLikeProp - LogLike  + LogPrior + LogProp


        if(log(runif(1))<LogAccRatio){
          d2[k] <- d2_prop
          d[k] <- sqrt(d2[k])
          #d[k] <- 0.1
        }

        ZCurr[,k] <- (Y[,k] - WBgamma)/d[k]
        #for(i in 1:n){
        ##NA 있는 경우....
        #  ZCurr[i,k] <- (Y[i,k]-WBgamma[i])/d[k]
        # }


      }else if(responseType[k]=="gamma"){

        #############################################
        ##
        ## intercept, coeff update for gamma distn
        ##
        ###############################################
        ## calculate zcurr

        ZCurr <- updateZCurrGamma(Y, WB,  ZCurr, gammaAlpha, countgamma, k)

        WBpropMat <- WB
        WBpropMat[,k] <- WBprop

        ZCurrprop <-  updateZCurrGamma(Y, WBpropMat, ZCurr, gammaAlpha, countgamma, k)

        ## zeta
        zetaprop <- computeZetaGamma(ZCurrprop, Z_ind, invRCurr, k)

        ## zeta2

        zeta2prop <- computeZetaGamma2(ZCurrprop, Z_ind, invRCurr, k)


        ## zeta
        zeta <- computeZetaGamma(ZCurr, Z_ind, invRCurr, k)

        ## zeta2
        zeta2 <- computeZetaGamma2(ZCurr, Z_ind, invRCurr, k)

        #countgamma <- countgamma+1
        logLikeProp <- sum(dgamma(Y[,k], rate=gammaAlpha[countgamma]/exp(WBprop), shape= gammaAlpha[countgamma], log=TRUE))+
          0.5*sum(zetaprop) - sum(zeta2prop)
        logLike <- sum(dgamma(Y[,k], rate=gammaAlpha[countgamma]/exp(WB[,k]), shape= gammaAlpha[countgamma], log=TRUE))+
          0.5*sum(zeta) - sum(zeta2)

        V_OLD_prior <- inv_bdiagmat_OLD
        V_OLD_prior <- (V_OLD_prior + t(V_OLD_prior))/2
        V_prior <-inv_bdiagmat
        V_prior <- (V_prior + t(V_prior))/2

        logPrior<- dmvnorm(as.vector(Bprop), rep(0,length(as.vector(Bprop))), V_prior,log=TRUE) - dmvnorm(as.vector(B_kgamma),rep(0,length(as.vector(B_kgamma))), V_OLD_prior,log=TRUE)

        logAccRatio1 <- logPrior - dmvnorm( as.vector(Bprop) , muprop, inv_V,log=TRUE) + dmvnorm( as.vector(B_kgamma) ,muprop_OLD,inv_V_OLD,log=TRUE) +
          logpriorgamma
        #logAccRatio <- logAccRatio1 + logLikeProp - logLike + loggammapropratio
        logAccRatio <- logAccRatio1 + logLikeProp - logLike # + loggammapropratio

        if( log(runif(1)) < logAccRatio ){
          setone <- which(newGamma>0) + (k-1)*(length(newGamma))
          setzero <- which(newGamma==0) + (k-1)*(length(newGamma))
          Gammacurr[setone]<-1
          BCurr[setone]<-Bprop

          Gammacurr[setzero] <- 0
          BCurr[setzero]<-0
          WBgamma<-WBprop
          WB[,k]<-WBprop
          acceptratio[k] <- acceptratio[k] + 1
          ZCurr <- ZCurrprop
          accRatiok[k] <- accRatiok[k] + 1

        }

        if((s %% batch == 0)&(s>=300) & ( s < niter/2)){
          acc_rate = accRatiok[k] / batch
          if(acc_rate < 0.20 - 0.02){
            var_z[,k] <- var_z[,k] - delRate

            if(var_z[1,k] < 0.5 ){
              var_z[,k] <- 0.5
            }
          }else if(acc_rate > 0.20 + 0.05){
            var_z[,k] <- var_z[,k] + delRate
          }
          accRatiok[k] <- 0 # 50번마다
        }



        ## shape parameter update

        #ZCurr <- updateZCurrGamma(Y, WB, ZCurr, gammaAlpha, countgamma, k)

        #g[k] <- 1/rgamma(1, sum(Gammacurr[start:end])/2+0.5, t(WBgamma) %*% WBgamma/2+n/2)

        ################################
        ## update gk
        #################################
        for( q in 1:p ){
          Gammaw <- Gammacurr[(start+ (ncol(Xmat))):end]
          ind1 <- ((num_basis-1)*(q-1)+1)
          ind2 <- ((num_basis-1)*q)
          Gammaw <- Gammaw[ind1:ind2]
          Betaw <- BCurr[(start+ (ncol(Xmat))):end]
          Betaw <- Betaw[ind1:ind2]
          sumgam <- sum(Gammaw)
          WB1 <- W[, ind1:ind2] %*% Betaw

          g[ (k-1)*p + q] <- 1/rgamma(1, sumgam/2+0.5, t(WB1) %*% WB1/2+n/2)

        }


        #############################################
        ##
        ## shape parameter update for gamma distrn
        ##
        ###############################################


        #ZTilde[,k] <- d[k]*ZCurr[,k] + WB[,k] + aj[,k]

        gammaind <- which(Gammacurr[start:end]>0)
        Wgamma <- totalW[,gammaind]
        B_k <- BCurr[start:end]
        B_kgamma <- B_k[gammaind]
        WBgamma <-  Wgamma %*% as.matrix(B_kgamma)

        gammaalphaProp <- rnorm(1, mean= log(gammaAlpha[countgamma]),sd=0.2)

        ## calculate zcurr, k
        ZCurr <- updateZCurrGamma(Y, WB, ZCurr, gammaAlpha, countgamma, k)

        ZCurrprop <-  updateZCurrGamma(Y, WB, ZCurr, exp(gammaalphaProp), 1, k)



        ## zeta
        zetaprop <- computeZetaGamma(ZCurrprop, Z_ind, invRCurr, k)

        ## zeta2
        zeta2prop <- computeZetaGamma2(ZCurrprop, Z_ind, invRCurr, k)

        ## zeta
        zeta <- computeZetaGamma(ZCurr, Z_ind, invRCurr, k)

        ## zeta2
        zeta2 <- computeZetaGamma2(ZCurr, Z_ind, invRCurr, k)

        logPriorRatio <- invgamma::dinvgamma(exp(gammaalphaProp),0.001,0.001, log=TRUE) - invgamma::dinvgamma(gammaAlpha[countgamma],0.001,0.001, log=TRUE)

        logLikeProp <- sum(dgamma(Y[,k],rate=exp(gammaalphaProp)/exp(WB[,k]),shape=exp(gammaalphaProp),log = TRUE))+
          0.5*sum(zetaprop) - sum(zeta2prop)
        logLike <- sum(dgamma(Y[,k],rate=gammaAlpha[countgamma]/exp(WB[,k]),shape=gammaAlpha[countgamma],log=TRUE))+
          0.5*sum(zeta) - sum(zeta2)

        logPropRatio <- (gammaalphaProp) - log(gammaAlpha[countgamma]) ## ??
        logAccRatio <- logPriorRatio + logLikeProp - logLike + logPropRatio

        if(log(runif(1)) < logAccRatio){

          gammaAlpha[countgamma]<-exp(gammaalphaProp)
          ZCurr <- ZCurrprop
        }

        ## shape parameter update

        ZCurr <- updateZCurrGamma(Y, WB, ZCurr, gammaAlpha, countgamma, k)
        #ZCurr[i, k] <- (ZTilde[i,k] -WB[i,k] -aj[i,k])*1/d[k]



      }else{

        if(responseType[k]=="binary"){

          if(length(gammaind)>0){
            setone <- ( start-1) + which(Gammacurr[start:end]>0)
            BCurr[setone]<-Bprop
          }
          setzero <- ( start- 1)+ which(Gammacurr[start:end]==0)
          BCurr[setzero]<-0
          WBgamma <- WBprop
          WB[,k] <- WBgamma
          var_z[,k] <- rep(1,n)

          ## update gk
          ## update gk
          for( q in 1:p ){
            Gammaw <- Gammacurr[(start+ (ncol(Xmat))):end]
            ind1 <- ((num_basis-1)*(q-1)+1)
            ind2 <- ((num_basis-1)*q)
            Gammaw <- Gammaw[ind1:ind2]
            Betaw <- BCurr[(start+ (ncol(Xmat))):end]
            Betaw <- Betaw[ind1:ind2]
            sumgam <- sum(Gammaw)
            WB1 <- W[, ind1:ind2] %*% Betaw

            g[ (k-1)*p + q] <- 1/rgamma(1, sumgam/2+0.5, t(WB1) %*% WB1/2+n/2)

          }


          ZCurr[,k] <- ZTilde[,k]-WB[,k] # -aj[,k]-XB[,k]
          TU[, k] <- cutPoint[[k]][Y[, k] + 2] - WBgamma
          TL[, k] <- cutPoint[[k]][Y[, k] + 1] - WBgamma


        }

        if(responseType[k]=="ordinal"){

          if(length(gammaind)>0){
            setone <-  (start-1 )+ which(Gammacurr[start:end]>0)
            BCurr[setone]<-Bprop
          }
          setzero <- (start- 1)+ which(Gammacurr[start:end]==0)
          BCurr[setzero]<-0
          WBgamma <- WBprop
          WB[,k] <- WBgamma

          ## update gk
          ## update gk
          for( q in 1:p ){
            Gammaw <- Gammacurr[(start+ (ncol(Xmat))):end]
            ind1 <- ((num_basis-1)*(q-1)+1)
            ind2 <- ((num_basis-1)*q)
            Gammaw <- Gammaw[ind1:ind2]
            Betaw <- BCurr[(start+ (ncol(Xmat))):end]
            Betaw <- Betaw[ind1:ind2]
            sumgam <- sum(Gammaw)
            WB1 <- W[, ind1:ind2] %*% Betaw

            g[ (k-1)*p + q] <- 1/rgamma(1, sumgam/2+0.5, t(WB1) %*% WB1/2+n/2)

          }

          # g[k] <- 1/rgamma(1, sum(Gammacurr[start:end])/2+0.5, t(WBgamma) %*% WBgamma/2+n/2)

          ZCurr[,k] <- ZTilde[,k]-WB[,k]
          TU[, k] <- cutPoint[[k]][Y[, k] + 2] - WBgamma
          TL[, k] <- cutPoint[[k]][Y[, k] + 1] - WBgamma

        }
        ## if binomial
        if(responseType[k]=='binomial'){
          ## implicit marginalization impossible..
          #countbinom<-countbinom+1
          TU[,k]<- qnorm(pbinom(Y[,k],size=nTrial[countbinom],prob = 1/(1+exp(-WB[,k]  ))))
          TUProp<- qnorm(pbinom(Y[,k],size=nTrial[countbinom],prob = 1/(1+exp(-WBprop  ))))
          TL[,k]<- qnorm(pbinom(Y[,k]-1,size=nTrial[countbinom],prob = 1/(1+exp(-WB[,k]  ))))
          TLProp<- qnorm(pbinom(Y[,k]-1,size=nTrial[countbinom],prob = 1/(1+exp(-WBprop    ))))

          ## F(y)=1 => qnorm(1) inf방지,,,..
          approxInd <- union(which(TU[, k] == TL[, k]), which(TL[, k] == Inf))
          ##approx ind ??
          if ((length(approxInd) > 0))
          {
            TL[, k][approxInd] <- qnorm(0.9999999999999)
            TU[, k][approxInd] <- qnorm(0.99999999999999)
          }
          approxInd <- union(which(TUProp == TLProp), which(TLProp == Inf))
          if ((length(approxInd) > 0))
          {
            TLProp[approxInd] <- qnorm(0.9999999999999)
            TUProp[approxInd] <- qnorm(0.99999999999999)
          }


        }
        if(responseType[k]=='negative binomial'){
          #countnegbinom <- countnegbinom+1
          ## implicit marginalization impossible..
          ## implicit marginalization impossible..
          TU[,k]<- qnorm(pnbinom(Y[,k],size=negBinomPar[countnegbinom],mu = exp(WB[,k]) ))
          TUProp<- qnorm(pnbinom(Y[,k],size=negBinomPar[countnegbinom],mu = exp(WBprop)  ))
          TL[,k]<- qnorm(pnbinom(Y[,k]-1,size=negBinomPar[countnegbinom],mu = exp(WB[,k]) ))
          TLProp<- qnorm(pnbinom(Y[,k]-1,size=negBinomPar[countnegbinom],mu = exp(WBprop)  ))

          ## F(y)=1 => qnorm(1) inf방지,,,..
          approxInd <- union(which(TU[, k] == TL[, k]), which(TL[, k] == Inf))
          ##approx ind ??
          if ((length(approxInd) > 0))
          {
            TL[, k][approxInd] <- qnorm(0.9999999999999)
            TU[, k][approxInd] <- qnorm(0.99999999999999)
          }
          approxInd <- union(which(TUProp == TLProp), which(TLProp == Inf))
          if ((length(approxInd) > 0))
          {
            TLProp[approxInd] <- qnorm(0.9999999999999)
            TUProp[approxInd] <- qnorm(0.99999999999999)
          }

        } ## response type ='negbinom'

        ## binomial, neg binomial update
        if( responseType[k]=='binomial' || responseType[k]=='negative binomial' ){

          ###########################################################
          ##
          ## intercept, coeff update for binom, neg binom distn
          ##
          ############################################################
          ## for proposed
          diffLikeProp <- rep(0,n); diffLike <- rep(0,n)

          diffLike_results <- updateDiffLike(RCurr, Z_ind, ZCurr,k - 1,  TUProp,TLProp,TU,TL)

          # for( j in 1:n){
          #   RR <- RCurr[[Z_ind[j]]][k,-k] %*% solve(RCurr[[Z_ind[j]]][-k,-k])
          #  mean_z <- RR %*% ZCurr[j,-k]
          #   sd_z <- (1- RR %*% RCurr[[Z_ind[j]]][-k,k])
          #    diffLikeProp[j] <-  pnorm((TUProp[j]-mean_z)/sqrt(sd_z))-pnorm((TLProp[j]-mean_z)/sqrt(sd_z))
          #    diffLike[j] <- pnorm((TU[j,k]-mean_z)/sqrt(sd_z))-pnorm((TL[j,k]-mean_z)/sqrt(sd_z))
          # }
          diffLikeProp <- diffLike_results[[1]]
          diffLike <- diffLike_results[[2]]

          diffLikeProp[which(diffLikeProp <= 0)] <- pnorm(Inf) - pnorm(8.2)
          # diffLikeProp[is.na(diffLikeProp)] <- pnorm(Inf) - pnorm(8.2) ##
          logLikeProp <- sum(log(diffLikeProp))
          ## for current
          diffLike[which(diffLike<= 0)] <- pnorm(Inf) - pnorm(8.2)
          logLike <- sum(log(diffLike))


          V_OLD_prior <- inv_bdiagmat_OLD
          V_OLD_prior <- (V_OLD_prior + t(V_OLD_prior))/2
          V_prior <-inv_bdiagmat
          V_prior <- (V_prior + t(V_prior))/2


          logPrior<- dmvnorm(as.vector(Bprop), rep(0,length(as.vector(Bprop))), V_prior,log=TRUE) - dmvnorm(as.vector(B_kgamma),rep(0,length(as.vector(B_kgamma))), V_OLD_prior,log=TRUE)

          logAccRatio1 <- logPrior - dmvnorm( as.vector(Bprop) , muprop, inv_V,log=TRUE) + dmvnorm( as.vector(B_kgamma) ,muprop_OLD,inv_V_OLD,log=TRUE) +
            logpriorgamma
          #logAccRatio <- logAccRatio1 + logLikeProp - logLike + loggammapropratio
          logAccRatio <- logAccRatio1 + logLikeProp - logLike # + loggammapropratio

          if( log(runif(1)) < logAccRatio ){
            setone <- which(newGamma>0) + (k-1)*(length(newGamma))
            setzero <- which(newGamma==0) + (k-1)*(length(newGamma))
            Gammacurr[setone]<-1
            BCurr[setone]<-Bprop

            Gammacurr[setzero] <- 0
            BCurr[setzero]<-0
            WBgamma<-WBprop
            WB[,k]<-WBprop
            TU[,k] <-TUProp
            TL[,k] <- TLProp
            #accRatio <- accRatio +1

            if(responseType[k] == "binomial"){
              acceptratio[k] <- acceptratio[k] + 1
              accRatiok[k] <- accRatiok[k] + 1
            }else{
              acceptratio[k] <- acceptratio[k] + 1
              accRatiok[k] <- accRatiok[k] + 1
            }

          }

          if(responseType[k]=="binomial"){
            #accRatiok[k] <- accRatiok[k] + 1
            if((s %% batch == 0)&(s>=300)&( s < niter/2)){
              acc_rate = accRatiok[k] / batch
              if(acc_rate < 0.07 - 0.03){
                var_z[,k] <- var_z[,k] - delRate
                if(var_z[1,k] < 0.5 ){
                  var_z[,k] <- 0.5
                }
              }else if(acc_rate > 0.07 + 0.03){
                var_z[,k] <- var_z[,k] + delRate
              }
              accRatiok[k] <- 0 # 50번마다
            }

            #
          }else{
            # accRatiok[k] <- accRatiok[k] + 1
            if(s == 300){
              var_z[,k] <- 2.5
            }

            if((s %% batch == 0)&(s>=300)&( s < niter/2)){

              acc_rate = accRatiok[k] / batch
              if(acc_rate < (0.04 - 0.01)){
                var_z[,k] <- var_z[,k] - delRate
              }else if(acc_rate > (0.04 + 0.03)){
                var_z[,k] <- var_z[,k] + delRate
              }
              accRatiok[k] <- 0 # 50번마다
            }

          }

          ################################
          ## update gk
          #################################
          for( q in 1:p ){
            Gammaw <- Gammacurr[(start+ (ncol(Xmat))):end]
            ind1 <- ((num_basis-1)*(q-1)+1)
            ind2 <- ((num_basis-1)*q)
            Gammaw <- Gammaw[ind1:ind2]
            Betaw <- BCurr[(start+ (ncol(Xmat))):end]
            Betaw <- Betaw[ind1:ind2]
            sumgam <- sum(Gammaw)
            WB1 <- W[, ind1:ind2] %*% Betaw

            g[ (k-1)*p + q] <- 1/rgamma(1, sumgam/2+0.5, t(WB1) %*% WB1/2+n/2)

          }

          # ZCurr[, k] <- ZTilde[, k] - WB[, k] #-XB[,k] ## 이거 빼면 좀 달라지나?
        }

        ## update cut-points
        if(responseType[k]=="ordinal"){
          gammaind <- which(Gammacurr[start:end]>0)

          if(length(gammaind)>0){
            Wgamma <- totalW[,gammaind]
            B_k <- BCurr[start:end]
            B_kgamma <- B_k[gammaind]
            WBgamma <-  Wgamma %*% as.matrix(B_kgamma)
          } else{
            Wgamma <- rep(0,n)
            B_k <- rep(0,ncol(Xmat) + ncol(W))
            B_kgamma<-0
            WBgamma <- rep(0,n)
          }

          var_z[,k] <- rep(1,n)
          ## cutpoint -> 현재 cutpoint.. cutpoint_tmp : 0부터 inf전까지..
          cutPoint_TMP <- rep(NA, length(cutPoint[[k]]) - 2)
          cutPoint_TMP[1] <- 0
          cutPoint_TMP[2:length(cutPoint_TMP)] <- log(cutPoint[[k]][3: (length(cutPoint[[k]])-1)] - cutPoint[[k]][2:(length(cutPoint[[k]])-2)])
          ordinal_cutpoint_proposal_total[k] <- ordinal_cutpoint_proposal_total[k] + 1
          cutpoint_proptmp <- cutPoint_TMP[2:length(cutPoint_TMP)] + stats::rnorm(
            length(cutPoint_TMP) - 1L,
            mean = 0,
            sd = ordinal_cutpoint_proposal_sd[k]
          )
          cutPoint_prop <- cutPoint[[k]]
          cutPoint_prop[3] <- exp(cutpoint_proptmp)[1]

          if(nCat[k]>= 4){

            for( j in (4:nCat[k])){
              cutPoint_prop[j] <- sum(exp(cutpoint_proptmp)[1:(j-2)]) ## -inf, 0 빠졌으므로 두개차이..-2
            }
          }

          TUProp <- cutPoint_prop[Y[,k]+2] - WBgamma
          TU[,k] <- cutPoint[[k]][Y[,k]+2] - WBgamma
          TLProp <- cutPoint_prop[Y[,k]+1] - WBgamma
          TL[,k] <- cutPoint[[k]][Y[,k]+1] - WBgamma

          logpriorRatio <- normal_prior_ratio(
            proposed_value = cutpoint_proptmp,
            current_value = cutPoint_TMP[2:length(cutPoint_TMP)],
            sd = ordinal_threshold_prior_sd
          )
          diffLikeProp <- rep(0,n); diffLike <- rep(0,n)
          diffLike_results <- updateDiffLike(RCurr, Z_ind, ZCurr,k - 1,  TUProp,TLProp,TU,TL)

          diffLikeProp <- diffLike_results[[1]]
          diffLike <- diffLike_results[[2]]

          diffLikeProp[which(diffLikeProp == 0)] <- pnorm(Inf) - pnorm(8.2) ## 0 방지..
          logLikeProp <- sum(log(diffLikeProp))

          diffLike[which(diffLike == 0)] <- pnorm(Inf) - pnorm(8.2) ## 0 방지..
          logLike <- sum(log(diffLike))

          logAccRatio <- logpriorRatio + logLikeProp - logLike

          if(log(runif(1)) < logAccRatio){
            cutPoint[[k]][3] <- cutPoint_prop[3]
            if (nCat[k] >= 4)
            {
              for (j in 4 : nCat[k])
              {
                cutPoint[[k]][j] <- cutPoint_prop[j]
              }
            }
            TU[,k] <- TUProp
            TL[,k] <- TLProp
            ordinal_cutpoint_accept_batch[k] <- ordinal_cutpoint_accept_batch[k] + 1
            ordinal_cutpoint_accept_total[k] <- ordinal_cutpoint_accept_total[k] + 1
          }

          if (isTRUE(adapt_ordinal_cutpoint_proposals) && ordinal_cutpoint_adapt_delay > 0L && s == ordinal_cutpoint_adapt_delay) {
            ordinal_cutpoint_accept_batch[k] <- 0
          }
          ordinal_cutpoint_batch_size <- if (isTRUE(adapt_ordinal_cutpoint_proposals)) {
            adaptation_batch_size(
              iteration = s,
              burnin = burnin,
              batch_size = ordinal_cutpoint_adapt_batch,
              start_iteration = ordinal_cutpoint_adapt_delay + 1L
            )
          } else {
            0L
          }
          if (ordinal_cutpoint_batch_size > 0L) {
            acc_rate <- ordinal_cutpoint_accept_batch[k] / ordinal_cutpoint_batch_size
            ordinal_cutpoint_proposal_sd[k] <- adapt_rw_proposal_sd(
              current_sd = ordinal_cutpoint_proposal_sd[k],
              acceptance_rate = acc_rate,
              target_rate = ordinal_cutpoint_target_accept,
              tolerance = ordinal_cutpoint_accept_tol,
              log_step = ordinal_cutpoint_adapt_log_step,
              min_sd = ordinal_cutpoint_min_proposal_sd,
              max_sd = ordinal_cutpoint_max_proposal_sd
            )
            ordinal_cutpoint_accept_batch[k] <- 0
          }

        }## ordinal cutpoint update


        ## negative binomial parameter update ..
        if(responseType[k]=='negative binomial'){
          ## 이걸 또 계산해야하나?
          gammaind <- which(Gammacurr[start:end]>0)
          Wgamma <- totalW[,gammaind]
          B_k <- BCurr[start:end]
          B_kgamma <- B_k[gammaind]
          WBgamma <-  Wgamma %*% as.matrix(B_kgamma)


          rhoProp <- rnorm(1, mean= log(negBinomPar[countnegbinom]),sd=0.05)
          TUProp <- qnorm(pnbinom(Y[,k],size=exp(rhoProp),mu = exp(WBgamma) ))
          TLProp <- qnorm(pnbinom(Y[,k]-1,size=exp(rhoProp),mu = exp(WBgamma) ))

          ##TU[,k], TL[,k]는 이미 들어가 있슴...
          approxInd <- union(which(TUProp == TLProp), which(TLProp == Inf))

          if ((length(approxInd) > 0))
          {
            TLProp[approxInd] <- qnorm(0.9999999999999)
            TUProp[approxInd] <- qnorm(0.99999999999999)
          }

          logPriorRatio <- invgamma:: dinvgamma(exp(rhoProp),0.001,0.001, log=TRUE) - invgamma:: dinvgamma(negBinomPar[countnegbinom],0.001, 0.001, log=TRUE)
          #logPriorRatio <- dgamma(rhoProp,2,rate=1, log=TRUE) - dgamma(negBinomPar[countnegbinom],2,rate=1, log=TRUE)

          diffLikeProp <- rep(0,n); diffLike <- rep(0,n)

          diffLike_results <- updateDiffLike(RCurr, Z_ind,ZCurr,k - 1,  TUProp,TLProp,TU,TL)

          diffLikeProp <- diffLike_results[[1]]
          diffLike <- diffLike_results[[2]]

          #diffLikeProp<- pnorm((TUProp-mu[,k])/sqrt(sigma[,k]))-pnorm((TLProp-mu[,k])/sqrt(sigma[,k]))
          diffLikeProp[which(diffLikeProp==0)] <- 10^(-16)
          logLikeProp <- sum(log(diffLikeProp))


          #diffLike <- pnorm((TU[,k]-mu[,k])/sqrt(sigma[,k]))-pnorm((TL[,k]-mu[,k])/sqrt(sigma[,k]))
          diffLike[which(diffLike==0)] <- 10^(-16)
          logLike <- sum(log(diffLike))

          logPropRatio <- rhoProp - log(negBinomPar[countnegbinom]) ## ??
          logAccRatio <- logPriorRatio + logLikeProp - logLike + logPropRatio

          if(log(runif(1)) < logAccRatio){
            TU[,k]<-TUProp
            TL[,k] <-TLProp
            negBinomPar[countnegbinom]<-exp(rhoProp)
            #negBinomPar[countnegbinom]<-(rhoProp)
          }


        }## negative binomial parameter update


        ## update the latent variable Z for non-gaussian variables
        ZCurr <- updateZCurr( RCurr, Z_ind, ZCurr,  k - 1,  TL,  TU )

        ##for(i in 1:n){
        ##na냐 아니냐..나눠줘야 하는데..
        ##  RR <- RCurr[[Z_ind[i]]][k,-k] %*% solve(RCurr[[Z_ind[i]]][-k,-k])
        ##  mean_z <- RR %*% ZCurr[i,-k]
        ##  sd_z <- sqrt(1- RR %*% RCurr[[Z_ind[i]]][-k,k])
        ##  ZCurr[i,k] <- truncnorm::rtruncnorm(1, a = TL[i,k], b = TU[i,k], mean= mean_z, sd= sd_z)
        ##}
      }
    } ##for k=1,..,m

    ## compute the probability of indicator variable
    # 1) pi_prob 계산 (Stick-Breaking 식)
    alpha_mat <- matrix(alpha_h, nrow = n, ncol = H, byrow = TRUE)
    P <- pnorm(alpha_mat + WB_x)     # n x H, element-wise pnorm
    pi_prob <- matrix(NA, n, H)

    remainLen <- rep(1, n)  # 남아있는 stick length

    for(h in seq_len(H - 1)) {
      pi_prob[, h] <- remainLen * P[, h]
      remainLen <- remainLen - pi_prob[, h]
    }

    pi_prob[, H] <- remainLen

    # 2) copula_prob 계산
    copula_prob <- matrix(NA, n, H)

    epsilon <- 1e-12
    pi_prob <- pmax(pi_prob, epsilon)

    for(h in seq_len(H)) {
      # (a) 상수항
      log_det_Rh <- as.numeric(determinant(RCurr[[h]], logarithm = TRUE)$modulus)
      const_term <- -0.5 * log_det_Rh

      # (b) (invRCurr[[h]] - diag(1, m)) 계산
      M_h <- invRCurr[[h]] - diag(1, m)

      # (c) -0.5 * z_j^T M_h z_j (모든 j 동시에 벡터화)
      quadform_vec <- rowSums((ZCurr %*% M_h) * ZCurr)

      # (d) copula_prob 계산
      copula_prob[, h] <- const_term + (-0.5)*quadform_vec + log(pi_prob[, h])
    }

    # 3) row-wise softmax
    exp_copula <- exp(copula_prob)
    row_sum_exp <- rowSums(exp_copula)
    copula_prob <- exp_copula / row_sum_exp

    # 4) 인덱스 샘플링
    Z_ind <- apply(
      copula_prob, 1,
      function(prob_j) sample.int(H, size = 1, prob = prob_j)
    )


    for(h in 1:H){
      num_pi[h] <- sum(Z_ind==h)
    }


    Z_star <- matrix(NA, n, H-1)
    # update Z_star
    Z_star <- update_Z_star(Z_ind, WB_x, Z_star, alpha_h, H)

    updateDP_results <- updateDPParameters( H, p2, Z_ind,
                                            Gammacurr_x, W_x, Z_star,
                                            gh, omegaC, num_pi2,
                                            alpha_h, BCurr_x, WB_x )

    Gammacurr_x <- c(updateDP_results[[1]])
    gh <- updateDP_results[[2]]
    alpha_h <- c(updateDP_results[[3]])
    BCurr_x <- c(updateDP_results[[4]])
    WB_x <- updateDP_results[[5]]
    num_pi2 <- c(updateDP_results[[6]])


    ##### update Sigma, R
    respind <- which(responseType == "gamma")

    for(h in 1:H){
      if(num_pi[h] <= 0 ){

        Wmat[[h]] <- 0
        invSigma[[h]] <- rWishart(1,m+1, Sigma = diag(1,m))
        Sigma[[h]] <- solve(matrix(invSigma[[h]],m,m)+diag(rep(10 ^(-10), m)))
        RCurr[[h]] <- diag(1/sqrt(diag(Sigma[[h]]))) %*% Sigma[[h]] %*% diag(1/sqrt(diag(Sigma[[h]])))
        invRCurr[[h]] <- solve(RCurr[[h]])
        D[[h]] <- diag(sqrt(diag(Sigma[[h]])))

      }else{
        #diag(D[[h]]) <- sqrt(rinvgamma(m,(m+1)/2, scale=diag(invRCurr[[h]])/2))
        diag(D[[h]]) <- sqrt(1/rgamma(m,(m+1)/2, scale= 2/diag(invRCurr[[h]]) ))

        #conti_ind <- which(responseType %in% c("Gaussian","gamma"))
        Wmat[[h]] <- ZCurr[which(Z_ind==h),] %*% D[[h]]
        if (length(respind) > 0L) {
          dpropor[which(Z_ind == h), respind] <- t(
            matrix(rep(diag(D[[h]])[respind], num_pi[h]), length(respind), num_pi[h])
          )
        }
        num <- num_pi[h]+ m + 1

        SigmaWmat <- solve(t(Wmat[[h]])%*% Wmat[[h]]+diag(1, m),tol=1e-30)

        invSigma[[h]] <- rWishart(1,num, Sigma = SigmaWmat)
        Sigma[[h]] <- solve(matrix(invSigma[[h]],m,m)+diag(rep(10 ^(-10), m)),tol=1e-30)

        RCurr[[h]] <- diag(1/sqrt(diag(Sigma[[h]]))) %*% Sigma[[h]] %*% diag(1/sqrt(diag(Sigma[[h]])))
        invRCurr[[h]] <- solve(RCurr[[h]])
        D[[h]] <- diag(sqrt(diag(Sigma[[h]])))

        if (length(respind) > 0L) {
          dpropor[which(Z_ind == h), respind] <- dpropor[which(Z_ind == h), respind] * t(
            matrix(rep(1 / diag(D[[h]])[respind], num_pi[h]), length(respind), num_pi[h])
          )
        }
        WD = Wmat[[h]] %*% diag(1/(diag(D[[h]])))
        #ZCurr[which(Z_ind==h),-conti_ind] <- WD[,-conti_ind]
        ZCurr[which(Z_ind==h),] <- WD
      }
    }



    Rsave[[s]] <- matrix(unlist(RCurr), m*m, H)

    ###### save values
    #posterior_samples$zcurr[s,] <- c(ZCurr)
    #posterior_samples$ztilde[s,] <- c(ZTilde)
    posterior_samples$beta[s,]<- BCurr
    posterior_samples$beta_x[s,] <- BCurr_x
    #posterior_samples$Sigma[s,]<- Sigma
    posterior_samples$gamma[s,]<- Gammacurr
    #posterior_samples$gamma2[s,] <- Gammacurr_x
    #posterior_samples$R[s,]<- RCurr
    #posterior_samples$D[s,] <- diag(D)
    posterior_samples$g[s,] <- g
    #posterior_samples$PI[s,] <- c(pi_prob)
    cutpointsave[[s]] <- cutPoint
    negparsave[[s]] <- negBinomPar
    gammaparsave[[s]] <- gammaAlpha
    posterior_samples$numPI[s,]<-num_pi
    #posterior_samples$Rcurr[s,] <- c(RCurr[[which.max(num_pi)]])
    posterior_samples$d[s,] <- d
    posterior_samples$g_h[s,] <- gh
    posterior_samples$neg[s,] <- unlist(negBinomPar)
    #posterior_samples$Zindex[s,] <- Z_ind
    posterior_samples$alpha_h[s,] <- alpha_h
    # posterior_samples$beta_x2[s,] <- BCurrfixed

    # for(h in 1:H){
    #posterior_samples$fx[s,((h-1)*n + 1):(n*h)] <- W_x %*% BCurr_x[((h-1)*num_basis2+1): (h*num_basis2)]
    #    posterior_samples$fx[s,((h-1)*n + 1):(n*h)] <- WB_x[,h]

    # }

    #for(k in 1:m){
    #posterior_samples$f[s,((k-1)*n + 1):(n*k)] <- W %*% BCurr[((k-1)*(num_basis-1)+1): (k*(num_basis-1))] + aj[,k]
    #WB1 <- W %*% BCurr[((k-1)*(num_basis-1)+1): (k*(num_basis-1))] + aj[,k]
    #pf <- exp(WB1)/(1+exp(WB1))
    #posterior_samples$f2[s,((k-1)*n + 1):(n*k)] <- pf/(1-pf)*negBinomPar[k]
    #posterior_samples$f3[s,((k-1)*n + 1):(n*k)] <-( pf/(1-pf)^2)*negBinomPar[k]
    # posterior_samples$f2[s,  ((k-1)*n*(1+ncol(X3)) + 1): ((k-1)*n*(1+ncol(X3)) + n)] <- W %*%  BCurr[((k-1)*((p1+1)*ncol(X3)+p1 ) + 1):((k-1)*((p1+1)*ncol(X3)+p1 ) + p1 )] + aj[,k]
    #  for(iter3 in 1:ncol(X3)){
    #    posterior_samples$f2[s, ((k-1)*n*(1+ncol(X3)) + 1 + n*(iter3)): ((k-1)*n*(1+ncol(X3))  + n*(iter3+1)) ] <- Wx[[iter3]] %*%  BCurr[ ((k-1)*((p1+1)*ncol(X3)+p1 ) + 1 + p1 + (p1+1)*(iter3-1)):((k-1)*((p1+1)*ncol(X3)+p1 ) + 1 + p1 + p1 + (p1+1)*(iter3-1) )]

    #  }


    # }
    if (isTRUE(verbose) && (s %% progress_every == 0L)) {
      message(sprintf("fit_bnpmccr: iteration %d / %d completed.", s, S))
    }
  }
  #################
  #Z_ind <- Z_ind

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
    ordinal_cutpoint_proposal_sd = ordinal_cutpoint_proposal_sd,
    ordinal_cutpoint_acceptance_rate = ifelse(
      ordinal_cutpoint_proposal_total > 0,
      ordinal_cutpoint_accept_total / ordinal_cutpoint_proposal_total,
      NA_real_
    ),
    ordinal_cutpoint_accept_total = ordinal_cutpoint_accept_total,
    ordinal_cutpoint_proposal_total = ordinal_cutpoint_proposal_total,
    covT = X,
    predX = originalpredX,
    Y = originalY,
    burnin = burnin,
    niter = niter,
    responseType = responseType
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

  class(output) <- "bnpmccr_fit"
  return(output)



}
