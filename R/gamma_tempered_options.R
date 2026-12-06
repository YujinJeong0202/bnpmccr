# Exact likelihood-tempered knot/coefficient transitions for Gamma margins.
.bnpmccr_gamma_tempered_state <- function(control, responseType, predictors, burnin) {
  defaults <- list(steps=1L, every=1L, temperatures=c(1,1.5,2.5,4),
    inner=3L, blocks=NULL, coefficient_scale=1, verify=FALSE, record=TRUE)
  off <- identical(control,FALSE) || is.null(control)
  if (off) control <- list(steps=0L)
  if (identical(control,TRUE)) control <- list()
  if (!is.list(control) || (length(control) &&
      (is.null(names(control)) || any(!nzchar(names(control))) || anyDuplicated(names(control)))))
    stop("gamma_tempered_control must be FALSE, TRUE, or a named list.",call.=FALSE)
  unknown <- setdiff(names(control),names(defaults))
  if(length(unknown)) stop("Unknown gamma_tempered_control fields: ",paste(unknown,collapse=", "))
  defaults[names(control)] <- control
  integer1 <- function(x,name,lo,hi) {
    if(!is.numeric(x)||length(x)!=1L||!is.finite(x)||x!=floor(x)||x<lo||x>hi)
      stop("Gamma tempered ",name," must be an integer in ",lo,":",hi,".")
    as.integer(x)
  }
  defaults$steps <- integer1(defaults$steps,"steps",0L,20L)
  defaults$every <- integer1(defaults$every,"every",1L,1000000L)
  defaults$inner <- integer1(defaults$inner,"inner",1L,100L)
  tt <- defaults$temperatures
  if(!is.numeric(tt)||length(tt)<2L||length(tt)>12L||any(!is.finite(tt))||
     tt[1]!=1||any(diff(tt)<=0)||max(tt)>100)
    stop("Gamma tempered temperatures must start at 1 and strictly increase, maximum 100.")
  defaults$temperatures <- as.double(tt)
  if(is.null(defaults$blocks)) defaults$blocks <- seq_len(predictors)
  b <- defaults$blocks
  if(!is.numeric(b)||!length(b)||any(!is.finite(b))||any(b!=floor(b)|b<1|b>predictors)||anyDuplicated(b))
    stop("Gamma tempered blocks must be NULL (all) or distinct predictor blocks; intercept is 1.")
  defaults$blocks <- as.integer(b)
  if(!is.numeric(defaults$coefficient_scale)||length(defaults$coefficient_scale)!=1L||
     !is.finite(defaults$coefficient_scale)||defaults$coefficient_scale<=0)
    stop("Gamma tempered coefficient_scale must be positive and finite.")
  for(x in defaults[c("verify","record")]) if(!is.logical(x)||length(x)!=1L||is.na(x))
    stop("Gamma tempered verify/record must be TRUE or FALSE.")
  e <- new.env(parent=emptyenv())
  e$control <- defaults
  e$enabled <- responseType=="gamma" & defaults$steps>0L
  e$responseType <- responseType; e$predictors <- predictors; e$burnin <- burnin
  e$record <- defaults$record; e$speed1_records <- TRUE
  e$speed1_tables <- new.env(parent=emptyenv()); e$speed1_counts <- new.env(parent=emptyenv())
  e$at <- 0L
  fields <- c("attempted","accepted","state_changed","knots_changed","count_changed",
    "elapsed_seconds","likelihood_evaluations","inner_attempted","inner_accepted",
    "metric_builds","accepted_eta_jump_sq_mean","likelihood_cache_hits","metric_cache_hits")
  e$summary <- matrix(0,length(responseType)*predictors,length(fields),
    dimnames=list(NULL,fields))
  e$post_burnin <- e$summary+0
  e
}
.bnpmccr_gamma_tempered_finish <- function(e) {
  tab <- function(x) {
    a <- data.frame(margin=rep(seq_along(e$responseType),each=e$predictors),
      predictor_block=rep(seq_len(e$predictors),length(e$responseType)),x,check.names=FALSE)
    a <- a[e$responseType[a$margin]=="gamma" & a$predictor_block %in% e$control$blocks,,drop=FALSE]
    rownames(a)<-NULL; a
  }
  c(list(version="native_gamma_tempered_joint_v1_20261121",enabled=any(e$enabled)),e$control,
    list(target="exact conditional Gamma likelihood^(1/T) times unchanged coefficient and knot priors",
      inner_kernel="fixed equal-probability mixture: guided RJ birth/death, projection swap, block coefficient MH",
      target_changed=FALSE,prior_changed=FALSE,likelihood_approximation=FALSE,
      coefficient_proposal_uses_local_quadratic=TRUE,uses_R_callbacks=FALSE,
      summary=tab(e$summary),post_burnin=tab(e$post_burnin),
      trace=if(e$at) .bnpmccr_speed1_collect(e,"trace",e$at) else data.frame()))
}
