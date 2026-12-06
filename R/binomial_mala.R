.bnpmccr_binomial_mala_init <- function(kernel,control,responseType,niter,burnin) {
  kernel <- match.arg(kernel,c("legacy","mala"))
  defaults <- list(step_init=0.5,target=0.55,gain=0.8,gain_offset=25,
                   gain_power=0.6,step_min=1e-6,step_max=100)
  if(!is.list(control)) stop("binomial_mala_control must be a named list.")
  if(length(control) > 0 &&
     (is.null(names(control)) || anyDuplicated(names(control)) ||
      any(!nzchar(names(control))))) stop("binomial_mala_control must be a named list.")
  if(length(setdiff(names(control),names(defaults)))) stop("Unknown binomial_mala_control field.")
  control <- utils::modifyList(defaults,control,keep.null=TRUE)
  if(any(!vapply(control,function(x)is.numeric(x)&&length(x)==1L&&is.finite(x)&&x>0,logical(1))))
    stop("All binomial_mala_control values must be positive finite scalars.")
  if(control$target>=1 || control$gain_power<=0.5 || control$gain_power>1 ||
     control$step_min>=control$step_max || control$step_init<control$step_min ||
     control$step_init>control$step_max) stop("Invalid binomial MALA tuning controls.")
  e <- new.env(parent=emptyenv())
  e$kernel <- kernel; e$control <- control
  e$enabled <- responseType=="binomial" & kernel=="mala"
  e$log_step <- rep(log(control$step_init),length(responseType))
  e$frozen <- if(burnin==0L) e$log_step else rep(NA_real_,length(responseType))
  e$count <- e$accepted <- e$adapt_count <- numeric(length(responseType))
  e$at <- 0L
  e$trace <- matrix(NA_real_,niter*sum(e$enabled),16L,
    dimnames=list(NULL,c("iteration","margin","post_burnin","dimension","accepted",
      "acceptance_probability","log_ratio","log_likelihood","log_prior","log_proposal",
      "step_before","step_after","effective_step","proposal_eta_jump_sq_mean",
      "accepted_eta_jump_sq_mean","seconds")))
  e
}
.bnpmccr_binomial_mala_finish <- function(e) {
  if(any(e$enabled) && !identical(e$log_step[e$enabled],e$frozen[e$enabled]))
    stop("Binomial MALA tuning was not frozen after burn-in.")
  list(version="binomial_conditional_mala_v1_20261105",kernel=e$kernel,control=e$control,
       enabled_margins=which(e$enabled),count=e$count,accepted=e$accepted,
       final_step=exp(e$log_step),frozen_step=exp(e$frozen),
       trace=as.data.frame(e$trace[seq_len(e$at),,drop=FALSE]),
       replaces="legacy Binomial joint coefficient/optional-knot proposal",
       preserves="additional local MH, guided knot birth/death, knot swaps, latent refresh, g update",
       target_changed=FALSE)
}

