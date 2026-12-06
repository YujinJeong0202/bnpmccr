.bnpmccr_joint_esjd_init <- function(control, response_type, burnin, kernel,
                                   binomial_kernel, adapt_coefficient_proposals) {
  enabled <- !is.null(control)
  defaults <- list(scales=2^(-3:3), start=max(1L,ceiling(burnin/10)),
    every=max(1L,ceiling(burnin/100)), update_every=max(1L,ceiling(burnin/5)),
    select=TRUE, cost_adjust=TRUE)
  if(enabled && (!is.list(control) || (length(control) &&
     (is.null(names(control)) || anyDuplicated(names(control)) ||
      any(!names(control)%in%names(defaults)))))) stop('Invalid joint_esjd_control.')
  c <- if(enabled)utils::modifyList(defaults,control) else defaults
  if(!is.numeric(c$scales)||!length(c$scales)||any(!is.finite(c$scales))||
     any(c$scales<=0)||anyDuplicated(c$scales))stop('ESJD scales must be distinct positive finite values.')
  c$scales <- sort(c$scales)
  for(nm in c('start','every','update_every')) {
    if(length(c[[nm]])!=1L||!is.finite(c[[nm]])||c[[nm]]<1||c[[nm]]!=floor(c[[nm]]))
      stop('Invalid ESJD schedule.')
    c[[nm]] <- as.integer(c[[nm]])
  }
  for(nm in c('select','cost_adjust'))if(!is.logical(c[[nm]])||length(c[[nm]])!=1L||is.na(c[[nm]]))stop('Invalid ESJD flag.')
  if(enabled && (kernel!='legacy'||binomial_kernel!='legacy'||adapt_coefficient_proposals))
    stop('ESJD tunes the legacy joint kernel only; set adapt_coefficient_proposals=FALSE.')
  if(enabled && burnin<c$start)stop('ESJD requires a positive warm-up with at least one probe.')
  e <- new.env(parent=emptyenv());e$enabled<-enabled;e$control<-c
  e$rows<-list();e$selections<-list();e$at<-0L;e$selection_at<-0L
  e$score_sum<-matrix(0,length(response_type),length(c$scales))
  # Native updates mutate these arrays in place, so they must not share storage.
  e$seconds_sum<-matrix(0,length(response_type),length(c$scales))
  e$probe_count<-integer(length(response_type))
  e
}
.bnpmccr_joint_esjd_finish <- function(e, final_scale) {
  bind<-function(x)if(length(x))do.call(rbind,lapply(x,as.data.frame))else data.frame()
  list(enabled=e$enabled,control=e$control,probe_trace=bind(e$rows),
    selection_trace=bind(e$selections),probe_count=e$probe_count,final_scale=final_scale,
    objective='sum(alpha * mean squared eta change) / sum(proposal elapsed seconds)',
    estimator='cumulative paired warm-up-state probes; finite shared scale grid',
    proposal_math_unchanged=TRUE,main_rng_preserved_by_probes=TRUE,
    adaptation_stops_at_burnin=TRUE,truth_used=FALSE)
}
