# Additional intercept-only schedule; the native proposal kernels are reused.
.bnpmccr_gamma_intercept_control <- function(x=FALSE,response_type,gamma_moves) {
  if(is.logical(x)&&length(x)==1L&&!is.na(x))x<-if(x)c(3L,3L) else c(0L,0L)
  if(!is.numeric(x)||length(x)!=2L||anyNA(x)||any(!is.finite(x))||any(x!=floor(x))||any(x<0))
    stop("gamma_intercept_updates must be FALSE, TRUE or c(guided, swap) nonnegative integers.",call.=FALSE)
  if(!is.null(names(x))) {
    if(anyDuplicated(names(x))||anyNA(names(x))||!setequal(names(x),c("guided","swap")))
      stop("Name gamma_intercept_updates 'guided' and 'swap'.",call.=FALSE)
    x<-x[c("guided","swap")]
  }
  if(x[1L]>20L||x[2L]>50L)stop("Gamma intercept limits are guided <=20 and swap <=50.",call.=FALSE)
  if(any(x>0)&&(!any(response_type=="gamma")||!gamma_moves$enabled))
    stop("Gamma intercept additions require a Gamma response and gamma_guided_swap=TRUE.",call.=FALSE)
  list(version="native_gamma_intercept_extra_v1_20261029",enabled=any(x>0),
    guided_steps=as.integer(x[1L]),swap_steps=as.integer(x[2L]),predictor_block=1L,
    target_changed=FALSE,prior_changed=FALSE,basis_changed=FALSE,uses_R_callbacks=FALSE,
    scope="Added only to each Gamma intercept; existing random-block Gamma updates and all other families are retained.")
}
