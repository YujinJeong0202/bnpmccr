.bnpmccr_gaussian_bridge_control <- function(steps=0L,inner=3L,every=5L,
    blocks=1L,verify=FALSE,record=TRUE,predictors) {
  integer1 <- function(x,name,lo,hi) {
    if (!is.numeric(x)||length(x)!=1L||!is.finite(x)||x!=floor(x)||x<lo||x>hi)
      stop(name," must be an integer in ",lo,":",hi,".",call.=FALSE)
    as.integer(x)
  }
  if(is.logical(steps)&&length(steps)==1L&&!is.na(steps))steps<-if(steps)1L else 0L
  steps<-integer1(steps,"gaussian_bridge_steps",0L,20L)
  inner<-integer1(inner,"gaussian_bridge_inner",1L,100L)
  every<-integer1(every,"gaussian_bridge_every",1L,1000000L)
  if(is.null(blocks))blocks<-seq_len(predictors)
  if(!is.numeric(blocks)||!length(blocks)||any(!is.finite(blocks))||
     any(blocks!=floor(blocks)|blocks<1|blocks>predictors)||anyDuplicated(blocks))
    stop("gaussian_bridge_blocks must be NULL (all) or distinct predictor block numbers; intercept is 1.",call.=FALSE)
  for(x in list(verify,record))if(!is.logical(x)||length(x)!=1L||is.na(x))
    stop("Gaussian bridge verify/record must be TRUE or FALSE.",call.=FALSE)
  list(version="native_gaussian_aux_bridge_v1_20261028",steps=steps,inner=inner,every=every,
       blocks=as.integer(blocks),verify=verify,record=record)
}
