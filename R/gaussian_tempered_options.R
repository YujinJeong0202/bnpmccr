.bnpmccr_gaussian_tempered_control <- function(steps=0L, every=1L,
    temperatures=c(1,1.5,2.5,4), inner=3L, blocks=1L,
    verify=FALSE, record=TRUE, predictors) {
  integer1 <- function(x,name,lo,hi) {
    if(!is.numeric(x)||length(x)!=1L||!is.finite(x)||x!=floor(x)||x<lo||x>hi)
      stop(name," must be an integer in ",lo,":",hi,".",call.=FALSE)
    as.integer(x)
  }
  if(is.logical(steps)&&length(steps)==1L&&!is.na(steps))steps<-if(steps)1L else 0L
  steps<-integer1(steps,"gaussian_tempered_steps",0L,20L)
  every<-integer1(every,"gaussian_tempered_every",1L,1000000L)
  inner<-integer1(inner,"gaussian_tempered_inner",1L,100L)
  if(!is.numeric(temperatures)||length(temperatures)<2L||length(temperatures)>12L||
     any(!is.finite(temperatures))||temperatures[1L]!=1||any(diff(temperatures)<=0)||
     max(temperatures)>100)
    stop("gaussian_tempered_temperatures must start at 1 and strictly increase, with 2:12 entries and maximum <= 100.",call.=FALSE)
  if(is.null(blocks))blocks<-seq_len(predictors)
  if(!is.numeric(blocks)||!length(blocks)||any(!is.finite(blocks))||
     any(blocks!=floor(blocks)|blocks<1|blocks>predictors)||anyDuplicated(blocks))
    stop("gaussian_tempered_blocks must be NULL (all) or distinct predictor blocks; intercept is 1.",call.=FALSE)
  for(x in list(verify,record))if(!is.logical(x)||length(x)!=1L||is.na(x))
    stop("Gaussian tempered verify/record must be TRUE or FALSE.",call.=FALSE)
  list(version="native_gaussian_tempered_knots_v1_20261029",steps=steps,every=every,
       temperatures=as.double(temperatures),inner=inner,blocks=as.integer(blocks),
       verify=verify,record=record)
}
