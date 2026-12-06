#ifndef BNPMCCR_GAMMA_MATH_API_H
#define BNPMCCR_GAMMA_MATH_API_H
#ifdef __cplusplus
extern "C" {
#endif
/* None of these entry points uses R. raw_stirlerr is MAIN-THREAD ONLY:
   its upstream system lgamma call may write libm's global signgam. */
double bnpmccr_math_raw_stirlerr(double);
double bnpmccr_math_cached_stirlerr(double);
double bnpmccr_math_dpois_raw(double,double,int);
double bnpmccr_math_cached_dpois_raw(double,double,int);
void bnpmccr_math_set_shape(double,double,double);
void bnpmccr_math_reset_warning(void);
void bnpmccr_math_note_warning(void);
int bnpmccr_math_has_warning(void);
double bnpmccr_math_pgamma(double,double,double,int,int);
double bnpmccr_math_dgamma(double,double,double,int);
double bnpmccr_math_qnorm5(double,double,double,int,int);
#ifdef __cplusplus
}
#endif
#endif
