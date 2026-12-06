/* Standalone adapter for the bundled R 4.5.0 Mathlib subset (GPL >= 2).
   No R API, RNG, allocation, stdio, or global mutable math state in workers.
   Warnings/errors are recorded in thread-local state and replayed by the
   original R path on the main thread. All external symbols are prefixed. */
#ifndef BNPMCCR_GAMMA_NMATH_H
#define BNPMCCR_GAMMA_NMATH_H
#define MATHLIB_STANDALONE
#define HAVE_LONG_DOUBLE 1
#define LDOUBLE long double
#define IEEE_754 1
#define pgamma bnpmccr_math_pgamma
#define pgamma_raw bnpmccr_math_pgamma_raw
#define dgamma bnpmccr_math_dgamma
#define qnorm5 bnpmccr_math_qnorm5
#define pnorm5 bnpmccr_math_pnorm5
#define pnorm_both bnpmccr_math_pnorm_both
#define dnorm4 bnpmccr_math_dnorm4
#define dpois bnpmccr_math_dpois
#ifdef BNPMCCR_RAW_DPOIS
#define dpois_raw bnpmccr_math_dpois_raw
#else
#define dpois_raw bnpmccr_math_cached_dpois_raw
#endif
#define bd0 bnpmccr_math_bd0
#define ebd0 bnpmccr_math_ebd0
#define gammafn bnpmccr_math_gammafn
#define lgammafn bnpmccr_math_lgammafn
#define lgammafn_sign bnpmccr_math_lgammafn_sign
#define lgamma1p bnpmccr_math_lgamma1p
#define lgammacor bnpmccr_math_lgammacor
#define chebyshev_eval bnpmccr_math_chebyshev_eval
#define chebyshev_init bnpmccr_math_chebyshev_init
#define fmax2 bnpmccr_math_fmax2
#define fmin2 bnpmccr_math_fmin2
#define log1pmx bnpmccr_math_log1pmx
#define logspace_add bnpmccr_math_logspace_add
#define logspace_sub bnpmccr_math_logspace_sub
#define logspace_sum bnpmccr_math_logspace_sum
/* C99 bool must not depend on the installed R header version. */
#ifndef __cplusplus
#include <stdbool.h>
#endif
#include <Rmath.h>
#include <float.h>
#include <stddef.h>
#include "../bnpmccr_gamma_math_api.h"
#ifdef BNPMCCR_RAW_STIRLERR
# define stirlerr bnpmccr_math_raw_stirlerr
#else
# define stirlerr bnpmccr_math_cached_stirlerr
#endif
/* Positive Gamma inputs cannot reach reflection branches. If an unexpected
   dependency does, report it for main-thread fallback instead of guessing. */
#define sinpi bnpmccr_math_unexpected_sinpi
#define ISNAN(x) (isnan(x)!=0)
#undef R_FINITE
#define R_FINITE(x) isfinite(x)
#define ML_POSINF INFINITY
#define ML_NEGINF (-INFINITY)
#define ML_NAN NAN
#define _(x) x
#define attribute_hidden
#define TRUE 1
#define FALSE 0
#define R_forceint(x) nearbyint(x)
#define R_nonint(x) (fabs((x)-R_forceint(x)) > 1e-9*fmax2(1.,fabs(x)))
#define ME_DOMAIN 1
#define ME_RANGE 2
#define ME_NOCONV 4
#define ME_PRECISION 8
#define ME_UNDERFLOW 16
#define ML_WARNING(x,s) bnpmccr_math_note_warning()
#define ML_WARN_return_NAN { bnpmccr_math_note_warning(); return ML_NAN; }
#define MATHLIB_ERROR(...) bnpmccr_math_note_warning()
#define MATHLIB_WARNING(...) bnpmccr_math_note_warning()
#define MATHLIB_WARNING2(...) bnpmccr_math_note_warning()
#define MATHLIB_WARNING3(...) bnpmccr_math_note_warning()
#define MATHLIB_WARNING4(...) bnpmccr_math_note_warning()
#define MATHLIB_WARNING5(...) bnpmccr_math_note_warning()
#define MATHLIB_WARNING6(...) bnpmccr_math_note_warning()
double pgamma_raw(double,double,int,int);
double stirlerr(double);
double bd0(double,double);
void ebd0(double,double,double*,double*);
double lgammacor(double);
double chebyshev_eval(double,const double*,const int);
int chebyshev_init(double*,int,double);
double bnpmccr_math_unexpected_sinpi(double);
#endif
