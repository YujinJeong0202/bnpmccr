#ifndef BNPMCCR_OPT9_RMATH_H
#define BNPMCCR_OPT9_RMATH_H
#include <Rcpp.h>
#include "bnpmccr_opt9_mode.h"
#include "bnpmccr_block_timing.h"
#include <cmath>
#include <cstring>
#include <cstdint>
#include <algorithm>
namespace bnpmccr_opt9 {
inline void normal_log_pair(double x,double& lower,double& upper) {
  // pnorm5 performs extra non-finite argument handling. Preserve that behaviour
  // explicitly instead of sending NA/Inf directly to the lower-level routine.
  if(!std::isfinite(x)) {
    lower=R::pnorm(x,0.,1.,true,true);upper=R::pnorm(x,0.,1.,false,true);return;
  }
  R::pnorm_both(x,&lower,&upper,2,1);
}
inline bool log_tail_close(double a,double b) {
  if(std::isnan(a)||std::isnan(b)) return std::isnan(a)&&std::isnan(b);
  if(!std::isfinite(a)||!std::isfinite(b)) return a==b;
  return std::abs(a-b)<=2e-12*(1+std::max(std::abs(a),std::abs(b)));
}
// Shared storage is deliberately tiny. The membership template copies this
// functor by value; counters/results remain accessible to the calling adapter.
struct PairState {
  bool ready=false;double x=0,lower=0,upper=0,max_abs_error=0;
  std::uint64_t pairs=0,verified=0,byte_different=0;
};
struct PairedLogNormal {
  PairState* state;bool verify;
  double operator()(double x,bool lower) const {
    auto& s=*state;
    if(!s.ready || std::memcmp(&s.x,&x,sizeof(double))!=0) {
      normal_log_pair(x,s.lower,s.upper);s.x=x;s.ready=true;++s.pairs;
      if(verify) {
        const double a=R::pnorm(x,0.,1.,true,true),b=R::pnorm(x,0.,1.,false,true);
        if(!log_tail_close(s.lower,a)||!log_tail_close(s.upper,b))
          Rcpp::stop("OPT9 paired log-normal tail verification failed.");
        if(std::memcmp(&s.lower,&a,sizeof(double)) || std::memcmp(&s.upper,&b,sizeof(double)))++s.byte_different;
        if(std::isfinite(a))s.max_abs_error=std::max(s.max_abs_error,std::abs(s.lower-a));
        if(std::isfinite(b))s.max_abs_error=std::max(s.max_abs_error,std::abs(s.upper-b));
        ++s.verified;
      }
    }
    return lower?s.lower:s.upper;
  }
};
}
#endif
