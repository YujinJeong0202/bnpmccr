#ifndef BNPMCCR_OPT11_BOUNDS_H
#define BNPMCCR_OPT11_BOUNDS_H
#include "bnpmccr_opt11_mode.h"
#include "bnpmccr_tail_math.h"
#include "bnpmccr_block_timing.h"
namespace bnpmccr_opt11 {
// Pair adjacent CDFs using log-addition on the small side, never cancellation.
// Rmath still evaluates the anchor, PMF and both normal quantiles on the main
// thread. Extreme/ambiguous/tiny-mass cases return to the OPT10 implementation.
struct AdjacentBounds {
  Mode mode;
  std::uint64_t attempts=0,used=0,fallbacks=0,cdf=0,pmf=0,verified=0;
  double max_error=0;
  explicit AdjacentBounds(Mode m=mode_from_R("bounds")):mode(m){}
  ~AdjacentBounds() noexcept {
    try {
      bnpmccr_timing::count("opt11_bounds_pair_attempts",attempts);
      bnpmccr_timing::count("opt11_bounds_pair_used",used);
      bnpmccr_timing::count("opt11_bounds_pair_fallbacks",fallbacks);
      bnpmccr_timing::count("opt11_bounds_anchor_cdf",cdf);
      bnpmccr_timing::count("opt11_bounds_pmf",pmf);
      bnpmccr_timing::count("opt11_bounds_verified",verified);
      auto& s=bnpmccr_timing::state();
      if(s.enabled && s.running)s.counters["opt11_bounds_max_scaled_error"]=std::max(s.counters["opt11_bounds_max_scaled_error"],max_error);
    }catch(...){bnpmccr_timing::state().valid=false;}
  }
  static double logadd(double a,double b) {
    if(a==-bnpmccr_c4::infinity()) { return b; }
    if(b==-bnpmccr_c4::infinity()) { return a; }
    const double hi=std::max(a,b),lo=std::min(a,b);return hi+std::log1p(std::exp(lo-hi));
  }
  bool evaluate(double y,double parameter,double signed_log_ratio,double small,bool binomial,
                bnpmccr_c4::Bounds& out) {
    using namespace bnpmccr_c4;
    if(mode==OFF)return false;
    ++attempts;
    // Conservative support: rare extremes retain two independently computed
    // CDFs; no artificial interval or numerical rejection is introduced.
    if(parameter>1e6 || y>1e6 || small<1e-14 || !(small>0 && small<=.5)) {++fallbacks;return false;}
    auto F=[&](double t)->double {
      if(t<0) { return -infinity(); }
      if(binomial && t>=parameter) { return 0.; }
      ++cdf;
      if(binomial)return signed_log_ratio<=0?R::pbinom(t,parameter,small,1,1):R::pbinom(parameter-t-1,parameter,small,0,1);
      return signed_log_ratio>=0?R::pbeta(small,parameter,t+1,1,1):R::pbeta(small,t+1,parameter,0,1);
    };
    auto S=[&](double t)->double {
      if(t<0) { return 0.; }
      if(binomial && t>=parameter) { return -infinity(); }
      ++cdf;
      if(binomial)return signed_log_ratio<=0?R::pbinom(t,parameter,small,0,1):R::pbinom(parameter-t-1,parameter,small,1,1);
      return signed_log_ratio>=0?R::pbeta(small,parameter,t+1,0,1):R::pbeta(small,t+1,parameter,1,1);
    };
    const long double mean=binomial?static_cast<long double>(parameter)*(signed_log_ratio<=0?small:1.L-small):
      static_cast<long double>(parameter)*(signed_log_ratio>=0?(1.L-small)/small:small/(1.L-small));
    const bool lower=(y==0) || (binomial && y<parameter && y<=mean) || (!binomial && y<=mean);
    const double anchor=lower?F(y-1):S(y);
    const bool genuine_endpoint=lower?(y==0):(binomial && y==parameter);
    if(std::isnan(anchor) || anchor>log_half() || (!std::isfinite(anchor) && !genuine_endpoint)) {
      ++fallbacks;return false;
    }
    ++pmf;
    double mass;
    if(binomial)mass=R::dbinom(signed_log_ratio<=0?y:parameter-y,parameter,small,1);
    else if(signed_log_ratio>=0)mass=R::dbeta(small,parameter,y+1,1)+std::log(small)-std::log(parameter+y);
    else mass=R::dbeta(small,y+1,parameter,1)+std::log1p(-small)-std::log(parameter+y);
    const double combined=logadd(anchor,mass);
    // Avoid reconstructing a large tail or subtractively indistinguishable
    // endpoints; crossing 1/2 is permitted only up to 3/4.
    if(!std::isfinite(mass) || !std::isfinite(combined) || combined>std::log(.75) ||
       combined<anchor || mass-combined<std::log(1e-6)) {++fallbacks;return false;}
    auto z=[&](double lp,bool low)->double {
      if(lp==-infinity())return low?-infinity():infinity();
      if(lp<=log_half())return R::qnorm(lp,0,1,low,1);
      // Select the package helper, not the Rmath function/macro of the same
      // name. This helper takes log probabilities (lp <= 0).
      return R::qnorm(bnpmccr_c4::log1mexp(lp),0,1,!low,1);
    };
    out.lower=lower?z(anchor,true):z(combined,false);
    out.upper=lower?z(combined,true):z(anchor,false);
    if(std::isnan(out.lower)||std::isnan(out.upper)||!(out.lower<out.upper) ||
       (y>0 && !std::isfinite(out.lower)) || ((!binomial || y<parameter) && !std::isfinite(out.upper)) ||
       (std::isfinite(out.lower)&&std::abs(out.lower)>30) || (std::isfinite(out.upper)&&std::abs(out.upper)>30)) {
      ++fallbacks;return false;
    }
    ++used;return true;
  }
  void check(const bnpmccr_c4::Bounds& a,const bnpmccr_c4::Bounds& b) {
    for(int i=0;i<2;++i) {
      const double x=i?a.upper:a.lower,y=i?b.upper:b.lower;
      if(x==y)continue;
      const double e=std::abs(x-y)/(1+std::abs(y));
      if(!std::isfinite(x)||!std::isfinite(y)||e>5e-12)Rcpp::stop("OPT11 adjacent count bounds exceed the reference tolerance.");
      max_error=std::max(max_error,e);
    }
    if(std::isfinite(b.lower)&&std::isfinite(b.upper)) {
      const double aw=a.upper-a.lower,bw=b.upper-b.lower;
      if(std::abs(aw-bw)>1e-9*bw+1e-14)Rcpp::stop("OPT11 adjacent count interval width exceeds the reference tolerance.");
    }
    ++verified;
  }
};
}
#endif
