#ifndef BNPMCCR_GAMMA_PARALLEL_H
#define BNPMCCR_GAMMA_PARALLEL_H
#include "bnpmccr_gamma_math_api.h"
#include "bnpmccr_tail_preprocess.h"
#include "bnpmccr_opt11_mode.h"
#include <array>
#include <cfenv>
#include <cstring>
#include <limits>
namespace bnpmccr_gamma_parallel {
constexpr std::size_t minimum_rows = 256;
struct alignas(64) Stats {
  std::uint64_t lower=0,upper=0,skipped=0,upper_first=0,lower_saved=0,hint_fallbacks=0;
  bool failed=false;
};
inline bool same(double a,double b) {return std::memcmp(&a,&b,sizeof(double))==0;}
// Main-thread-only compatibility gate. The vendored arithmetic is R 4.5.0's;
// unsupported R builds keep their own scalar Rmath implementation.
inline bool compatible() {
  static int state=0;
  if(state)return state>0;
  state=-1;
  const double shapes[]={.0001,.01,.1,.499999999999,.5,.999999999999,1.,1.5,
    2.,2.137,3.14159,5.25,6.25,7.6,10.,15.,24.5,50.,100.,1000.,1e5};
  const double ratios[]={1e-200,1e-10,.001,.01,.1,.5,.9,1.-1e-12,1.,1.+1e-12,1.1,2.,10.,100.,1e10,1e200};
  for(double a:shapes) {
    const double s0=bnpmccr_math_raw_stirlerr(a);
    const double s1=a>1?bnpmccr_math_raw_stirlerr(a-1):0;
    bnpmccr_math_set_shape(a,s0,s1);
    for(double r:ratios) {
      const double x=a*r;
      for(int lower=0;lower<=1;++lower) {
        const double p=bnpmccr_math_pgamma(x,a,1,lower,1);
        const double ref=R::pgamma(x,a,1,lower,1);
        if(!same(p,ref))return false;
        if(std::isfinite(p) && p<0) {
          const double z=bnpmccr_math_qnorm5(p,0,1,lower,1);
          if(!same(z,R::qnorm(p,0,1,lower,1)))return false;
        }
      }
      if(!same(bnpmccr_math_dgamma(x,a,1,1),R::dgamma(x,a,1,1))||
         bnpmccr_math_has_warning())return false;
    }
  }
  state=1;return true;
}
// Pure worker: no R/Rcpp API, allocation, shared counter, RNG, or reduction.
inline bool row(double y,double eta,double a,long double log_a,
                const long double* saved,long double* collect,
                const double* scaled_saved,double* scaled_collect,
                std::size_t i,double* score,double* density,Stats& stats) noexcept {
  if(!(std::isfinite(y)&&y>0&&std::isfinite(eta)))return false;
  const long double ly=saved?saved[i]:std::log(static_cast<long double>(y));
  if(collect)collect[i]=ly;
  const long double lx=ly+log_a-eta;
  const double x=scaled_saved?scaled_saved[i]:static_cast<double>(std::exp(lx));
  if(!(std::isfinite(x)&&x>0))return false;
  if(scaled_collect)scaled_collect[i]=x;
  bnpmccr_math_reset_warning();
  if(score) {
    double lf=0,ls=0,lp;
    bool lower;
    const double half=bnpmccr_c4::log_half();
    if(x>=a) {
      ++stats.upper_first;++stats.upper;
      ls=bnpmccr_math_pgamma(x,a,1,0,1);
      if(std::isnan(ls)||ls>0)return false;
      if(std::isfinite(ls)&&ls<half-8*std::numeric_limits<double>::epsilon()) {
        ++stats.lower_saved;lower=false;lp=ls;
      } else {
        ++stats.hint_fallbacks;++stats.lower;
        lf=bnpmccr_math_pgamma(x,a,1,1,1);
        if(std::isnan(lf)||lf>0)return false;
        lower=lf<=half;lp=lower?lf:ls;
      }
    } else {
      ++stats.lower;lf=bnpmccr_math_pgamma(x,a,1,1,1);
      if(!(lf<=half)) {++stats.upper;ls=bnpmccr_math_pgamma(x,a,1,0,1);}
      else ++stats.skipped;
      if(std::isnan(lf)||std::isnan(ls)||lf>0||ls>0)return false;
      lower=lf<=half;lp=lower?lf:ls;
    }
    if(!std::isfinite(lp))return false;
    const double z=bnpmccr_math_qnorm5(lp,0,1,lower,1);
    if(!std::isfinite(z))return false;
    score[i]=z;
  }
  if(density) {
    const long double d=bnpmccr_math_dgamma(x,a,1,1)+log_a-eta;
    const double ans=static_cast<double>(d);
    if(!std::isfinite(d)||!std::isfinite(ans))return false;
    density[i]=ans;
  }
  return !bnpmccr_math_has_warning();
}
inline bool evaluate(const double* y,const double* eta,std::size_t n,double a,
                     const std::vector<long double>* saved,std::vector<long double>* collect,
                     const std::vector<double>* scaled_saved,std::vector<double>* scaled_collect,
                     double* score,double* density,bnpmccr_opt3b::Mode mode,
                     bnpmccr_opt8::Mode tail_mode,
                     const double* eta_second=nullptr,double* score_second=nullptr,
                     double* density_second=nullptr) {
  if(n<minimum_rows||mode!=bnpmccr_opt3b::FAST||tail_mode!=bnpmccr_opt8::FAST)return false;
  const int nt=bnpmccr_opt11::available_threads(bnpmccr_opt11::requested_threads());
  if(nt<2||!std::isfinite(a)||a<=0)return false;
  SEXP option=Rf_GetOption1(Rf_install("bnpmccr.gamma_parallel"));
  const std::string control=Rf_isNull(option)?"auto":Rcpp::as<std::string>(option);
  if(control=="off")return false;
  if(control!="auto"&&control!="verify")Rcpp::stop("bnpmccr.gamma_parallel must be 'auto', 'off', or 'verify'.");
  if(!compatible()) {
    bnpmccr_timing::count("gamma_parallel_incompatible_batches");return false;
  }
  const long double log_a=std::log(static_cast<long double>(a));
  // The only libm lgamma calls in this dependency graph happen here, on main.
  const double s0=bnpmccr_math_raw_stirlerr(a);
  const double s1=a>1?bnpmccr_math_raw_stirlerr(a-1):0;
  std::fenv_t main_env;
  if(std::fegetenv(&main_env)!=0)return false;
  std::array<Stats,8> stats{};
  const auto ly=saved?saved->data():nullptr;
  const auto new_ly=collect?collect->data():nullptr;
  const auto sx=scaled_saved?scaled_saved->data():nullptr;
  const auto new_sx=scaled_collect?scaled_collect->data():nullptr;
#ifdef _OPENMP
#pragma omp parallel num_threads(nt)
#endif
  {
#ifdef _OPENMP
    const int tid=omp_get_thread_num(), actual=omp_get_num_threads();
#else
    const int tid=0,actual=1;
#endif
    Stats& st=stats[tid];
    std::fenv_t old_env;
    const bool got_env=std::fegetenv(&old_env)==0;
    const bool set_env=got_env&&std::fesetenv(&main_env)==0;
    if(!set_env)st.failed=true;
    else {
      bnpmccr_math_set_shape(a,s0,s1);
      const std::size_t begin=n*tid/actual,end=n*(tid+1)/actual;
      for(std::size_t i=begin;i<end;++i) {
        if(!row(y[i],eta[i],a,log_a,ly,new_ly,sx,new_sx,i,score,density,st))st.failed=true;
        if(eta_second && !row(y[i],eta_second[i],a,log_a,ly?ly:new_ly,nullptr,
                             nullptr,nullptr,i,score_second,density_second,st))st.failed=true;
      }
    }
    if(got_env && std::fesetenv(&old_env)!=0)st.failed=true;
  }
  for(const auto& st:stats)if(st.failed) {
    // Caller reruns the WHOLE batch in row order on R's main thread. It alone
    // emits original warnings/errors; partial cache entries are never stored.
    bnpmccr_timing::count("gamma_parallel_fallback_batches");return false;
  }
  if(control=="verify") {
    for(std::size_t i=0;i<n;++i) {
      if(score&&!same(score[i],bnpmccr_c4::gamma_score(y[i],eta[i],a)))
        Rcpp::stop("Parallel Gamma score differs from scalar Rmath at row %d.",int(i+1));
      if(density&&!same(density[i],bnpmccr_c4::gamma_log_density(y[i],eta[i],a)))
        Rcpp::stop("Parallel Gamma density differs from scalar Rmath at row %d.",int(i+1));
      if(eta_second) {
        if(score_second&&!same(score_second[i],bnpmccr_c4::gamma_score(y[i],eta_second[i],a)))
          Rcpp::stop("Second parallel Gamma score differs from scalar Rmath at row %d.",int(i+1));
        if(density_second&&!same(density_second[i],bnpmccr_c4::gamma_log_density(y[i],eta_second[i],a)))
          Rcpp::stop("Second parallel Gamma density differs from scalar Rmath at row %d.",int(i+1));
      }
    }
    bnpmccr_timing::count("gamma_parallel_verified_rows",n*(eta_second?2u:1u));
  }
  for(const auto& st:stats) {
    bnpmccr_timing::count("tail_lower_evaluations",st.lower);
    bnpmccr_timing::count("tail_upper_evaluations",st.upper);
    bnpmccr_timing::count("tail_upper_skipped",st.skipped);
    bnpmccr_timing::count("gamma_upper_first",st.upper_first);
    bnpmccr_timing::count("gamma_lower_calls_saved",st.lower_saved);
    bnpmccr_timing::count("gamma_tail_hint_fallbacks",st.hint_fallbacks);
  }
  bnpmccr_timing::count("gamma_parallel_batches",eta_second?2:1);
  bnpmccr_timing::count("gamma_parallel_rows",n*(eta_second?2u:1u));
  bnpmccr_timing::count("gamma_parallel_regions");
  if(eta_second)bnpmccr_timing::count("gamma_parallel_double_regions");
  return true;
}
}
#endif
