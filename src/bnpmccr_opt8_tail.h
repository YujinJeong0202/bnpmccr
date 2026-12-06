#ifndef BNPMCCR_OPT8_TAIL_H
#define BNPMCCR_OPT8_TAIL_H
#include "bnpmccr_tail_math.h"
#include "bnpmccr_opt8_mode.h"
#include "bnpmccr_block_timing.h"
#include <cstring>
#include "bnpmccr_opt10_quadrature.h"
#include "bnpmccr_speed7_intervals.h"
namespace bnpmccr_opt8 {
// A batch-owned counter: do not call the clock or the map for each observation.
struct TailPolicy {
  Mode mode;
  std::uint64_t lower=0,upper=0,skipped=0,verified=0;
  explicit TailPolicy(Mode m=mode_from_R("tails")):mode(m) {}
  ~TailPolicy() noexcept {
    try {
      bnpmccr_timing::count("tail_lower_evaluations",lower);
      bnpmccr_timing::count("tail_upper_evaluations",upper);
      bnpmccr_timing::count("tail_upper_skipped",skipped);
      bnpmccr_timing::count("tail_scores_verified",verified);
    } catch(...) {bnpmccr_timing::state().valid=false;}
  }
  template<class Lower,class Upper>
  double score(Lower low,Upper up,const char* label) {
    using namespace bnpmccr_c4;
    const double lf=low();++lower;
    double ls=0;
    if(mode==OFF || !(lf<=log_half())) {ls=up();++upper;} else ++skipped;
    if(std::isnan(lf) || std::isnan(ls) || lf>0 || ls>0)
      require(false,std::string(label)+": invalid log tails.");
    const bool chosen_lower=lf<=log_half();
    const double lp=chosen_lower?lf:ls;
    if(!std::isfinite(lp)) require(false,std::string(label)+": finite-input tail underflowed even in log form.");
    const double value=R::qnorm(lp,0,1,chosen_lower,1);
    if(!std::isfinite(value)) require(false,std::string(label)+": normal quantile is not finite.");
    if(mode==VERIFY) {
      // Reuse the already computed lower tail; evaluate the omitted upper tail
      // only for verification. No complementary probability subtraction.
      const double actual_upper=lf<=log_half()?up():ls;
      if(lf<=log_half()) ++upper;
      const double reference=normal_score(lf,actual_upper,label);
      if(std::memcmp(&value,&reference,sizeof(double)))
        Rcpp::stop("OPT8 tail verification mismatch.");
      ++verified;
    }
    return value;
  }
};
struct IntervalBatch {
  Mode mode;
  bnpmccr_opt10::Mode opt10_mode;
  bnpmccr_opt10::QuadratureStats opt10_stats;
  const bnpmccr_speed7::Mode speed7_mode;
  std::uint64_t speed7_rows=0,speed7_checked=0;
  std::uint64_t rows=0,quadrature=0,finite_cdf=0,one_sided=0,all_real=0,verified=0;
  explicit IntervalBatch(Mode m=mode_from_R("tails"),
    bnpmccr_opt10::Mode q=bnpmccr_opt10::mode_from_R("intervals"),
    bnpmccr_speed7::Mode speed7=bnpmccr_speed7::mode_from_R()):mode(m),opt10_mode(q),speed7_mode(speed7) {}
  ~IntervalBatch() noexcept {
    try {
      bnpmccr_timing::count("interval_rows",rows);
      if(speed7_mode!=bnpmccr_speed7::OFF) {
        bnpmccr_timing::count("speed7_paired_quadrature_rows",speed7_rows);
        bnpmccr_timing::count("speed7_quadrature_verified_rows",speed7_checked);
      }
      bnpmccr_timing::count("interval_quadrature_rows",quadrature);
      bnpmccr_timing::count("interval_finite_cdf_rows",finite_cdf);
      bnpmccr_timing::count("interval_one_sided_rows",one_sided);
      bnpmccr_timing::count("interval_all_real_rows",all_real);
      bnpmccr_timing::count("interval_verified_rows",verified);
      if(opt10_mode!=bnpmccr_opt10::OFF) {
        bnpmccr_timing::count("opt10_quadrature_rows",opt10_stats.rows);
        bnpmccr_timing::count("opt10_quadrature_polynomial_nodes",opt10_stats.polynomial_nodes);
        bnpmccr_timing::count("opt10_quadrature_libm_nodes",opt10_stats.libm_nodes);
        bnpmccr_timing::count("opt10_quadrature_verified",opt10_stats.verified);
        bnpmccr_timing::count("opt10_quadrature_byte_different",opt10_stats.byte_different);
        auto& st=bnpmccr_timing::state();
        if(st.enabled && st.running) {
          st.counters["opt10_quadrature_max_abs_error"]=std::max(st.counters["opt10_quadrature_max_abs_error"],opt10_stats.max_abs);
          st.counters["opt10_quadrature_max_scaled_error"]=std::max(st.counters["opt10_quadrature_max_scaled_error"],opt10_stats.max_scaled);
        }
      }
    } catch(...) {bnpmccr_timing::state().valid=false;}
  }
  // Only after finite preflight rejected the short-interval branch. Reuse
  // exactly the already-rounded standardizations; no reciprocal/reassociation.
  double prepared_wide(long double a,long double b) {
    using namespace bnpmccr_c4;
    ++rows;
    require(std::isfinite(a) && std::isfinite(b),"standardized normal bounds overflowed.");
    ++finite_cdf;
    const double ad=static_cast<double>(a),bd=static_cast<double>(b);
    require(std::isfinite(ad) && std::isfinite(bd) && ad<bd,
            "standardized bounds cannot be distinguished in double precision.");
    const double answer=ad>=0?
      log_subtract(R::pnorm(ad,0,1,0,1),R::pnorm(bd,0,1,0,1)):
      log_subtract(R::pnorm(bd,0,1,1,1),R::pnorm(ad,0,1,1,1));
    require(std::isfinite(answer) && answer<=0,
            "normal interval log probability is unresolved; no small constant was substituted.");
    return answer;
  }
  double value(double lower,double upper,double mean,double sd) {
    using namespace bnpmccr_c4;
    ++rows;
    if(mode==OFF) return normal_log_interval(lower,upper,mean,sd);
    validate_interval(lower,upper,mean,sd);
    double answer;
    if(lower==-infinity() && upper==infinity()) {++all_real;answer=0.;}
    else if(lower==-infinity() || upper==infinity()) {
      // Original log_subtract(a,-Inf) returns a. The infinite-end pnorm call
      // is identically -Inf and is the ONLY omitted interval-CDF evaluation.
      const bool lower_tail=(lower==-infinity());
      const double bound=lower_tail?upper:lower;
      const long double standardized=(static_cast<long double>(bound)-mean)/sd;
      const double x=static_cast<double>(standardized);
      require(std::isfinite(standardized) && std::isfinite(x),
              "standardized normal bounds overflowed.");
      answer=lower_tail ? R::pnorm(x,0,1,1,1) :
        (x>=0 ? R::pnorm(x,0,1,0,1) : log_subtract(0.0,R::pnorm(x,0,1,1,1)));
      ++one_sided;
      require(std::isfinite(answer) && answer<=0,
              "normal interval log probability is unresolved; no small constant was substituted.");
    } else {
      const long double a=(static_cast<long double>(lower)-mean)/sd;
      const long double b=(static_cast<long double>(upper)-mean)/sd;
      require(std::isfinite(a) && std::isfinite(b),"standardized normal bounds overflowed.");
      const long double width=(static_cast<long double>(upper)-lower)/sd;
      const long double mode_value=a>=0?a:(b<=0?b:0);
      if(std::isfinite(width) && width>0 && width*(std::fabs(mode_value)+width/2)<=1) {
        ++quadrature;
        // An explicit older VERIFY keeps its original bit-exact semantics.
        const auto qmode=mode==VERIFY?bnpmccr_opt10::OFF:opt10_mode;
        if(speed7_mode!=bnpmccr_speed7::OFF && qmode==bnpmccr_opt10::FAST) {
          if(!bnpmccr_speed7::paired_integral(a,width,answer,opt10_stats))
            answer=bnpmccr_opt10::short_integral(a,width,qmode,&opt10_stats);
          ++speed7_rows;
          if(speed7_mode==bnpmccr_speed7::VERIFY) {
            const double ref=bnpmccr_opt10::short_integral(a,width,qmode);
            if(std::memcmp(&answer,&ref,sizeof(double)))
              Rcpp::stop("SPEED7 paired quadrature differs from OPT10.");
            ++speed7_checked;
          }
        } else answer=bnpmccr_opt10::short_integral(a,width,qmode,&opt10_stats);
      } else {
        ++finite_cdf;
        const double ad=static_cast<double>(a),bd=static_cast<double>(b);
        require(std::isfinite(ad) && std::isfinite(bd) && ad<bd,
                "standardized bounds cannot be distinguished in double precision.");
        if(ad>=0) answer=log_subtract(R::pnorm(ad,0,1,0,1),R::pnorm(bd,0,1,0,1));
        else answer=log_subtract(R::pnorm(bd,0,1,1,1),R::pnorm(ad,0,1,1,1));
        require(std::isfinite(answer) && answer<=0,
                "normal interval log probability is unresolved; no small constant was substituted.");
      }
    }
    if(mode==VERIFY) {
      const double reference=normal_log_interval(lower,upper,mean,sd);
      if(std::memcmp(&answer,&reference,sizeof(double)))
        Rcpp::stop("OPT8 interval verification mismatch.");
      ++verified;
    }
    return answer;
  }
};
}
#endif
