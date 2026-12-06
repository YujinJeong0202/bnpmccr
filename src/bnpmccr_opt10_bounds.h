#ifndef BNPMCCR_OPT10_BOUNDS_H
#define BNPMCCR_OPT10_BOUNDS_H
#include "bnpmccr_opt8_tail.h"
#include "bnpmccr_opt10_mode.h"
namespace bnpmccr_opt10 {
struct PreferredCountTail {
  Mode mode;
  std::uint64_t upper_first=0,lower_saved=0,wrong_hint=0,verified=0;
  explicit PreferredCountTail(Mode m=mode_from_R("bounds")):mode(m) {}
  ~PreferredCountTail() noexcept {
    if(mode==OFF) return;
    try {
      bnpmccr_timing::count("opt10_count_upper_first",upper_first);
      bnpmccr_timing::count("opt10_count_lower_calls_saved",lower_saved);
      bnpmccr_timing::count("opt10_count_hint_fallbacks",wrong_hint);
      bnpmccr_timing::count("opt10_count_scores_verified",verified);
    } catch(...) {bnpmccr_timing::state().valid=false;}
  }
  template<class Lower,class Upper>
  double score(bnpmccr_opt8::TailPolicy& tails,bool prefer_upper,
               Lower low,Upper up,const char* label) {
    if(mode==OFF || !prefer_upper) return tails.score(low,up,label);
    using namespace bnpmccr_c4;
    ++upper_first;
    const double ls=up();++tails.upper;
    if(std::isnan(ls) || ls>0) require(false,std::string(label)+": invalid log tails.");
    // The hint alone never selects the qnorm tail. The evaluated log-CDF must
    // certify a small tail. At/near 1/2 re-evaluate F and use the old tie rule.
    const bool small=std::isfinite(ls) && ls<log_half()-8*std::numeric_limits<double>::epsilon();
    double lf=0,answer;
    if(small) {
      ++lower_saved;answer=R::qnorm(ls,0,1,false,1);
      require(std::isfinite(answer),"count CDF: normal quantile is not finite.");
    } else {
      ++wrong_hint;lf=low();++tails.lower;
      answer=bnpmccr_c4::normal_score(lf,ls,label);
    }
    if(mode==VERIFY || tails.mode==bnpmccr_opt8::VERIFY) {
      if(small) {lf=low();++tails.lower;}
      const double ref=bnpmccr_c4::normal_score(lf,ls,label);
      if(std::memcmp(&answer,&ref,sizeof(double)))
        Rcpp::stop("OPT10 preferred count-tail score does not reproduce the reference.");
      ++verified;
    }
    return answer;
  }
};
}
#endif
