#ifndef BNPMCCR_GAMMA_TAIL_REUSE_H
#define BNPMCCR_GAMMA_TAIL_REUSE_H
#include "bnpmccr_opt8_tail.h"
namespace bnpmccr_gamma_fast {
// The existing count-margin preferred-tail strategy, applied to Gamma.
// x >= shape is only an evaluation-order hint. The computed upper log tail
// must be strictly below 1/2, with a rounding guard, before omitting the lower
// CDF. Otherwise use the original lower-tail test and its tie convention.
// This never forms 1-F, approximates a CDF, or changes a qnorm argument.
struct PreferredTail {
  std::uint64_t upper_first=0,lower_saved=0,fallbacks=0,verified=0;
  ~PreferredTail() noexcept {
    try {
      bnpmccr_timing::count("gamma_upper_first",upper_first);
      bnpmccr_timing::count("gamma_lower_calls_saved",lower_saved);
      bnpmccr_timing::count("gamma_tail_hint_fallbacks",fallbacks);
      bnpmccr_timing::count("gamma_tail_scores_verified",verified);
    } catch(...) {bnpmccr_timing::state().valid=false;}
  }
  template<class Lower,class Upper>
  double score(bnpmccr_opt8::TailPolicy& tails,bool prefer_upper,
               Lower low,Upper up,bool verify) {
    using namespace bnpmccr_c4;
    if(!prefer_upper||tails.mode==bnpmccr_opt8::OFF)
      return tails.score(low,up,"Gamma CDF");
    ++upper_first;
    const double ls=up();++tails.upper;
    require(!std::isnan(ls)&&ls<=0,"Gamma CDF: invalid log tails.");
    const bool small=std::isfinite(ls)&&ls<log_half()-8*std::numeric_limits<double>::epsilon();
    double lf=0,answer;
    if(small) {
      ++lower_saved;
      answer=R::qnorm(ls,0,1,false,1);
      require(std::isfinite(answer),"Gamma CDF: normal quantile is not finite.");
    } else {
      ++fallbacks;lf=low();++tails.lower;
      answer=normal_score(lf,ls,"Gamma CDF");
    }
    if(verify||tails.mode==bnpmccr_opt8::VERIFY) {
      if(small) {lf=low();++tails.lower;}
      const double reference=normal_score(lf,ls,"Gamma CDF");
      if(std::memcmp(&answer,&reference,sizeof(double)))
        Rcpp::stop("Gamma preferred-tail score differs from the original.");
      ++verified;
    }
    return answer;
  }
};
}
#endif
