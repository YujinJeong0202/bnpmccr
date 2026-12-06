#ifndef BNPMCCR_MARGINAL_SWAP_H
#define BNPMCCR_MARGINAL_SWAP_H
#include <RcppArmadillo.h>
#include <chrono>
#include <algorithm>
#include <vector>
#include <string>
#include "bnpmccr_gaussian_bridge_state.h"
#include "bnpmccr_gaussian_tempered_state.h"
#include "bnpmccr_gaussian_mixture_state.h"

namespace bnpmccr_swap {
inline const char* version() { return "native_marginal_single_swap_v1_20261028"; }
struct Count {
  double scheduled=0, skipped=0, proposed=0, accepted=0, verified=0, max_error=0;
};
// Owned by one fit, with no process-global controls, R callbacks, or per-move
// R objects. Counters cost O(number of margins * number of predictor blocks).
struct State {
  bnpmccr_bridge::State gaussian_bridge;
  bnpmccr_tempered::State gaussian_tempered;
  bnpmccr_knot_mix::State gaussian_mixture;
  int p=0, burnin=0;
  bool verify=false;
  std::vector<int> steps;
  std::vector<std::string> types;
  std::vector<Count> all, post;
  std::vector<double> seconds, count_refreshes, post_count_refreshes, count_refresh_checks;
  void initialize(const Rcpp::List& x, int predictors, int burn) {
    p=predictors; burnin=burn;
    steps=Rcpp::as<std::vector<int>>(x["steps_by_margin"]);
    types=Rcpp::as<std::vector<std::string>>(x["response_type"]);
    verify=Rcpp::as<bool>(x["verify"]);
    if(p<1 || steps.size()!=types.size()) Rcpp::stop("Invalid native swap controls.");
    for(size_t k=0;k<steps.size();++k) {
      if(steps[k]<0 || steps[k]>50 || (types[k]=="gamma" && steps[k]!=0))
        Rcpp::stop("Invalid native swap step count.");
    }
    all.resize(p*steps.size()); post.resize(all.size()); seconds.assign(all.size(),0);
    count_refreshes.assign(steps.size(),0); post_count_refreshes.assign(steps.size(),0);
    count_refresh_checks.assign(steps.size(),0);
  }
  bool enabled(int k) const { return k>=0 && k<int(steps.size()) && steps[k]>0; }
  void add(int k, int q, int iteration, bool proposed, bool accepted,
           bool checked=false, double error=0) {
    const int j=k*p+q;
    auto update=[&](Count& c) {
      ++c.scheduled; c.skipped+=!proposed; c.proposed+=proposed;
      c.accepted+=accepted; c.verified+=checked; c.max_error=std::max(c.max_error,error);
    };
    update(all[j]); if(iteration>burnin) update(post[j]);
  }
  Rcpp::DataFrame summary(bool after_burnin) const {
    using namespace Rcpp;
    const auto& cs=after_burnin?post:all;
    const int n=cs.size();
    IntegerVector margin(n), block(n), attempts(n);
    CharacterVector family(n), kernel(n);
    NumericVector scheduled(n), skipped(n), proposed(n), accepted(n), rate(n), verified(n), error(n);
    for(int j=0;j<n;++j) {
      const int k=j/p; const auto& c=cs[j];
      margin[j]=k+1; block[j]=j%p+1; family[j]=types[k]; attempts[j]=steps[k];
      kernel[j]=(types[k]=="Gaussian" || types[k]=="binary" || types[k]=="ordinal")?
        "collapsed_single_swap":"projection_single_swap";
      scheduled[j]=c.scheduled; skipped[j]=c.skipped; proposed[j]=c.proposed;
      accepted[j]=c.accepted; rate[j]=c.proposed?c.accepted/c.proposed:NA_REAL;
      verified[j]=c.verified; error[j]=c.max_error;
    }
    return DataFrame::create(_["margin"]=margin,_["response_type"]=family,
      _["predictor_block"]=block,_["steps_per_block"]=attempts,_["kernel"]=kernel,
      _["scheduled"]=scheduled,_["skipped"]=skipped,_["proposed"]=proposed,
      _["accepted"]=accepted,_["acceptance_rate"]=rate,_["verified"]=verified,
      _["max_verification_error"]=error);
  }
};
// One clock pair per block/sweep, not per proposal. No timing R calls.
struct Timer {
  State& s; int index;
  std::chrono::steady_clock::time_point start;
  Timer(State& state,int k,int q):s(state),index(k*s.p+q),start(std::chrono::steady_clock::now()){}
  ~Timer(){s.seconds[index]+=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();}
};
}
#endif
