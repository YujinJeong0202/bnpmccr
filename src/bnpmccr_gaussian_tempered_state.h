#ifndef BNPMCCR_GAUSSIAN_TEMPERED_STATE_H
#define BNPMCCR_GAUSSIAN_TEMPERED_STATE_H
#include <Rcpp.h>
#include <chrono>
#include <string>
#include "bnpmccr_knot_tempered.h"
namespace bnpmccr_tempered {
struct Count {
  double scheduled=0,attempted=0,accepted=0,changed=0,count_changed=0,multi_changed=0;
  double flips=0,scored=0,seconds=0,max_score_error=0,max_algebra_error=0;
};
struct Row {
  int iteration,margin,block,before_K,proposed_K,after_K,min_K,max_K,flips,inner_changes,count_steps,swap_steps;
  bool attempted,accepted;
  double log_ratio,endpoint_delta,path_ratio,algebra_error;
  std::string before,proposal,after;
};
struct State {
  int steps=0,every=1,inner=3,p=0,margins=0,burnin=0;
  bool verify=false,record=true;
  std::vector<double> temperatures;
  std::vector<int> blocks;
  std::vector<Count> all,post;
  std::vector<Row> rows;
  void initialize(const Rcpp::List& c,int predictors,int n_margins,int burn) {
    steps=Rcpp::as<int>(c["steps"]);every=Rcpp::as<int>(c["every"]);inner=Rcpp::as<int>(c["inner"]);
    temperatures=Rcpp::as<std::vector<double>>(c["temperatures"]);blocks=Rcpp::as<std::vector<int>>(c["blocks"]);
    verify=Rcpp::as<bool>(c["verify"]);record=Rcpp::as<bool>(c["record"]);
    p=predictors;margins=n_margins;burnin=burn;
    require(steps>=0 && steps<=20 && every>=1 && inner>=1 && inner<=100,"Invalid Gaussian tempered controls.");
    require(temperatures.size()>=2 && temperatures.size()<=12 && temperatures[0]==1,"Invalid Gaussian temperature ladder.");
    for(size_t j=1;j<temperatures.size();++j)
      require(std::isfinite(temperatures[j]) && temperatures[j]>temperatures[j-1] && temperatures[j]<=100,
              "Invalid Gaussian temperature ladder.");
    for(int b:blocks)require(b>=1 && b<=p,"Gaussian tempered block outside predictor range.");
    all.resize(p*margins);post.resize(p*margins);
  }
  bool enabled(int block,int iteration) const {
    return steps>0 && iteration%every==0 && std::find(blocks.begin(),blocks.end(),block+1)!=blocks.end();
  }
  void add(int margin,int block,int iteration,int K,const Move& m,int scores,double sec,double err,
           const std::string& before,const std::string& proposal,const std::string& after) {
    const int proposed_K=int(m.proposed.size()),after_K=m.accepted?proposed_K:K;
    auto update=[&](Count& c) {
      ++c.scheduled;c.attempted+=m.attempted;c.accepted+=m.accepted;c.changed+=(m.flips>0);
      c.count_changed+=(after_K!=K);c.multi_changed+=(m.flips>1);c.flips+=m.flips;
      c.scored+=scores;c.seconds+=sec;c.max_score_error=std::max(c.max_score_error,err);
      c.max_algebra_error=std::max(c.max_algebra_error,m.algebra_error);
    };
    update(all[margin*p+block]);if(iteration>burnin)update(post[margin*p+block]);
    if(record)rows.push_back(Row{iteration,margin+1,block+1,K,proposed_K,after_K,m.min_K,m.max_K,
      m.flips,m.inner_changes,m.count_steps,m.swap_steps,m.attempted,m.accepted,m.log_ratio,
      m.endpoint_delta,m.path_reverse_ratio,m.algebra_error,before,proposal,after});
  }
  Rcpp::DataFrame summary(bool retained) const {
    using namespace Rcpp;const auto& x=retained?post:all;int n=x.size();
    IntegerVector margin(n),block(n);NumericVector scheduled(n),attempted(n),accepted(n),rate(n),changed(n),
      change_rate(n),count_changed(n),multi(n),flips(n),scores(n),seconds(n),err(n),algebra(n);
    for(int j=0;j<n;++j) {
      const auto& c=x[j];margin[j]=j/p+1;block[j]=j%p+1;scheduled[j]=c.scheduled;attempted[j]=c.attempted;
      accepted[j]=c.accepted;rate[j]=c.attempted?c.accepted/c.attempted:NA_REAL;changed[j]=c.changed;
      change_rate[j]=c.attempted?c.changed/c.attempted:NA_REAL;count_changed[j]=c.count_changed;
      multi[j]=c.multi_changed;flips[j]=c.flips;scores[j]=c.scored;seconds[j]=c.seconds;
      err[j]=c.max_score_error;algebra[j]=c.max_algebra_error;
    }
    return DataFrame::create(_["margin"]=margin,_["predictor_block"]=block,_["scheduled"]=scheduled,
      _["attempted"]=attempted,_["accepted"]=accepted,_["acceptance_rate"]=rate,_["changed"]=changed,
      _["change_rate"]=change_rate,_["count_changes"]=count_changed,_["multi_indicator_changes"]=multi,
      _["changed_indicators"]=flips,_["unique_score_evaluations"]=scores,_["elapsed_seconds"]=seconds,
      _["max_score_error"]=err,_["max_algebra_error"]=algebra);
  }
  Rcpp::List info() const {
    using namespace Rcpp;int n=rows.size();
    IntegerVector iteration(n),margin(n),block(n),bk(n),pk(n),ak(n),mn(n),mx(n),flips(n),inner(n),count(n),swap(n);
    LogicalVector attempted(n),accepted(n);NumericVector ratio(n),endpoint(n),path(n),algebra(n);
    CharacterVector before(n),proposal(n),after(n);
    for(int j=0;j<n;++j) {
      const auto& r=rows[j];iteration[j]=r.iteration;margin[j]=r.margin;block[j]=r.block;
      bk[j]=r.before_K;pk[j]=r.proposed_K;ak[j]=r.after_K;mn[j]=r.min_K;mx[j]=r.max_K;
      flips[j]=r.flips;inner[j]=r.inner_changes;count[j]=r.count_steps;swap[j]=r.swap_steps;
      attempted[j]=r.attempted;accepted[j]=r.accepted;ratio[j]=r.log_ratio;
      endpoint[j]=r.endpoint_delta;path[j]=r.path_ratio;algebra[j]=r.algebra_error;
      before[j]=r.before;proposal[j]=r.proposal;after[j]=r.after;
    }
    List trace=List::create(_["iteration"]=iteration,_["margin"]=margin,_["predictor_block"]=block,
      _["K_before"]=bk,_["K_proposal"]=pk,_["K_after"]=ak,_["path_min_K"]=mn,_["path_max_K"]=mx,
      _["attempted"]=attempted,_["accepted"]=accepted,_["changed_indicators"]=flips,
      _["inner_changes"]=inner,_["count_steps"]=count,_["swap_steps"]=swap,
      _["log_acceptance_ratio"]=ratio,_["endpoint_delta"]=endpoint,_["path_reverse_ratio"]=path,
      _["algebra_error"]=algebra);
    trace["before_mask"]=before;trace["proposal_mask"]=proposal;trace["after_mask"]=after;
    return List::create(_["version"]=version(),_["steps"]=steps,_["every"]=every,_["inner"]=this->inner,
      _["temperatures"]=temperatures,_["blocks"]=blocks,_["summary"]=summary(false),_["post_burnin"]=summary(true),
      _["trace"]=DataFrame(trace),_["target_changed"]=false,_["prior_changed"]=false,
      _["knot_count_forced"]=false,_["uses_R_callbacks"]=false,
      _["scope"]="Gaussian predictor blocks only; other response and copula update order unchanged",
      _["temperature_target"]="coefficient-integrated conditional knot posterior, including original knot prior",
      _["inner_kernel"]="equal mixture: random-scan indicator Gibbs and retained-subset heat-bath swap");
  }
};
}
#endif
