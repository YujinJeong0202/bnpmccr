#ifndef BNPMCCR_GAUSSIAN_BRIDGE_STATE_H
#define BNPMCCR_GAUSSIAN_BRIDGE_STATE_H
#include <Rcpp.h>
#include <chrono>
#include <string>
#include "bnpmccr_knot_bridge.h"
namespace bnpmccr_bridge {
struct Count {
  double scheduled=0,proposed=0,accepted=0,changed=0,multi_changed=0,moved=0,scored=0;
  double inner_changes=0,seconds=0,max_score_error=0,max_algebra_error=0;
};
struct Row {
  int iteration,margin,block,K,moved,inner_changes;
  bool proposed,accepted;
  double log_ratio,endpoint_delta,upper_delta,up_forward,up_reverse,down_forward,down_reverse;
  std::string before,proposal,after;
};
struct State {
  int steps=0,inner=3,every=5,p=0,burnin=0,margins=0;
  bool verify=false,record=true;
  std::vector<int> blocks;
  std::vector<Count> all,post;
  std::vector<Row> rows;
  void initialize(const Rcpp::List& c,int predictors,int n_margins,int burn) {
    steps=Rcpp::as<int>(c["steps"]);inner=Rcpp::as<int>(c["inner"]);every=Rcpp::as<int>(c["every"]);
    blocks=Rcpp::as<std::vector<int>>(c["blocks"]);verify=Rcpp::as<bool>(c["verify"]);
    record=Rcpp::as<bool>(c["record"]);p=predictors;margins=n_margins;burnin=burn;
    require(steps>=0 && steps<=20 && inner>=1 && inner<=100 && every>=1,"Invalid Gaussian bridge controls.");
    for(int b:blocks)require(b>=1 && b<=p,"Gaussian bridge block outside predictor range.");
    all.resize(p*margins);post.resize(p*margins);
  }
  bool enabled(int block,int iteration) const {
    return steps>0 && iteration%every==0 && std::find(blocks.begin(),blocks.end(),block+1)!=blocks.end();
  }
  void add(int margin,int block,int iteration,int K,const Move& m,int scores,double sec,double err,
           const std::string& before,const std::string& proposal,const std::string& after) {
    auto update=[&](Count& c) {
      ++c.scheduled;c.proposed+=m.attempted;c.accepted+=m.accepted;c.changed+=(m.moved>0);
      c.multi_changed+=(m.moved>1);c.moved+=m.moved;c.scored+=scores;c.inner_changes+=m.inner_changes;
      c.seconds+=sec;c.max_score_error=std::max(c.max_score_error,err);
      c.max_algebra_error=std::max(c.max_algebra_error,m.algebra_error);
    };
    update(all[margin*p+block]);if(iteration>burnin)update(post[margin*p+block]);
    if(record)rows.push_back(Row{iteration,margin+1,block+1,K,m.moved,m.inner_changes,m.attempted,m.accepted,
      m.log_ratio,m.endpoint_delta,m.upper_delta,m.up_forward,m.up_reverse,m.down_forward,m.down_reverse,
      before,proposal,after});
  }
  Rcpp::DataFrame summary(bool retained) const {
    using namespace Rcpp;const auto& c=retained?post:all;int n=c.size();
    IntegerVector margin(n),block(n);NumericVector scheduled(n),proposed(n),accepted(n),rate(n),
      changed(n),change_rate(n),multi(n),moved(n),scores(n),seconds(n),err(n),algebra(n);
    for(int j=0;j<n;++j){margin[j]=j/p+1;block[j]=j%p+1;scheduled[j]=c[j].scheduled;
      proposed[j]=c[j].proposed;accepted[j]=c[j].accepted;rate[j]=proposed[j]?accepted[j]/proposed[j]:NA_REAL;
      changed[j]=c[j].changed;change_rate[j]=proposed[j]?changed[j]/proposed[j]:NA_REAL;
      multi[j]=c[j].multi_changed;moved[j]=c[j].moved;scores[j]=c[j].scored;seconds[j]=c[j].seconds;
      err[j]=c[j].max_score_error;algebra[j]=c[j].max_algebra_error;}
    return DataFrame::create(_["margin"]=margin,_["predictor_block"]=block,_["scheduled"]=scheduled,
      _["proposed"]=proposed,_["accepted"]=accepted,_["acceptance_rate"]=rate,_["changed"]=changed,
      _["change_rate"]=change_rate,_["multi_knot_changes"]=multi,_["moved_knots"]=moved,
      _["unique_score_evaluations"]=scores,_["elapsed_seconds"]=seconds,_["max_score_error"]=err,
      _["max_algebra_error"]=algebra);
  }
  Rcpp::List info() const {
    using namespace Rcpp;int n=rows.size();IntegerVector iteration(n),margin(n),block(n),K(n),moved(n),inner_changes(n);
    LogicalVector proposed(n),accepted(n);NumericVector ratio(n),endpoint(n),upper(n),uf(n),ur(n),df(n),dr(n);
    CharacterVector before(n),proposal(n),after(n);
    for(int j=0;j<n;++j){const auto& r=rows[j];iteration[j]=r.iteration;margin[j]=r.margin;block[j]=r.block;
      K[j]=r.K;moved[j]=r.moved;inner_changes[j]=r.inner_changes;proposed[j]=r.proposed;accepted[j]=r.accepted;
      ratio[j]=r.log_ratio;endpoint[j]=r.endpoint_delta;upper[j]=r.upper_delta;uf[j]=r.up_forward;
      ur[j]=r.up_reverse;df[j]=r.down_forward;dr[j]=r.down_reverse;
      before[j]=r.before;proposal[j]=r.proposal;after[j]=r.after;}
    return List::create(_["version"]=version(),_["steps"]=steps,_["inner"]=inner,_["every"]=every,
      _["blocks"]=blocks,_["summary"]=summary(false),_["post_burnin"]=summary(true),
      _["trace"]=DataFrame::create(_["iteration"]=iteration,_["margin"]=margin,_["predictor_block"]=block,
        _["K"]=K,_["proposed"]=proposed,_["accepted"]=accepted,_["moved_knots"]=moved,
        _["inner_changes"]=inner_changes,_["log_acceptance_ratio"]=ratio,_["endpoint_delta"]=endpoint,
        _["upper_delta"]=upper,_["up_forward"]=uf,_["up_reverse"]=ur,_["down_forward"]=df,
        _["down_reverse"]=dr,_["before_mask"]=before,_["proposal_mask"]=proposal,_["after_mask"]=after),
      _["target_changed"]=false,_["prior_changed"]=false,_["knot_count_forced"]=false,
      _["uses_R_callbacks"]=false,_["scope"]="Gaussian only; original knot-count Gibbs sweep retained");
  }
};
}
#endif
