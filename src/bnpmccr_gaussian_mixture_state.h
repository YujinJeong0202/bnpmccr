#ifndef BNPMCCR_GAUSSIAN_MIXTURE_STATE_H
#define BNPMCCR_GAUSSIAN_MIXTURE_STATE_H
#include <Rcpp.h>
#include <vector>
#include "bnpmccr_knot_mixture.h"
namespace bnpmccr_knot_mix {
struct Count { double bridge=0,tempered=0; };
struct Row { int iteration,margin,block;bool bridge; };
struct State {
  bool enabled=false,record=true;double probability=.5;
  int p=0,margins=0,burnin=0;
  std::vector<Count> all,post;std::vector<Row> rows;
  void initialize(const Rcpp::List& c,int predictors,int n_margins,int burn) {
    enabled=Rcpp::as<bool>(c["enabled"]);record=Rcpp::as<bool>(c["record"]);
    probability=Rcpp::as<double>(c["bridge_probability"]);
    if(!std::isfinite(probability)||probability<0||probability>1)
      Rcpp::stop("Invalid fixed Gaussian bridge probability.");
    p=predictors;margins=n_margins;burnin=burn;all.resize(p*margins);post.resize(p*margins);
  }
  template<class Uniform> int select(int margin,int block,int iteration,Uniform& uniform) {
    bool bridge=choose_bridge(probability,uniform);
    auto add=[&](Count& c){if(bridge)++c.bridge;else ++c.tempered;};
    add(all[margin*p+block]);if(iteration>burnin)add(post[margin*p+block]);
    if(record)rows.push_back(Row{iteration,margin+1,block+1,bridge});
    return bridge?1:2;
  }
  Rcpp::DataFrame summary(bool retained) const {
    using namespace Rcpp;const auto& cc=retained?post:all;int n=cc.size();
    IntegerVector margin(n),block(n);NumericVector bridge(n),tempered(n),scheduled(n);
    for(int i=0;i<n;++i){margin[i]=i/p+1;block[i]=i%p+1;bridge[i]=cc[i].bridge;
      tempered[i]=cc[i].tempered;scheduled[i]=bridge[i]+tempered[i];}
    return DataFrame::create(_["margin"]=margin,_["predictor_block"]=block,
      _["scheduled"]=scheduled,_["selected_bridge"]=bridge,_["selected_tempered"]=tempered);
  }
  Rcpp::List info() const {
    using namespace Rcpp;int n=rows.size();IntegerVector iteration(n),margin(n),block(n);CharacterVector selected(n);
    for(int i=0;i<n;++i){iteration[i]=rows[i].iteration;margin[i]=rows[i].margin;
      block[i]=rows[i].block;selected[i]=rows[i].bridge?"bridge":"tempered";}
    return List::create(_["version"]=version(),_["enabled"]=enabled,_["bridge_probability"]=probability,
      _["state_independent"]=true,_["adaptive"]=false,_["target_changed"]=false,
      _["summary"]=summary(false),_["post_burnin"]=summary(true),
      _["trace"]=DataFrame::create(_["iteration"]=iteration,_["margin"]=margin,
        _["predictor_block"]=block,_["selected"]=selected));
  }
};
}
#endif
