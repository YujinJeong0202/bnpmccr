// [[Rcpp::plugins(cpp11)]]
#include <Rcpp.h>
#include "bnpmccr_block_timing.h"
namespace bnpmccr_timing { State& state() {static State value;return value;} }

// [[Rcpp::export(rng = false)]]
void opt7TimingStart(bool enabled=true) {bnpmccr_timing::state().reset(enabled);}
// [[Rcpp::export(rng = false)]]
void opt7TimingEnter(std::string label) {bnpmccr_timing::state().enter(label);}
// [[Rcpp::export(rng = false)]]
void opt7TimingExit() {bnpmccr_timing::state().leave();}
// [[Rcpp::export(rng = false)]]
void opt7TimingFinish(bool complete=true) {bnpmccr_timing::state().finish(complete);}

// A snapshot does not close running scopes. Export reports after Finish().
// [[Rcpp::export(rng = false)]]
Rcpp::List opt7TimingSnapshot() {
  const auto& s=bnpmccr_timing::state();
  const int n=s.nodes.size();
  Rcpp::IntegerVector id(n),parent(n),depth(n);
  Rcpp::CharacterVector label(n),path(n);
  Rcpp::NumericVector calls(n),inc(n),exc(n),pct(n);
  double total=0;for(const auto& x:s.nodes) if(x.parent<0) total+=x.inclusive;
  double exclusive_sum=0;
  for(int i=0;i<n;++i) {
    const auto& x=s.nodes[i];id[i]=i;parent[i]=x.parent;label[i]=x.label;path[i]=x.path;
    depth[i]=x.parent<0 ? 0 : depth[x.parent]+1;
    calls[i]=static_cast<double>(x.calls);inc[i]=x.inclusive;exc[i]=x.exclusive;
    exclusive_sum+=x.exclusive;pct[i]=total>0 ? 100*x.exclusive/total : NA_REAL;
  }
  Rcpp::CharacterVector names(s.counters.size());Rcpp::NumericVector values(s.counters.size());
  int j=0;for(const auto& x:s.counters) {names[j]=x.first;values[j++]=x.second;}
  values.attr("names")=names;
  return Rcpp::List::create(
    Rcpp::Named("version")="block_timing_opt7_v1",
    Rcpp::Named("enabled")=s.enabled,Rcpp::Named("running")=s.running,
    Rcpp::Named("complete")=s.complete,Rcpp::Named("valid")=s.valid,
    Rcpp::Named("clock")="std::chrono::steady_clock (elapsed wall seconds)",
    Rcpp::Named("total_seconds")=total,
    Rcpp::Named("exclusive_sum_seconds")=exclusive_sum,
    Rcpp::Named("closure_error_seconds")=exclusive_sum-total,
    Rcpp::Named("open_scopes")=static_cast<int>(s.stack.size()),
    Rcpp::Named("blocks")=Rcpp::DataFrame::create(
      Rcpp::Named("id")=id,Rcpp::Named("parent")=parent,Rcpp::Named("depth")=depth,
      Rcpp::Named("block")=label,Rcpp::Named("path")=path,
      Rcpp::Named("calls")=calls,Rcpp::Named("inclusive_seconds")=inc,
      Rcpp::Named("exclusive_seconds")=exc,Rcpp::Named("exclusive_percent_fit")=pct),
    Rcpp::Named("counters")=values);
}
