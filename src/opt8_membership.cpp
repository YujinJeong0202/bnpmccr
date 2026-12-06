// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(cpp11)]]
#include <RcppArmadillo.h>
#include "bnpmccr_opt2_cache.h"
#include "bnpmccr_opt9_rmath.h"
// This is the EXISTING OPT3-C sampler, not a second implementation or RNG.
SEXP sampleComponentLabelsOpt3C(SEXP weights);
namespace {
Rcpp::List grouped_rows(const Rcpp::IntegerVector& labels,int H) {
  Rcpp::IntegerVector counts(H);std::vector<std::vector<int> > rows(H);
  for(R_xlen_t i=0;i<labels.size();++i) {
    const int h=labels[i]-1;
    if(h<0 || h>=H) Rcpp::stop("OPT8 invalid membership label.");
    ++counts[h];rows[h].push_back(static_cast<int>(i)+1);
  }
  Rcpp::List result(H);for(int h=0;h<H;++h)result[h]=Rcpp::wrap(rows[h]);
  return Rcpp::List::create(Rcpp::Named("counts")=counts,Rcpp::Named("rows")=result);
}
}
// [[Rcpp::export(rng = false)]]
std::string optimization8Version() {return bnpmccr_opt8::version();}

// Deterministic path does not enter an RNG scope. draw=true calls the old
// sampler exactly once, including its R revsort and single-uniform algorithm.
Rcpp::List membershipOpt8WithTails(const arma::vec& alpha,const arma::mat& eta,
                         const arma::mat& z,const Rcpp::List& correlations,
                         const Rcpp::List& precisions,SEXP opt2_cache,
                         bool draw,bool retain_logs,bnpmccr_psbp_tails::Cache* tails) {
  bnpmccr_timing::Scope timer("cpp_membership");
  if(correlations.size()!=precisions.size() || correlations.size()!=static_cast<int>(eta.n_cols))
    Rcpp::stop("OPT8 correlation list dimensions differ.");
  std::vector<arma::mat> R(correlations.size()),P(precisions.size());
  for(int h=0;h<correlations.size();++h) {
    R[h]=Rcpp::as<arma::mat>(correlations[h]);P[h]=Rcpp::as<arma::mat>(precisions[h]);
  }
  auto* cache=bnpmccr_opt2::workspace(opt2_cache);
  bnpmccr_opt8::MembershipCache local;
  bnpmccr_opt8::MembershipResult value;
  const auto mode9=bnpmccr_opt9::mode_from_R("normal");
  if(mode9==bnpmccr_opt9::OFF) {
    value=bnpmccr_opt8::membership_probabilities(alpha,eta,z,R,P,cache?cache->membership:local,
      [](double x,bool lower){return R::pnorm(x,0,1,lower,1);},
      [](){Rcpp::checkUserInterrupt();},retain_logs);
  } else {
    bnpmccr_opt9::PairState state;
    bnpmccr_opt9::PairedLogNormal normal{&state,mode9==bnpmccr_opt9::VERIFY};
    value=bnpmccr_opt8::membership_probabilities(alpha,eta,z,R,P,cache?cache->membership:local,
        normal,[](){Rcpp::checkUserInterrupt();},retain_logs,
        mode9==bnpmccr_opt9::FAST?tails:nullptr);
    bnpmccr_timing::count("opt9_normal_pair_calls",state.pairs);
    bnpmccr_timing::count("opt9_normal_pair_verified",state.verified);
    bnpmccr_timing::count("opt9_normal_pair_byte_different",state.byte_different);
    auto& timing=bnpmccr_timing::state();
    if(timing.enabled && timing.running) timing.counters["opt9_normal_pair_max_abs_error"]=
      std::max(timing.counters["opt9_normal_pair_max_abs_error"],state.max_abs_error);
  }
  Rcpp::NumericMatrix weights=Rcpp::wrap(value.probabilities);
  Rcpp::List result=Rcpp::List::create(
    Rcpp::Named("probabilities")=weights,
    Rcpp::Named("min_log_weight")=value.min_log_weight,
    Rcpp::Named("below_old_floor")=value.below_old_floor,
    Rcpp::Named("log_weights")=Rcpp::wrap(value.log_weights));
  if(draw) {
    bnpmccr_timing::Scope timer("membership_draw_and_group");
    Rcpp::RObject sampled=sampleComponentLabelsOpt3C(weights);
    if(sampled.isNULL()) Rcpp::stop("OPT8 existing sampler declined validated probabilities.");
    Rcpp::IntegerVector labels(sampled);
    Rcpp::List groups=grouped_rows(labels,eta.n_cols);
    result["labels"]=labels;result["counts"]=groups["counts"];result["rows"]=groups["rows"];
  }
  return result;
}

Rcpp::List membershipOpt8(const arma::vec& alpha,const arma::mat& eta,
    const arma::mat& z,const Rcpp::List& correlations,const Rcpp::List& precisions,
    SEXP opt2_cache=R_NilValue,bool draw=false,bool retain_logs=false) {
  return membershipOpt8WithTails(alpha,eta,z,correlations,precisions,opt2_cache,draw,retain_logs,nullptr);
}
