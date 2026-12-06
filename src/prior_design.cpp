// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(cpp11)]]
#include <RcppArmadillo.h>
#include "bnpmccr_opt2_cache.h"
#include "bnpmccr_opt9_rmath.h"
#include <limits>

// [[Rcpp::export(rng = false)]]
std::string optimization9Version(){return bnpmccr_opt9::version();}

// This explicit handle selects an owned, immutable source for prior blocks.
// It is not a token claiming that an independently supplied mutable W is equal.
// fit_bnpmccr constructs both from the same W, and VERIFY checks their equality.
// A large design falls back to the old full-comparison path instead of pinning
// an unbounded additional matrix. The handle is never returned with the fit.
// [[Rcpp::export(rng = false)]]
SEXP createPriorDesignOpt9(const arma::mat& W,int stride) {
  if(stride<=0 || !W.n_cols || W.n_cols%stride || !W.is_finite())
    Rcpp::stop("Invalid OPT9 prior design.");
  if(W.n_elem>64U*1024U*1024U/sizeof(double)) {
    bnpmccr_timing::count("opt9_owned_design_budget_fallbacks");return R_NilValue;
  }
  bnpmccr_opt9::DesignOwner owner=std::make_shared<const bnpmccr_opt9::FrozenPriorDesign>(W,stride);
  Rcpp::XPtr<bnpmccr_opt9::DesignOwner> token(new bnpmccr_opt9::DesignOwner(std::move(owner)),true,
    Rf_install("bnpmccr_opt9_prior_design_v1"));
  bnpmccr_timing::count("opt9_owned_prior_designs");return token;
}

void opt9RecordIW(int reused,int verified,double max_error,int bit_differences) {
  bnpmccr_timing::count("opt9_iw_scale_decompositions_reused",reused);
  bnpmccr_timing::count("opt9_iw_unused_reverse_inverses_skipped",reused);
  bnpmccr_timing::count("opt9_iw_log_gamma_evaluations_saved",2.*reused-1.);
  bnpmccr_timing::count("opt9_iw_verified",verified);
  bnpmccr_timing::count("opt9_iw_byte_different",bit_differences);
  auto& s=bnpmccr_timing::state();
  if(s.enabled && s.running)s.counters["opt9_iw_max_abs_log_mh_error"]=
    std::max(s.counters["opt9_iw_max_abs_log_mh_error"],max_error);
}

// Actual Rmath comparisons in the user's loaded package. No RNG scopes/calls.

