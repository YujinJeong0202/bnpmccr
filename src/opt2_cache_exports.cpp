// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(cpp11)]]
#include <RcppArmadillo.h>
#include "bnpmccr_opt2_cache.h"



// A fresh external-pointer owner is made for every fit. It is not serializable
// as a reusable cache, and is never put in the posterior output object.
// [[Rcpp::export]]
SEXP createOptimizationCache() {
  Rcpp::XPtr<bnpmccr_opt2::Workspace> pointer(new bnpmccr_opt2::Workspace(),true,
    Rf_install("bnpmccr_opt2_workspace_v1"));
  return pointer;
}

namespace {
Rcpp::List cache_counts(const bnpmccr_opt2::Counts& c,std::size_t entries,std::size_t bytes) {
  return Rcpp::List::create(
    Rcpp::Named("hits")=static_cast<double>(c.hits),
    Rcpp::Named("misses")=static_cast<double>(c.misses),
    Rcpp::Named("evictions")=static_cast<double>(c.evictions),
    Rcpp::Named("design_resets")=static_cast<double>(c.resets),
    Rcpp::Named("entries")=static_cast<double>(entries),
    Rcpp::Named("payload_bytes")=static_cast<double>(bytes));
}
}
// For direct-call audits; no counters are added to the fit output.

