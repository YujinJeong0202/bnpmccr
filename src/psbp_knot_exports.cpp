// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(cpp11)]]
#include <RcppArmadillo.h>
#include "bnpmccr_psbp_core.h"

// Shared normalized prior used by R's MH ratios and both C++ knot samplers.
// [[Rcpp::export]]
Rcpp::NumericVector knotLogPriorCpp(double omega, int L, Rcpp::IntegerVector counts) {
  bnpmccr_knot::require_omega(omega);
  Rcpp::NumericVector ans(counts.size());
  for (R_xlen_t i=0;i<counts.size();++i)
    ans[i]=bnpmccr_knot::log_mass(omega,L,counts[i]);
  return ans;
}

// Deterministic diagnostic export: no simulation, no mutation, no RNG use.


// Fail early if the full-design inverse-Gram prior cannot be represented.
// The validation does not change/drop/orthogonalize the stored basis.
// [[Rcpp::export]]
bool validatePSBPDesignCpp(const arma::mat& W_x) {
  const bnpmccr_psbp::Basis basis(W_x);
  return true;
}
