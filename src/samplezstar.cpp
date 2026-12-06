// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(cpp11)]]
#include <RcppArmadillo.h>
#include "bnpmccr_psbp_latent.h"
using namespace Rcpp;

// Only the numerical truncated-normal sampler is changed here. There remain
// H-1 sticks; the final component has no additional positive stick variable.
// PSBP knot/prior/empty-risk-set rules in update_dp.cpp are NOT changed.
NumericMatrix update_Z_star(IntegerVector Z_ind,
                            NumericMatrix WB_x,
                            NumericMatrix Z_star,
                            NumericVector alpha_h,
                            int H) {
  NumericMatrix result = clone(Z_star);
  bnpmccr_fill_psbp_latent(Z_ind, WB_x.begin(), WB_x.nrow(), WB_x.ncol(),
                         alpha_h.begin(), alpha_h.size(), result, H);
  return result;
}
