#ifndef BNPMCCR_SPEED6_CONJUGATE_H
#define BNPMCCR_SPEED6_CONJUGATE_H
#include <RcppArmadillo.h>
#include <memory>
#include "bnpmccr_marginal_swap.h"

namespace bnpmccr_speed6 {
// Exists only within one fused call. Inputs cannot change between producer and
// consumer; no external pointer, global cache, or cross-margin invalidation.
struct Handoff {
  bnpmccr_swap::State* swaps = nullptr;
  int iteration = 0;
  arma::uvec indices;
  std::shared_ptr<const arma::mat> prior;
  arma::mat weighted;
};
}

Rcpp::IntegerVector sampleGammaSpeed6Core(
    Rcpp::IntegerVector Gammacurr, const arma::mat& totalW,
    const arma::mat& Xmat, const arma::mat& W, const arma::mat& blockPriorInv,
    const arma::vec& d, const arma::mat& Y, const arma::mat& ZTilde,
    Rcpp::CharacterVector responseType, const arma::vec& g,
    int num_basis, int p, int k, int start, int end, double omegaM,
    const arma::vec& Rh, const arma::vec& zeta, SEXP opt2_cache,
    SEXP opt9_design, SEXP opt11_spline, bnpmccr_speed6::Handoff* handoff);
#endif
