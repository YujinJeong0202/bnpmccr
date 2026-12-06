#ifndef UPDATEZCURR_H
#define UPDATEZCURR_H
#include <RcppArmadillo.h>

// TL and TU are n x 1 bounds for the selected zero-based margin k.
arma::mat updateZCurr_binom(
    const Rcpp::List& RCurr,
    const arma::ivec& Z_ind,
    arma::mat ZCurr,
    int k,
    const arma::mat& TL,
    const arma::mat& TU,
    SEXP opt3d_cache,
    SEXP opt4_margin
);
#endif
