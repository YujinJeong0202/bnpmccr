// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
#include "updateZCurrGamma2.h"   // header only
#include "updateZCurr.h"
#include "bnpmccr_tail_math.h"
#include <numeric>
#include <vector>
#include <algorithm>
#include "bnpmccr_opt2_cache.h"
#include <cstring>
#include "bnpmccr_opt4_mode.h"
#include "bnpmccr_opt5_proposals.h"

using namespace Rcpp;
using namespace arma;

// Combine two matrices in block-diagonal form.
arma::mat bdiag(const arma::mat &A, const arma::mat &B) {
  arma::mat C = arma::zeros<arma::mat>(A.n_rows + B.n_rows, A.n_cols + B.n_cols);
  C(arma::span(0, A.n_rows - 1), arma::span(0, A.n_cols - 1)) = A;
  C(arma::span(A.n_rows, A.n_rows + B.n_rows - 1),
    arma::span(A.n_cols, A.n_cols + B.n_cols - 1)) = B;
  return C;
}


// Draw from a multivariate normal distribution using Cholesky decomposition.
arma::vec mvnrnd(const arma::vec &mu, const arma::mat &Sigma) {
  int n = mu.n_elem;
  arma::vec Y = arma::randn(n);
  arma::mat U = arma::chol(Sigma);
  return mu + U.t() * Y;
}


