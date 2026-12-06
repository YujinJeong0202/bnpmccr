// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(cpp11)]]
#include <RcppArmadillo.h>
#include "bnpmccr_tail_math.h"
#include "bnpmccr_opt2_cache.h"
using namespace Rcpp;

// [[Rcpp::export]]
std::string c4NumericsVersion() { return bnpmccr_c4::version(); }

// Used BOTH by the R driver and, through the same scalar helper, by the C++
// coefficient proposal. parameter is trials (binomial) or size (NB).
List countNormalBounds(const arma::vec& y, const arma::vec& eta,
                       const std::string& family, const double parameter,
                       SEXP opt2_cache = R_NilValue) {
  using namespace bnpmccr_c4;
  require(y.n_elem == eta.n_elem, "count y and eta lengths differ.");
  require(family == "binomial" || family == "negative binomial",
          "count family must be binomial or negative binomial.");
  NumericVector lower(static_cast<R_xlen_t>(y.n_elem)), upper(static_cast<R_xlen_t>(y.n_elem));
  bnpmccr_opt2::Workspace* cache=bnpmccr_opt2::workspace(opt2_cache);
  if (cache) {
    const arma::mat bounds=bnpmccr_opt2::count(cache,y.memptr(),eta.memptr(),y.n_elem,parameter,family=="binomial");
    for (arma::uword i=0;i<y.n_elem;++i) {lower[i]=bounds(i,0);upper[i]=bounds(i,1);}
    return List::create(Named("lower")=lower,Named("upper")=upper);
  }
  const bnpmccr_opt3b::Mode mode=bnpmccr_opt3b::mode_from_R();
  bnpmccr_opt3b::CountBatch prepared(parameter,family=="binomial");
  for (arma::uword i = 0; i < y.n_elem; ++i) {
    try {
      const Bounds b = prepared.bounds(y[i],eta[i],mode);
      lower[i] = b.lower; upper[i] = b.upper;
    } catch (const std::exception& e) {
      stop("countNormalBounds (%s) row %d: %s", family.c_str(), int(i + 1), e.what());
    }
  }
  return List::create(Named("lower") = lower, Named("upper") = upper);
}

// Same Gamma parameterization as gamma_score, including the y-coordinate
// density Jacobian shape/exp(eta). This is NOT the copula density.


// Test/diagnostic entry points. The same core is called by all production paths.


