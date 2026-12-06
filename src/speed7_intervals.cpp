// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(cpp11)]]
#include <RcppArmadillo.h>
#include "bnpmccr_opt11_intervals.h"
#include <chrono>

// [[Rcpp::export(rng = false)]]
std::string speed7Version(){return bnpmccr_speed7::version();}

// Direct production entry for local fixtures, including invalid-input behavior.


// No R RNG: stresses the new worker against the retained OPT10 arithmetic,
// including std::exp fallbacks outside the polynomial's domain.

