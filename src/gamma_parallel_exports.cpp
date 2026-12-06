#include <RcppArmadillo.h>
#include "bnpmccr_gamma_parallel.h"
// [[Rcpp::export(rng = false)]]
Rcpp::List gammaParallelInfo(int requested, int n) {
  const int available=bnpmccr_opt11::available_threads(requested);
  SEXP option=Rf_GetOption1(Rf_install("bnpmccr.gamma_parallel"));
  const std::string control=Rf_isNull(option)?"auto":Rcpp::as<std::string>(option);
  if(control!="auto"&&control!="off"&&control!="verify")
    Rcpp::stop("bnpmccr.gamma_parallel must be 'auto', 'off', or 'verify'.");
  const bool compatible=bnpmccr_gamma_parallel::compatible();
  return Rcpp::List::create(Rcpp::_["backend"]="isolated_R_4.5.0_mathlib",
    Rcpp::_["control"]=control,Rcpp::_["requested_threads"]=requested,
    Rcpp::_["available_threads"]=available,Rcpp::_["minimum_rows"]=static_cast<int>(bnpmccr_gamma_parallel::minimum_rows),
    Rcpp::_["runtime_compatible"]=compatible,
    Rcpp::_["eligible"]=available>=2&&n>=bnpmccr_gamma_parallel::minimum_rows&&compatible&&control!="off");
}
