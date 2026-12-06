#ifndef BNPMCCR_OPT11_MODE_H
#define BNPMCCR_OPT11_MODE_H
#include <Rcpp.h>
#include <string>
#include <algorithm>
#include <cmath>
#ifdef _OPENMP
#include <omp.h>
#endif
namespace bnpmccr_opt11 {
enum Mode { OFF=0, VERIFY=1, FAST=2 };
inline const char* version(){return "spline_pairs_parallel_opt11_v1";}
inline Mode mode_from_R(const char* part=nullptr) {
  // Preserve the validated SPEED8 policy; spline Gram/bounds stay disabled.
  if (part && (std::string(part)=="gram" || std::string(part)=="bounds")) return OFF;
  return FAST;
}
inline int requested_threads() {
  SEXP x=Rf_GetOption1(Rf_install("bnpmccr.opt11.threads"));
  double value=Rf_isNull(x)?2.0:Rcpp::as<double>(x);
  if(!std::isfinite(value) || value<1 || value>8 || value!=std::floor(value))
    Rcpp::stop("bnpmccr.opt11.threads must be an integer in 1:8.");
  return static_cast<int>(value);
}
inline int available_threads(int requested) {
#ifdef _OPENMP
  return std::max(1,std::min(requested,omp_get_max_threads()));
#else
  (void)requested;return 1;
#endif
}
}
#endif
