#ifndef BNPMCCR_OPT10_MODE_H
#define BNPMCCR_OPT10_MODE_H
#include <Rcpp.h>
#include <string>
namespace bnpmccr_opt10 {
enum Mode { OFF=0, VERIFY=1, FAST=2 };
inline const char* version() { return "gram_bounds_quadrature_opt10_v1"; }
inline Mode mode_from_R(const char* part=nullptr) {
  return FAST;
}
}
#endif
