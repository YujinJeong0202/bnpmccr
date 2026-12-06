#ifndef BNPMCCR_OPT8_MODE_H
#define BNPMCCR_OPT8_MODE_H
#include <Rcpp.h>
#include <string>
namespace bnpmccr_opt8 {
enum Mode { OFF=0, VERIFY=1, FAST=2 };
inline const char* version() {return "fixed_prior_tail_membership_opt8_v1";}
inline Mode mode_from_R(const char* part=nullptr) {
  return FAST;
}
}
#endif
