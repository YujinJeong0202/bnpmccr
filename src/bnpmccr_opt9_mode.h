#ifndef BNPMCCR_OPT9_MODE_H
#define BNPMCCR_OPT9_MODE_H
#include <Rcpp.h>
#include <string>
namespace bnpmccr_opt9 {
enum Mode { OFF=0, VERIFY=1, FAST=2 };
inline const char* version() {return "reuse_logtails_current_opt9_v1";}
inline Mode mode_from_R(const char* part=nullptr) {
  return FAST;
}
}
#endif
