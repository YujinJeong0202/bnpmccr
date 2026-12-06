#ifndef BNPMCCR_SPEED3_MODE_H
#define BNPMCCR_SPEED3_MODE_H
#include <Rcpp.h>
#include <string>
namespace bnpmccr_speed3 {
enum Mode { OFF=0, VERIFY=1, FAST=2 };
inline const char* version(){return "psbprop2_exact_preprocess_workspace_speed3_v1";}
inline Mode mode_from_R(const char* part=nullptr) {
  return FAST;
}
}
#endif
