#ifndef BNPMCCR_SPEED5_WORKSPACE_H
#define BNPMCCR_SPEED5_WORKSPACE_H
#include <RcppArmadillo.h>
#include "bnpmccr_speed5_core.h"
namespace bnpmccr_speed5 {
enum Mode {OFF=0,FAST=1,VERIFY=2};
inline Mode mode_from_R(const char* part) {
  return FAST;
}
inline OwnedDesigns* selected_handle(SEXP token) {
  if(Rf_isNull(token))return nullptr;
  if(TYPEOF(token)!=EXTPTRSXP || R_ExternalPtrTag(token)!=Rf_install("bnpmccr_speed5_selected_v1") || !R_ExternalPtrAddr(token))
    Rcpp::stop("Invalid/expired SPEED5 selected-design handle. Create a new fit in this R session.");
  Rcpp::XPtr<OwnedDesigns> x(token);return x.get();
}
inline std::shared_ptr<const arma::mat> selected(OwnedDesigns* handle,const arma::mat& x,const arma::uvec& idx,int source,Mode mode) {
  if(!handle||mode==OFF)return std::make_shared<arma::mat>(select_copy(x,idx));
  return handle->get(x,idx,source,mode==VERIFY);
}
}
#endif
