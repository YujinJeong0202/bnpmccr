// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(cpp11)]]
#include <RcppArmadillo.h>
#include "bnpmccr_speed5_workspace.h"
#include <chrono>
using namespace Rcpp;
// [[Rcpp::export(rng = false)]]
std::string speed5Version(){return "selected_design_marginal_pipeline_speed5_v1";}
// [[Rcpp::export(rng = false)]]
SEXP speed5SelectedCreate(double max_bytes=16777216.0, SEXP totalW=R_NilValue, SEXP W=R_NilValue) {
  if(!std::isfinite(max_bytes)||max_bytes<0 || max_bytes!=std::floor(max_bytes) || max_bytes>1073741824.0)
    stop("SPEED5 max_bytes must be a whole number in [0, 2^30].");
  if(Rf_isNull(totalW)!=Rf_isNull(W))stop("Provide both SPEED5 design matrices or neither.");
  std::unique_ptr<bnpmccr_speed5::OwnedDesigns> object;
  if(Rf_isNull(totalW))object.reset(new bnpmccr_speed5::OwnedDesigns(static_cast<std::size_t>(max_bytes)));
  else object.reset(new bnpmccr_speed5::OwnedDesigns(as<arma::mat>(totalW),as<arma::mat>(W),static_cast<std::size_t>(max_bytes)));
  XPtr<bnpmccr_speed5::OwnedDesigns> x(object.release(),true);
  R_SetExternalPtrTag(x,Rf_install("bnpmccr_speed5_selected_v1"));return x;
}
// The output is a NEW R matrix: mutating it cannot modify cache-owned memory.
// R's original row/column names are restored by the R wrapper when present.

// [[Rcpp::export(rng = false)]]
List speed5SelectedStats(SEXP token) {
  auto* p=bnpmccr_speed5::selected_handle(token);if(!p)return List::create();const auto& s=p->cache.stats;
  return List::create(Named("hits")=double(s.hits),Named("misses")=double(s.misses),Named("stale_rebuilt")=double(s.stale),
    Named("evictions")=double(s.evictions),Named("budget_bypasses")=double(s.bypasses),Named("verified")=double(s.verified),
    Named("bytes")=double(s.bytes),Named("cap_bytes")=double(p->cache.cap()),Named("entries")=double(p->cache.size()),
    Named("snapshot_bytes")=double(p->snapshot_bytes()),Named("compared_bytes")=double(s.compared_bytes),Named("avoided_selected_bytes")=double(s.avoided_selected_bytes));
}

// Same fixed inputs and selection sequence, no RNG and no full fitting.

