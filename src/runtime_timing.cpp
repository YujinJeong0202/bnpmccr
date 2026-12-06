// [[Rcpp::plugins(cpp11)]]
#include <Rcpp.h>
#include <cstring>
#include "bnpmccr_block_timing.h"
#include "bnpmccr_speed4_core.h"
using namespace Rcpp;

// [[Rcpp::export(rng = false)]]
std::string speed4Version() { return "compact_geometry_timing_speed4_v1"; }

// [[Rcpp::export(rng = false)]]
bool speed4TimingDetail(bool native_detail = true) {
  auto& s = bnpmccr_timing::state();
  if (s.running) stop("Cannot change timing detail inside an active timing session.");
  const bool old = s.native_detail; s.native_detail = native_detail; return old;
}






