#include <Rcpp.h>
#include "bnpmccr_opt10_mode.h"
#include "bnpmccr_opt11_mode.h"
// [[Rcpp::export(rng = false)]]
std::string optimization10Version() { return bnpmccr_opt10::version(); }
// [[Rcpp::export(rng = false)]]
std::string optimization11Version() { return bnpmccr_opt11::version(); }
