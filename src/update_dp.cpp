// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(cpp11)]]
#include <RcppArmadillo.h>
#include "bnpmccr_psbp_core.h"
#include "bnpmccr_opt2_cache.h"
#include "bnpmccr_opt4_mode.h"
#include "bnpmccr_opt6_mode.h"

// API retained for callers using this existing small helper.


namespace {
struct RPSBPRng {
  double uniform() { return R::runif(0.0,1.0); }
  double normal() { return R::rnorm(0.0,1.0); }
  double gamma(double shape,double scale) { return R::rgamma(shape,scale); }
  void interrupt() { Rcpp::checkUserInterrupt(); }
};
}

// Version functions in BOTH changed translation units detect mixed old/new DLLs.
// [[Rcpp::export]]
std::string psbpKnotVersion() { return "PSBP_knot_logweights_v1"; }

// Native callers retain the owned C++ result until the final frame write.
// No R list round trip and no by-value copies of the n x p / n x H inputs.
bnpmccr_psbp::State updateDPParametersNative(
    int H, int p2, const arma::ivec& membership, const arma::vec& gamma,
    const arma::mat& B, const arma::mat& zstar, const arma::vec& g, double omega,
    const arma::ivec& reached, const arma::vec& alpha, const arma::vec& beta,
    const arma::mat& eta, SEXP opt2_cache) {
  RPSBPRng rng;
  auto* cache=bnpmccr_opt2::workspace(opt2_cache);
  return bnpmccr_psbp::update(B,zstar,membership,H,p2,gamma,g,alpha,beta,eta,
    reached,omega,rng,cache ? &cache->psbp : nullptr,
    bnpmccr_opt4::mode_from_R(),bnpmccr_opt6::mode_from_R());
}


// First six return elements retain the original names AND positions.
// Only real sticks 1,...,H-1 are updated; the last parameter block is unused
// compatibility storage, never another random stick.
Rcpp::List updateDPParameters(
    int H,
    int p2,
    Rcpp::IntegerVector Z_ind,
    arma::vec Gammacurr_x,
    arma::mat W_x,
    arma::mat Z_star,
    arma::vec gh,
    double omegaC,
    arma::ivec num_pi2,
    arma::vec alpha_h,
    arma::vec BCurr_x,
    arma::mat WB_x,
    SEXP opt2_cache = R_NilValue
) {
  const bnpmccr_psbp::State s=updateDPParametersNative(H,p2,Rcpp::as<arma::ivec>(Z_ind),
    Gammacurr_x,W_x,Z_star,gh,omegaC,num_pi2,alpha_h,BCurr_x,WB_x,opt2_cache);
  return Rcpp::List::create(
    Rcpp::Named("Gammacurr_x")=s.gamma,
    Rcpp::Named("gh")=s.g,
    Rcpp::Named("alpha_h")=s.alpha,
    Rcpp::Named("BCurr_x")=s.beta,
    Rcpp::Named("WB_x")=s.eta,
    Rcpp::Named("num_pi2")=s.reached,
    Rcpp::Named("empty_reached")=s.empty,
    Rcpp::Named("singleton_reached")=s.singleton,
    Rcpp::Named("selected_knots")=s.knots,
    Rcpp::Named("version")=psbpKnotVersion()
  );
}
