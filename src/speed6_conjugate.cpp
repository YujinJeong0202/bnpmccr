// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
#include "bnpmccr_speed6_conjugate.h"
#include "bnpmccr_opt2_cache.h"
#include "bnpmccr_opt4_mode.h"
#include "bnpmccr_speed5_core.h"
#include "bnpmccr_block_timing.h"
#include <vector>
using namespace Rcpp;
using namespace arma;

arma::vec mvnrnd(const arma::vec& mu, const arma::mat& Sigma);

// [[Rcpp::export(rng = false)]]
std::string speed6Version() { return "conjugate_call_local_handoff_speed6_v1"; }

// Knot uniforms precede coefficient normals exactly as in the two original
// calls. inv(), covariance symmetrization, chol() and mean expressions stay in
// their original order. No precision-factor draws and no Gram/RHS substitution.
Rcpp::List speed6ConjugateUpdate(
    Rcpp::IntegerVector Gammacurr, const arma::mat& totalW,
    const arma::mat& Xmat, const arma::mat& W, const arma::mat& blockPriorInv,
    const arma::vec& d, const arma::mat& Y, const arma::mat& ZTilde,
    Rcpp::CharacterVector responseType, const arma::vec& g,
    int num_basis, int p, int k, int start, int end, double omegaM,
    const arma::vec& Rh, const arma::vec& zeta,
    const arma::mat& ZCurr, const arma::mat& WB,
    const Rcpp::List& invRCurr, const arma::ivec& Z_ind,
    SEXP opt2_cache = R_NilValue, SEXP opt9_design = R_NilValue,
    SEXP opt11_spline = R_NilValue, bool verify = false,
    bnpmccr_swap::State* swaps = nullptr, int iteration = 0) {
  // k is one-based for the knot sweep; the coefficient code below is zero-based.
  if (k<1 || k>responseType.size()) stop("SPEED6 invalid response index.");
  const std::string family=as<std::string>(responseType[k-1]);
  if (family!="Gaussian" && family!="binary" && family!="ordinal")
    stop("SPEED6 requires a Gaussian, binary or ordinal margin.");
  bnpmccr_speed6::Handoff handoff;
  handoff.swaps=swaps; handoff.iteration=iteration;
  {
    bnpmccr_timing::Scope timing("speed6_marginal_knots");
    Gammacurr=sampleGammaSpeed6Core(Gammacurr,totalW,Xmat,W,blockPriorInv,d,Y,
      ZTilde,responseType,g,num_basis,p,k,start,end,omegaM,Rh,zeta,
      opt2_cache,opt9_design,opt11_spline,&handoff);
  }
  --k;
  bnpmccr_timing::Scope timing("speed6_coefficient_proposal");
  bnpmccr_opt2::Workspace* cache=bnpmccr_opt2::workspace(opt2_cache);
  // Knot core already prepared the same W/cache, within this call.
  const int n=ZCurr.n_rows, m=ZCurr.n_cols;
  const auto opt4_mode=bnpmccr_opt4::mode_from_R();
  std::vector<int> gammaind;
  for (int i=start;i<=end;++i) if(Gammacurr[i]>0) gammaind.push_back(i-start);
  arma::uvec gammaind_arma(gammaind.size());
  for (size_t i=0;i<gammaind.size();++i) gammaind_arma[i]=gammaind[i];
  const bool selected=handoff.indices.n_elem==gammaind_arma.n_elem &&
    arma::all(handoff.indices==gammaind_arma);
  const arma::mat Wgamma=totalW.cols(gammaind_arma);
  auto reference_prior = [&]() -> arma::mat {
    std::vector<int> gammaind1;
    for (size_t i = p; i < gammaind.size(); ++i)
      gammaind1.push_back(gammaind[i] - p);

    arma::vec sub_g = g.subvec(k * p, (k + 1) * p - 1);

    std::vector<int> subgammind;
    for (size_t i = 0; i < gammaind1.size(); ++i) {
      if (gammaind1[i] <= (num_basis - 1) - 1)
        subgammind.push_back(gammaind1[i]);
    }
    arma::uvec subgammind_arma(subgammind.size());
    for (size_t i = 0; i < subgammind.size(); ++i)
      subgammind_arma(i) = subgammind[i];

    bnpmccr_opt4::PriorBlocks prior(blockPriorInv,blockPriorInv.n_rows+gammaind1.size(),opt4_mode);
    prior.append(bnpmccr_opt2::scaled_gram(cache,W,subgammind_arma,1.0 / sub_g(0)));
    for (int q = 2; q <= p; ++q) {
      int lowerBound = (q - 1) * (num_basis - 1);
      int upperBound = q * (num_basis - 1) - 1;
      std::vector<int> temp;
      for (size_t i = 0; i < gammaind1.size(); ++i) {
        if (gammaind1[i] >= lowerBound && gammaind1[i] <= upperBound)
          temp.push_back(gammaind1[i]);
      }
      if (!temp.empty()){
        arma::uvec temp_arma(temp.size());
        for (size_t i = 0; i < temp.size(); ++i)
          temp_arma(i) = temp[i];
        arma::mat block = bnpmccr_opt2::scaled_gram(cache,W,temp_arma,1.0 / sub_g(q - 1));
        prior.append(block);
      }
    }
    return prior.finish();

  };
  arma::mat prior_storage;
  if (!selected || !handoff.prior) prior_storage=reference_prior();
  const arma::mat& bdiagmat=(selected && handoff.prior)?*handoff.prior:prior_storage;
  if (selected && handoff.prior) {
    bnpmccr_timing::count("speed6_prior_reuses");
    if (verify && !bnpmccr_speed5::same_bits(bdiagmat,reference_prior()))
      stop("SPEED6 prior differs from the original coefficient calculation.");
  } else bnpmccr_timing::count("speed6_prior_fallbacks");

  // Gaussian divides EACH product before adding; do not replace by zeta/d.
  auto reference_zeta = [&]() -> arma::vec {
    std::vector<arma::mat> precisions(invRCurr.size());
    std::vector<unsigned char> ready(invRCurr.size(),0);
    arma::vec out(n,fill::zeros);
    for (int j=0;j<n;++j) {
      const int index=Z_ind[j]-1;
      if(index<0 || index>=invRCurr.size()) stop("Invalid component label in coefficient update.");
      if(!ready[index]) {precisions[index]=as<arma::mat>(invRCurr[index]);ready[index]=1;}
      const arma::mat& invR=precisions[index];
      for(int kk=0;kk<m;++kk) {
        if(kk==k) continue;
        if(family=="Gaussian") out[j]+=ZCurr(j,kk)*invR(k,kk)/d[k];
        else out[j]+=ZCurr(j,kk)*invR(k,kk);
      }
    }
    return out;
  };
  arma::vec gaussian_zeta;
  if(family=="Gaussian") gaussian_zeta=reference_zeta();
  const arma::vec& coefficient_zeta=family=="Gaussian"?gaussian_zeta:zeta;
  if(family!="Gaussian") {
    bnpmccr_timing::count("speed6_zeta_reuses");
    if(verify && !bnpmccr_speed5::same_bits(coefficient_zeta,reference_zeta()))
      stop("SPEED6 zeta differs from the original coefficient calculation.");
  }
  arma::mat weighted_storage;
  const bool weighted_ready=selected && handoff.weighted.n_rows==Wgamma.n_rows &&
    handoff.weighted.n_cols==Wgamma.n_cols;
  if(!weighted_ready) weighted_storage=Wgamma.each_col()%Rh;
  const arma::mat& weighted=weighted_ready?handoff.weighted:weighted_storage;
  if(weighted_ready) {
    bnpmccr_timing::count("speed6_weighted_reuses");
    if(verify && !bnpmccr_speed5::same_bits(weighted,arma::mat(Wgamma.each_col()%Rh)))
      stop("SPEED6 weighted design differs from the original coefficient calculation.");
  } else bnpmccr_timing::count("speed6_weighted_fallbacks");
  arma::vec ZTilde_k, muprop;
  arma::mat V;
  if(family=="Gaussian") {
    ZTilde_k=d[k]*ZCurr.col(k)+WB.col(k);
    V=(1.0/(d[k]*d[k]))*(Wgamma.t()*weighted)+bdiagmat;
  } else {
    ZTilde_k=ZCurr.col(k)+WB.col(k);
    V=(Wgamma.t()*weighted)+bdiagmat;
  }
  arma::mat inv_V=arma::inv(V);
  inv_V=0.5*(inv_V+inv_V.t());
  if(family=="Gaussian")
    muprop=inv_V*(Wgamma.t()*((1.0/(d[k]*d[k]))*(Rh%Y.col(k))+coefficient_zeta));
  else
    muprop=inv_V*(Wgamma.t()*((Rh%ZTilde_k)+coefficient_zeta));
  // Same helper as the unmodified updateCoefficients2().
  const arma::vec Bprop=mvnrnd(muprop,inv_V);
  if(verify) bnpmccr_timing::count("speed6_verified_updates");
  return List::create(Named("Bprop")=Bprop,Named("ZTilde")=ZTilde_k,
                      Named("Gamma")=Gammacurr);
}
