// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(cpp11)]]
#include <RcppArmadillo.h>
#include "bnpmccr_conditionals.h"
#include "bnpmccr_opt4_moments.h"
#include "bnpmccr_opt2_cache.h"
using namespace Rcpp;

// C4: return log probabilities, NOT ordinary probabilities. Do not log again.
List speed1CountPair(const Rcpp::List& RCurr,
                       const IntegerVector& Z_ind,
                       const arma::mat& ZCurr,
                       const int k,
                       const arma::vec& TUProp,
                       const arma::vec& TLProp,
                       const arma::vec& TU,
                       const arma::vec& TL,
                       SEXP opt2_cache = R_NilValue,
                       SEXP opt3d_cache = R_NilValue,
                     SEXP opt4_margin = R_NilValue, SEXP current_log_prob = R_NilValue) {
  using namespace bnpmccr_c4;
  const arma::uword n = ZCurr.n_rows;
  require(Z_ind.size() == static_cast<R_xlen_t>(n) &&
          TUProp.n_elem == n && TLProp.n_elem == n &&
          TU.n_elem == n && TL.n_elem == n && k >= 0 && static_cast<arma::uword>(k) < ZCurr.n_cols,
          "updateLogDiffLike input dimensions differ.");
  const bnpmccr_opt4::MarginMoments* moments=bnpmccr_opt4::checked_moments(
    opt4_margin,RCurr,Z_ind,ZCurr,k,opt3d_cache);
  const std::vector<Conditional> cond = moments ? std::vector<Conditional>() :
    make_conditionals(RCurr, ZCurr.n_cols, k, opt3d_cache);
  NumericVector proposed(static_cast<R_xlen_t>(n)), current(static_cast<R_xlen_t>(n));
  const bool have_current=!Rf_isNull(current_log_prob);
  NumericVector saved=have_current ? as<NumericVector>(current_log_prob) : NumericVector(0);
  if(have_current && saved.size()!=static_cast<R_xlen_t>(n))stop("SPEED1 cached interval length differs.");
  bnpmccr_opt2::Workspace* cache=bnpmccr_opt2::workspace(opt2_cache);
  if (cache) {
    arma::vec local_means,local_sds;
    if (!moments) {
      local_means.set_size(n);local_sds.set_size(n);
      for (arma::uword i=0;i<n;++i) {
        const int h=component_index(Z_ind[i],cond.size());
        local_means[i]=conditional_mean(ZCurr,i,cond[h]);local_sds[i]=cond[h].sd;
        if ((i & 1023U)==0) checkUserInterrupt();
      }
    }
    const arma::vec& means=moments ? moments->means : local_means;
    const arma::vec& sds=moments ? moments->sds : local_sds;
    const arma::vec& lc=TL; const arma::vec& uc=TU;
    auto value=[&](const arma::vec& lo,const arma::vec& hi) {
      return bnpmccr_opt2::interval_values(cache,lo,hi,means,sds);
    };
    const arma::vec vc=have_current ? arma::vec(saved.begin(),n,true) : value(lc,uc);
    const arma::vec vp=bnpmccr_opt2::proposed_interval_values(cache,lc,uc,TLProp,TUProp,means,sds,vc);
    for (arma::uword i=0;i<n;++i) {current[i]=vc(i,0);proposed[i]=vp(i,0);}
    return List::create(Named("log_prob_proposed")=proposed,Named("log_prob_current")=current);
  }
  bnpmccr_opt8::IntervalBatch interval_batch;
  for (arma::uword i = 0; i < n; ++i) {
    const int h = moments ? 0 : component_index(Z_ind[i], cond.size());
    const double mean = moments ? moments->means[i] : conditional_mean(ZCurr, i, cond[h]);
    const double sd = moments ? moments->sds[i] : cond[h].sd;
    try {
      current[i] = have_current ? saved[i] : interval_batch.value(TL[i], TU[i], mean, sd);
    } catch (const std::exception& e) {
      stop("updateLogDiffLike current row %d, margin %d: %s", int(i + 1), k + 1, e.what());
    }
    try {
      proposed[i] = interval_batch.value(TLProp[i], TUProp[i], mean, sd);
    } catch (const std::exception& e) {
      stop("updateLogDiffLike proposed row %d, margin %d: %s", int(i + 1), k + 1, e.what());
    }
    if ((i & 1023U) == 0) checkUserInterrupt();
  }
  return List::create(Named("log_prob_proposed") = proposed,
                      Named("log_prob_current") = current);
}


// C4: actual latent update, sharing the sampler used by the proposal and PSBP.
// k is zero-based. Read-only input is preserved; only the new column is returned.
NumericVector speed1CountRefresh(const Rcpp::List& RCurr,
                     const IntegerVector& Z_ind,
                     const arma::mat& ZCurr,
                     const int k,
                     const arma::vec& TL,
                     const arma::vec& TU,
                     SEXP opt3d_cache = R_NilValue,
                     SEXP opt4_margin = R_NilValue) {
  using namespace bnpmccr_c4;
  const arma::uword n = ZCurr.n_rows;
  NumericVector out(static_cast<R_xlen_t>(n));
  require(Z_ind.size() == static_cast<R_xlen_t>(n) &&
          TL.n_elem == n && TU.n_elem == n && k >= 0 && static_cast<arma::uword>(k) < ZCurr.n_cols,
          "updateZCurr input dimensions differ.");
  const bnpmccr_opt4::MarginMoments* moments=bnpmccr_opt4::checked_moments(
    opt4_margin,RCurr,Z_ind,ZCurr,k,opt3d_cache);
  const std::vector<Conditional> cond = moments ? std::vector<Conditional>() :
    make_conditionals(RCurr, ZCurr.n_cols, k, opt3d_cache);
  for (arma::uword i = 0; i < n; ++i) {
    const int h = moments ? 0 : component_index(Z_ind[i], cond.size());
    const double mean = moments ? moments->means[i] : conditional_mean(ZCurr, i, cond[h]);
    const double sd = moments ? moments->sds[i] : cond[h].sd;
    try {
      out[i] = truncated_normal(TL[i], TU[i], mean, sd);
    } catch (const std::exception& e) {
      stop("updateZCurr row %d, margin %d: %s", int(i + 1), k + 1, e.what());
    }
    if ((i & 1023U) == 0) checkUserInterrupt();
  }
  return out;
}

// The old Gamma transform, density and zeta arithmetic, using only the changed
// latent column. R performs the same three sum() calls in their original order.
List speed1GammaColumn(const NumericVector& y, const NumericVector& eta,
    const NumericMatrix& Z, int k, double shape, const IntegerVector& labels,
    const List& invR, SEXP opt2_cache=R_NilValue, SEXP opt3d_cache=R_NilValue) {
  const int n=y.size(),m=Z.ncol(),col=k-1;
  if(k<1||k>m||Z.nrow()!=n||eta.size()!=n||labels.size()!=n)
    stop("SPEED1 Gamma column dimensions differ.");
  auto* cache=bnpmccr_opt2::workspace(opt2_cache);
  arma::vec zz=bnpmccr_opt2::gamma(cache,y.begin(),eta.begin(),n,shape,false);
  arma::vec dd=bnpmccr_opt2::gamma(cache,y.begin(),eta.begin(),n,shape,true);
  NumericVector z(n),density(n),diagonal(n,0.0),cross(n,0.0);
  for(int i=0;i<n;++i){z[i]=zz[i];density[i]=dd[i];}
  auto mode=bnpmccr_opt3d::mode_from_R();
  if(mode==bnpmccr_opt3d::OFF){
    for(int i=0;i<n;++i){int h=bnpmccr_c4::component_index(labels[i],invR.size());NumericMatrix P=invR[h];diagonal[i]+=std::pow(z[i],2.0)*(1.0-P(col,col));}
    for(int j=0;j<m;++j){if(j==col)continue;for(int i=0;i<n;++i){NumericMatrix P=invR[labels[i]-1];cross[i]+=z[i]*Z(i,j)*P(col,j);}}
  } else if(n>0) {
    auto* workspace=bnpmccr_opt3d::workspace(opt3d_cache);
    auto diagonal_rows=bnpmccr_opt3d::supplied_rows(invR,labels,col,k,workspace);
    for(int i=0;i<n;++i)diagonal[i]+=std::pow(z[i],2.0)*(1.0-diagonal_rows[labels[i]-1][col]);
    if(m>1){
      auto rows=bnpmccr_opt3d::supplied_rows(invR,labels,col,m,workspace);
      for(int j=0;j<m;++j){if(j==col)continue;for(int i=0;i<n;++i)cross[i]+=z[i]*Z(i,j)*rows[labels[i]-1][j];}
    }
  }
  return List::create(Named("density")=density,Named("diagonal")=diagonal,Named("cross")=cross,Named("z")=z);
}
