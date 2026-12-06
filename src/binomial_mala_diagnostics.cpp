// [[Rcpp::depends(RcppArmadillo)]]
#include "bnpmccr_binomial_mala.h"
using namespace Rcpp;
// Diagnostic endpoint uses the same analytic row score as production.
// [[Rcpp::export]]
List binomialMalaScoreCheck(const arma::vec& y,const arma::vec& eta,double trials,
                           const arma::vec& mu,const arma::vec& sd) {
  int n=y.n_elem;
  if(eta.n_elem!=y.n_elem||mu.n_elem!=y.n_elem||sd.n_elem!=y.n_elem)
    stop("Lengths differ.");
  NumericVector ll(n),g(n),lo(n),hi(n);
  for(int i=0;i<n;++i) {
    const auto b=bnpmccr_c4::count_bounds(y[i],eta[i],trials,true);
    lo[i]=b.lower;hi[i]=b.upper;
    ll[i]=bnpmccr_c4::normal_log_interval(lo[i],hi[i],mu[i],sd[i]);
    g[i]=bnpmccr_mala::eta_score(y[i],trials,eta[i],lo[i],hi[i],mu[i],sd[i],ll[i]);
  }
  return List::create(_["log_likelihood"]=ll,_["gradient"]=g,_["lower"]=lo,_["upper"]=hi);
}
// [[Rcpp::export]]
List binomialMalaMetricCheck(const arma::mat& U,const arma::vec& scale,
                            const IntegerVector& pivot,const arma::vec& v,
                            const arma::vec& b,const arma::vec& proposed,
                            const arma::vec& g,const arma::vec& gp,double epsilon) {
  using namespace bnpmccr_native;
  LocalMetric m;m.U=U;m.scale=Vec(scale.begin(),scale.end());
  m.pivot=Idx(pivot.begin(),pivot.end());
  Vec bb(b.begin(),b.end()),pp(proposed.begin(),proposed.end());
  Vec d=bnpmccr_mala::drift(m,Vec(g.begin(),g.end()),epsilon);
  Vec dp=bnpmccr_mala::drift(m,Vec(gp.begin(),gp.end()),epsilon);
  return List::create(_["Mv"]=rv(bnpmccr_mala::metric_times(m,Vec(v.begin(),v.end()))),
    _["precision_square"]=bnpmccr_mala::precision_square(m,Vec(v.begin(),v.end())),
    _["log_q_ratio"]=bnpmccr_mala::log_q_ratio(m,bb,pp,d,dp,epsilon));
}


// [[Rcpp::export]]
List marginalMalaScoreCheck(const arma::vec& y,const arma::vec& eta,double parameter,
                           const arma::vec& mu,const arma::vec& sd,std::string family) {
  int n=y.n_elem;
  if(eta.n_elem!=y.n_elem||mu.n_elem!=y.n_elem||sd.n_elem!=y.n_elem)
    stop("Lengths differ.");
  if(family!="gamma" && family!="negative binomial" && family!="binomial") stop("Unsupported family.");
  NumericVector ll(n),g(n),lo(n,NA_REAL),hi(n,NA_REAL),z(n,NA_REAL);
  for(int i=0;i<n;++i) {
    if(family=="gamma") {
      z[i]=bnpmccr_c4::gamma_score(y[i],eta[i],parameter);
      ll[i]=bnpmccr_c4::gamma_log_density(y[i],eta[i],parameter)
        +R::dnorm(z[i],mu[i],sd[i],true)-R::dnorm(z[i],0,1,true);
      g[i]=bnpmccr_mala::gamma_eta_score(y[i],parameter,eta[i],z[i],mu[i],sd[i]);
    } else {
      const auto b=bnpmccr_c4::count_bounds(y[i],eta[i],parameter,family=="binomial");
      lo[i]=b.lower;hi[i]=b.upper;
      ll[i]=bnpmccr_c4::normal_log_interval(lo[i],hi[i],mu[i],sd[i]);
      if(family=="binomial")g[i]=bnpmccr_mala::eta_score(y[i],parameter,eta[i],lo[i],hi[i],mu[i],sd[i],ll[i]);
      else g[i]=bnpmccr_mala::nb_eta_score(y[i],parameter,eta[i],lo[i],hi[i],mu[i],sd[i],ll[i]);
    }
  }
  return List::create(_["log_likelihood"]=ll,_["gradient"]=g,_["lower"]=lo,_["upper"]=hi,_["z"]=z);
}
