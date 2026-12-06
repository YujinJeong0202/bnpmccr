#ifndef BNPMCCR_BINOMIAL_MALA_H
#define BNPMCCR_BINOMIAL_MALA_H
#include "bnpmccr_sampler_state.h"
#include "bnpmccr_tail_math.h"
namespace bnpmccr_mala {
using namespace bnpmccr_native;
inline double softplus(double x) {
  return std::max(x, 0.0) + std::log1p(std::exp(-std::abs(x)));
}
// d F_Bin(k; N, logistic(eta))/d eta = -p (N-k) pmf(k).
// Endpoints have derivative zero. Work in logs throughout the normal-score
// transformation; no CDF clipping and no omission of the copula conditional.
inline double log_boundary_term(double k, double N, double eta, double z,
                                double mu, double sd, double logmass) {
  if (k < 0 || k >= N) return R_NegInf;
  const double logp = -softplus(-eta), logq = -softplus(eta);
  const double logpmf = R::lgammafn(N+1)-R::lgammafn(k+1)-R::lgammafn(N-k+1)
                       + k*logp + (N-k)*logq;
  const double logdz = logp + std::log(N-k) + logpmf - R::dnorm(z,0,1,true);
  return R::dnorm((z-mu)/sd,0,1,true)-std::log(sd)+logdz-logmass;
}
inline double signed_exp_difference(double a, double b) {
  if (a == b) return 0;
  if (a > b) return std::exp(a) * (-std::expm1(b-a));
  return -std::exp(b) * (-std::expm1(a-b));
}
inline double eta_score(double y,double N,double eta,double lo,double hi,
                        double mu,double sd,double logmass) {
  return signed_exp_difference(log_boundary_term(y-1,N,eta,lo,mu,sd,logmass),
                               log_boundary_term(y,N,eta,hi,mu,sd,logmass));
}
// NB mean = exp(eta), size held fixed: dF(k)/deta=-(size+k)q pmf(k).
inline double nb_log_boundary_term(double k,double size,double eta,double z,
                                   double mu,double sd,double logmass) {
  if(k<0) return R_NegInf;
  const double odds=eta-std::log(size);
  const double logp=-softplus(odds),logq=-softplus(-odds);
  const double logpmf=R::lgammafn(k+size)-R::lgammafn(size)-R::lgammafn(k+1)
                     +size*logp+k*logq;
  const double logdz=std::log(size+k)+logq+logpmf-R::dnorm(z,0,1,true);
  return R::dnorm((z-mu)/sd,0,1,true)-std::log(sd)+logdz-logmass;
}
inline double nb_eta_score(double y,double size,double eta,double lo,double hi,
                           double mu,double sd,double logmass) {
  return signed_exp_difference(nb_log_boundary_term(y-1,size,eta,lo,mu,sd,logmass),
                               nb_log_boundary_term(y,size,eta,hi,mu,sd,logmass));
}
// Gamma mean = exp(eta), shape fixed. z=Phi^-1(F(y)); dz/deta=-y*f(y)/phi(z).
inline double gamma_eta_score(double y,double shape,double eta,double z,
                              double mu,double sd) {
  const double x=bnpmccr_c4::gamma_scaled_y(y,eta,shape);
  const double dz=-std::exp(std::log(x)+R::dgamma(x,shape,1.0,true)-R::dnorm(z,0,1,true));
  const double copula_score=z-(z-mu)/(sd*sd);
  return x-shape+copula_score*dz;
}
inline Vec transpose_solve(const Mat& U,const Vec& b) {
  Vec x(b.size());
  for (size_t i=0;i<b.size();++i) {
    long double a=b[i];
    for(size_t j=0;j<i;++j) a-=U(j,i)*x[j];
    x[i]=double(a)/U(i,i);
  }
  return x;
}
// M = S Pi U^-1 U^-T Pi' S, identical to the existing local-MH metric.
inline Vec metric_times(const LocalMetric& m,const Vec& g) {
  Vec b(g.size()),out(g.size());
  for(size_t j=0;j<g.size();++j) b[j]=m.scale[m.pivot[j]]*g[m.pivot[j]];
  Vec x=backsolve(m.U,transpose_solve(m.U,b));
  for(size_t j=0;j<g.size();++j) out[m.pivot[j]]=m.scale[m.pivot[j]]*x[j];
  return out;
}
inline double precision_square(const LocalMetric& m,const Vec& x) {
  Vec perm(x.size());
  for(size_t j=0;j<x.size();++j) perm[j]=x[m.pivot[j]]/m.scale[m.pivot[j]];
  return cross_square(multiply(m.U,perm));
}
inline Vec drift(const LocalMetric& m,const Vec& score,double epsilon) {
  Vec ans=metric_times(m,score);
  for(double& v:ans) v*=0.5*epsilon*epsilon;
  return ans;
}
inline double log_q_ratio(const LocalMetric& m,const Vec& current,const Vec& proposed,
                          const Vec& forward_drift,const Vec& reverse_drift,double epsilon) {
  Vec forward(current.size()),reverse(current.size());
  for(size_t j=0;j<current.size();++j) {
    forward[j]=proposed[j]-current[j]-forward_drift[j];
    reverse[j]=current[j]-proposed[j]-reverse_drift[j];
  }
  return -0.5*(precision_square(m,reverse)-precision_square(m,forward))/(epsilon*epsilon);
}
inline Vec prior_gradient(const SamplerState& owner,const LocalMetric& m,const Vec& b) {
  Vec g(b.size(),0),fixed(b.begin(),b.begin()+owner.p);
  Vec gf=multiply(owner.fixed,fixed);
  for(int j=0;j<owner.p;++j) g[j]=-gf[j];
  for(int q=0;q<owner.p;++q) if(!m.positions[q].empty()) {
    Vec v=multiply(m.blocks[q],subset(b,m.positions[q]));
    Vec a=multiply(m.blocks[q],v,true);
    for(size_t j=0;j<a.size();++j) g[m.positions[q][j]]-=a[j]/m.g[q];
  }
  return g;
}
}
#endif

