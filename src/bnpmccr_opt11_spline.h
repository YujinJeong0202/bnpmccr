#ifndef BNPMCCR_OPT11_SPLINE_H
#define BNPMCCR_OPT11_SPLINE_H
// Pure linear algebra: no R API, RNG, process-global cache or changed basis prior.
#include <armadillo>
#include <vector>
#include <stdexcept>
#include <cmath>
#include <limits>
#include <cstring>
namespace bnpmccr_opt11 {
// B is the full local cubic B-spline design. A maps it to [1, centred original
// natural-cubic columns]. X holds the original predictor blocks. The original
// columns, centring and indicators are NOT changed. This object OWNS its inputs.
class SplineDesign {
  arma::mat B_,A_,X_,W_;
  std::vector<std::vector<arma::uword>> index_;
  std::vector<std::vector<double>> feature_;
public:
  arma::uword n,q,p,basis,dimension;
  double reconstruction_error=0;
  SplineDesign(const arma::mat& B,const arma::mat& A,const arma::mat& X,const arma::mat& W)
    :B_(B),A_(A),X_(X),W_(W),n(B.n_rows),q(B.n_cols),p(X.n_cols),basis(A.n_cols),dimension(W.n_cols) {
    if(!n || q<4 || basis<2 || !p || q>256 || p>16 || p*q>512 || dimension!=p*basis ||
       A.n_rows!=q || X.n_rows!=n || W.n_rows!=n || !B.is_finite() || !A.is_finite() ||
       !X.is_finite() || !W.is_finite()) throw std::invalid_argument("OPT11 invalid spline representation dimensions.");
    if(n>64U*1024U*1024U/sizeof(double)/(q+p+dimension))
      throw std::invalid_argument("OPT11 spline representation exceeds its 64 MiB input budget.");
    const arma::mat reconstructed=B*A;
    for(arma::uword c=0;c<dimension;++c) {
      const arma::uword block=c<p?c:(c-p)/(basis-1),local=c<p?0:1+(c-p)%(basis-1);
      const arma::vec value=reconstructed.col(local)%X.col(block);
      reconstruction_error=std::max(reconstruction_error,arma::abs(value-W.col(c)).max()/(1+arma::abs(W.col(c)).max()));
    }
    if(reconstruction_error>5e-12)throw std::runtime_error("OPT11 spline map does not reconstruct the original design.");
    index_.resize(n);feature_.resize(n);
    for(arma::uword i=0;i<n;++i) {
      std::vector<arma::uword> active;
      for(arma::uword j=0;j<q;++j)if(B(i,j)!=0)active.push_back(j);
      if(active.empty() || active.size()>4 || arma::any(B.row(i)<0) || std::abs(arma::accu(B.row(i))-1)>5e-12)
        throw std::runtime_error("OPT11 requires a nonnegative local cubic B-spline partition of unity.");
      for(arma::uword b=0;b<p;++b)for(auto j:active) {
        index_[i].push_back(b*q+j);feature_[i].push_back(X(i,b)*B(i,j));
      }
    }
  }
  const arma::mat& original()const{return W_;}
  bool matches(const arma::mat& W)const {
    return W.n_rows==n && W.n_cols==dimension &&
      (!W.n_elem || std::memcmp(W.memptr(),W_.memptr(),sizeof(double)*W.n_elem)==0);
  }
  // The accumulation is local and long double. No selected n-by-d matrices.
  arma::mat gram(const arma::vec& weights,double scale)const {
    if(weights.n_elem!=n || !weights.is_finite() || arma::any(weights<0) || !std::isfinite(scale) || scale<0)
      throw std::invalid_argument("OPT11 invalid spline Gram weights/scale.");
    const arma::uword d=p*q;
    std::vector<long double> sums(d*d,0.L);
    for(arma::uword i=0;i<n;++i) {
      const auto& id=index_[i];const auto& val=feature_[i];const long double w=weights[i];
      for(arma::uword b=0;b<id.size();++b)for(arma::uword a=0;a<=b;++a)
        sums[id[b]*d+id[a]]+=w*static_cast<long double>(val[a])*val[b];
    }
    arma::mat H(d,d,arma::fill::zeros);
    for(arma::uword b=0;b<d;++b)for(arma::uword a=0;a<=b;++a)H(a,b)=H(b,a)=static_cast<double>(sums[b*d+a]);
    arma::mat T(d,dimension,arma::fill::zeros);
    for(arma::uword c=0;c<dimension;++c) {
      const arma::uword b=c<p?c:(c-p)/(basis-1),l=c<p?0:1+(c-p)%(basis-1);
      T.col(c).rows(b*q,(b+1)*q-1)=A_.col(l);
    }
    // This is a compact p*q transform, not the n-row dense full Gram rejected
    // in OPT6. Candidate factor conditioning is still checked by the caller.
    arma::mat out=scale*(T.t()*(H*T));
    if(!out.is_finite())throw std::runtime_error("OPT11 spline Gram overflow.");
    return out;
  }
};
}
#endif
