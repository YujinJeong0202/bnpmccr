#ifndef BNPMCCR_OPT8_PRIOR_H
#define BNPMCCR_OPT8_PRIOR_H
// Fixed DESIGN prior crossproducts. Never cache a g-scaled value or a weighted
// likelihood Gram here. The full design snapshot is compared at every bind.
#include <algorithm>
#include <cmath>
#include <utility>
#include <armadillo>
#include <cstring>
#include <cstdint>
#include <vector>
#include <stdexcept>
namespace bnpmccr_opt8 {
class FixedPriorGram {
  arma::mat design_;
  std::vector<arma::mat> blocks_;
  arma::uword stride_=0;
  std::size_t bytes_=0,cap_;
public:
  std::uint64_t resets=0,builds=0,hits=0,declined=0;
  explicit FixedPriorGram(std::size_t cap=64U*1024U*1024U):cap_(cap) {}
  void bind(const arma::mat& W,arma::uword stride) {
    if(!stride || !W.n_cols || W.n_cols%stride)
      throw std::invalid_argument("OPT8 invalid fixed-prior block design.");
    if(stride_==stride && design_.n_rows==W.n_rows && design_.n_cols==W.n_cols &&
       (W.n_elem==0 || std::memcmp(W.memptr(),design_.memptr(),W.n_elem*sizeof(double))==0)) return;
    if(!W.is_finite()) throw std::invalid_argument("OPT8 nonfinite fixed-prior design.");
    design_=W;stride_=stride;blocks_.clear();blocks_.resize(W.n_cols/stride);
    bytes_=0;++resets;
  }
  bool get(const arma::uvec& index,double alpha,arma::mat& answer) {
    if(!stride_) throw std::logic_error("OPT8 prior design is not bound.");
    if(!std::isfinite(alpha) || alpha<=0 || !index.n_elem || index.max()>=design_.n_cols)
      throw std::invalid_argument("OPT8 invalid prior selection or scale.");
    const arma::uword b=index[0]/stride_;
    for(arma::uword j:index) if(j/stride_!=b) {++declined;return false;}
    if(blocks_[b].n_elem==0) {
      // Guard multiplications before allocating. Oversized blocks use the old
      // selected-matrix expression rather than allocating an unbounded Gram.
      if(stride_>cap_/sizeof(double)/stride_ ||
         static_cast<std::size_t>(stride_)*stride_*sizeof(double)>cap_-bytes_) {
        ++declined;return false;
      }
      const arma::mat X=design_.cols(b*stride_,(b+1)*stride_-1);
      arma::mat value=X.t()*X;
      if(!value.is_finite()) throw std::runtime_error("OPT8 fixed prior Gram overflow.");
      blocks_[b]=std::move(value);bytes_+=blocks_[b].n_elem*sizeof(double);++builds;
    } else ++hits;
    const arma::uvec local=index-b*stride_;
    answer=alpha*blocks_[b].submat(local,local);
    return true;
  }
  std::size_t bytes() const {return bytes_;}
  std::size_t entries() const {
    std::size_t result=0;for(const auto& b:blocks_) result+=(b.n_elem>0);return result;
  }
};
inline bool prior_close(const arma::mat& a,const arma::mat& b) {
  if(a.n_rows!=b.n_rows || a.n_cols!=b.n_cols || !a.is_finite() || !b.is_finite()) return false;
  for(arma::uword i=0;i<a.n_elem;++i)
    if(std::abs(a[i]-b[i])>2e-10*(1+std::max(std::abs(a[i]),std::abs(b[i])))) return false;
  return true;
}
}
#endif
