#ifndef BNPMCCR_OPT9_CORE_H
#define BNPMCCR_OPT9_CORE_H
// Deterministic storage only. Exact input snapshots, bounded memory, no RNG.
#include "bnpmccr_exact_cache.h"
#include <memory>
#include <algorithm>
namespace bnpmccr_opt9 {
class CurrentBounds {
  struct Entry {
    int slot,kind; std::uint64_t parameter;
    std::vector<double> y,eta; arma::mat value;
    std::size_t bytes() const {return (y.size()+eta.size()+value.n_elem)*sizeof(double);}
  };
  std::vector<Entry> entries_;
  std::size_t bytes_=0,cap_,slots_;
public:
  std::uint64_t hits=0,misses=0,stores=0,declined=0;
  explicit CurrentBounds(std::size_t cap=8U*1024U*1024U,std::size_t slots=64):cap_(cap),slots_(slots) {}
  const arma::mat* find(int kind,double parameter,const double* y,const double* eta,std::size_t n) {
    for(const auto& e:entries_) {
      if(e.kind==kind && e.parameter==bnpmccr_opt2::bits(parameter) && e.y.size()==n &&
         bnpmccr_opt2::same_bytes(e.eta.data(),eta,n) && bnpmccr_opt2::same_bytes(e.y.data(),y,n)) {
        ++hits;return &e.value;
      }
    }
    ++misses;return nullptr;
  }
  bool store(int slot,int kind,double parameter,const double* y,const double* eta,
             std::size_t n,const arma::mat& value) {
    if(slot<0 || value.n_rows!=n || value.n_cols!=2)
      throw std::invalid_argument("OPT9 current bounds dimensions/slot invalid.");
    // Four n-vectors: y, eta and two bounds. Check before multiplication.
    if(n>cap_/sizeof(double)/4) {++declined;return false;}
    auto it=std::find_if(entries_.begin(),entries_.end(),[&](const Entry& e){return e.slot==slot;});
    const std::size_t old=it==entries_.end()?0:it->bytes(),size=4*n*sizeof(double);
    if((it==entries_.end() && entries_.size()>=slots_) || size>cap_-(bytes_-old)) {
      ++declined;return false;
    }
    Entry next;next.slot=slot;next.kind=kind;next.parameter=bnpmccr_opt2::bits(parameter);
    if(n){next.y.assign(y,y+n);next.eta.assign(eta,eta+n);}next.value=value;
    if(it==entries_.end()) entries_.push_back(std::move(next));else *it=std::move(next);
    bytes_=bytes_-old+size;++stores;return true;
  }
  std::size_t bytes()const{return bytes_;}
  std::size_t entries()const{return entries_.size();}
};
// An explicit native-owned immutable prior design. Callers opting into this
// handle select it as the source of prior crossproducts; it is NOT an R-address
// shortcut. The public NULL-handle path still binds/compares the supplied W.
struct FrozenPriorDesign {
  const arma::mat value;
  const arma::uword stride;
  FrozenPriorDesign(const arma::mat& W,arma::uword s):value(W),stride(s) {
    if(!s || !W.n_cols || W.n_cols%s || !W.is_finite())
      throw std::invalid_argument("OPT9 invalid immutable prior design.");
  }
};
using DesignOwner=std::shared_ptr<const FrozenPriorDesign>;
inline bool equal_double(double a,double b){return bnpmccr_opt2::bits(a)==bnpmccr_opt2::bits(b);}
// Inputs and current values have already been validated/evaluated. Reuse only
// exactly equal pairs of bounds; means/sds are the same vectors for both sides.
template<class Evaluate,class Interrupt>
arma::mat common_interval_rows(const arma::vec& lc,const arma::vec& uc,
    const arma::vec& lp,const arma::vec& up,const arma::vec& means,const arma::vec& sds,
    const arma::vec& current,Evaluate evaluate,Interrupt interrupt,std::uint64_t& reused) {
  const arma::uword n=lc.n_elem;
  if(uc.n_elem!=n || lp.n_elem!=n || up.n_elem!=n || means.n_elem!=n || sds.n_elem!=n || current.n_elem!=n)
    throw std::invalid_argument("OPT9 paired interval vector dimensions differ.");
  arma::mat out(n,1);reused=0;
  for(arma::uword i=0;i<n;++i) {
    if(equal_double(lc[i],lp[i]) && equal_double(uc[i],up[i])) {out[i]=current[i];++reused;}
    else out[i]=evaluate(lp[i],up[i],means[i],sds[i]);
    if((i&1023U)==0)interrupt();
  }
  return out;
}
}
#endif
