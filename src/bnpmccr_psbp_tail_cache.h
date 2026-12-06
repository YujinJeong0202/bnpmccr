#ifndef BNPMCCR_PSBP_TAIL_CACHE_H
#define BNPMCCR_PSBP_TAIL_CACHE_H
#include <array>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <vector>

namespace bnpmccr_psbp_tails {
// Scoped to one native PSBP step. Two exact states per active stick allow a
// rejected proposal to reuse the current state without retaining MCMC history.
// All calculations, including cumulative stick sums, keep their old order.
class Cache {
public:
  struct Entry {
    bool ready=false;
    double alpha=0;
    std::vector<double> eta,lower,upper;
  };
private:
  struct Column {std::array<Entry,2> state;unsigned recent=0;};
  std::vector<Column> columns_;
  std::size_t rows_=0;
public:
  std::uint64_t hits=0,misses=0;
  explicit Cache(std::size_t n,std::size_t H,
                 std::size_t byte_limit=8u*1024u*1024u) {
    // Six n-vectors plus entry metadata per stick. Check before multiplying.
    if(n && H>1 && byte_limit>=sizeof(Column) &&
       n<=(byte_limit-sizeof(Column))/sizeof(double)/6) {
      const std::size_t bytes=6*n*sizeof(double)+sizeof(Column);
      if(H-1<=byte_limit/bytes) {rows_=n;columns_.resize(H-1);}
    }
  }
  template<class NormalPair>
  const Entry* get(std::size_t h,double alpha,const double* eta,std::size_t n,
                   NormalPair pair) {
    if(n!=rows_ || h>=columns_.size())return nullptr;
    auto& column=columns_[h];
    for(unsigned k=0;k<2;++k) {
      const unsigned slot=column.recent^k;
      const auto& e=column.state[slot];
      if(e.ready && std::memcmp(&e.alpha,&alpha,sizeof(double))==0 &&
         std::memcmp(e.eta.data(),eta,n*sizeof(double))==0) {
        column.recent=slot;++hits;return &e;
      }
    }
    auto& e=column.state[column.recent^1u];
    e.ready=false;e.alpha=alpha;e.eta.assign(eta,eta+n);
    e.lower.resize(n);e.upper.resize(n);
    for(std::size_t i=0;i<n;++i)pair(eta[i]+alpha,e.lower[i],e.upper[i]);
    // A failed tail evaluation never leaves a reusable partial entry.
    e.ready=true;column.recent^=1u;++misses;return &e;
  }
  // Membership may reuse a completed order-move column, but does not populate
  // the cache or extend its lifetime when the final predictor is different.
  const Entry* find(std::size_t h,double alpha,const double* eta,std::size_t n) {
    if(n!=rows_ || h>=columns_.size())return nullptr;
    auto& column=columns_[h];
    for(unsigned k=0;k<2;++k) {
      const unsigned slot=column.recent^k;const auto& e=column.state[slot];
      if(e.ready && std::memcmp(&e.alpha,&alpha,sizeof(double))==0 &&
         std::memcmp(e.eta.data(),eta,n*sizeof(double))==0) {
        ++hits;column.recent=slot;return &e;
      }
    }
    return nullptr;
  }
};
}
#endif
