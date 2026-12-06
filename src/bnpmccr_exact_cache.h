#ifndef BNPMCCR_EXACT_CACHE_H
#define BNPMCCR_EXACT_CACHE_H

// OPT2: deterministic memoization only. Each value is first evaluated with the
// original expression. No full-Gram substitution, approximate keys or RNG.
#include <armadillo>
#include <cstdint>
#include <cstring>
#include <deque>
#include <map>
#include <vector>
#include <utility>
#include <stdexcept>
#include <limits>

namespace bnpmccr_opt2 {
inline std::uint64_t bits(double x) {
  std::uint64_t out;
  static_assert(sizeof(out) == sizeof(x), "OPT2 requires 64-bit doubles.");
  std::memcpy(&out, &x, sizeof(out));
  return out;
}
inline bool same_bytes(const double* a, const double* b, std::size_t n) {
  return n == 0 || std::memcmp(a,b,n*sizeof(double)) == 0;
}
inline bool same_matrix(const arma::mat& a, const arma::mat& b) {
  return a.n_rows==b.n_rows && a.n_cols==b.n_cols && same_bytes(a.memptr(),b.memptr(),a.n_elem);
}
struct Counts {
  std::uint64_t hits=0, misses=0, evictions=0, resets=0;
};
struct GramKey {
  std::vector<arma::uword> index;
  std::uint64_t alpha;
  bool operator<(const GramKey& rhs) const {
    if (index != rhs.index) return index < rhs.index;
    return alpha < rhs.alpha;
  }
};
// Stores the SCALED expression, not a raw Gram followed by new scaling. This
// retains Armadillo/BLAS's original alpha handling, including rounding.
class ScaledGram {
  arma::mat design_;
  bool bound_=false;
  std::map<GramKey,arma::mat> data_;
  std::deque<GramKey> fifo_;
  std::size_t bytes_=0;
  const std::size_t limit_, byte_limit_;
public:
  Counts counts;
  explicit ScaledGram(std::size_t limit=1024, std::size_t bytes=64*1024*1024)
    :limit_(limit),byte_limit_(bytes) {}
  void bind(const arma::mat& W) {
    if (!bound_ || !same_matrix(design_,W)) {
      design_=W; bound_=true; data_.clear(); fifo_.clear(); bytes_=0; ++counts.resets;
    }
  }
  arma::mat get(const arma::uvec& idx, double alpha) {
    if (!bound_) throw std::logic_error("OPT2 Gram cache has no bound design.");
    GramKey key{std::vector<arma::uword>(idx.begin(),idx.end()),bits(alpha)};
    auto it=data_.find(key);
    if (it!=data_.end()) {++counts.hits; return it->second;}
    ++counts.misses;
    arma::mat selected=design_.cols(idx);
    arma::mat value=alpha*(selected.t()*selected);
    const std::size_t nbytes=value.n_elem*sizeof(double);
    if (limit_ && nbytes<=byte_limit_) {
      while (!fifo_.empty() && (data_.size()>=limit_ || bytes_+nbytes>byte_limit_)) {
        auto old=data_.find(fifo_.front()); bytes_-=old->second.n_elem*sizeof(double);
        data_.erase(old); fifo_.pop_front(); ++counts.evictions;
      }
      data_.emplace(key,value); fifo_.push_back(std::move(key)); bytes_+=nbytes;
    }
    return value;
  }
  std::size_t entries() const {return data_.size();}
  std::size_t bytes() const {return bytes_;}
};
struct Span {const double* data; std::size_t size;};
inline Span span(const arma::vec& x) {return Span{x.memptr(),x.n_elem};}
// Exact snapshots, including +/-0 and infinities. Inputs with an error are
// never inserted: the original callback must finish before insertion.
// OPT5: a constant-size exact rejection key avoids scanning large, unchanged
// observation vectors for entries whose predictors already differ. This is
// only a rejection filter: every potential hit still compares ALL input bytes.
// Fingerprint collisions, including unsampled changes, cannot produce a hit.
inline std::uint64_t sequence_reject_key(const std::vector<Span>& inputs) {
  std::uint64_t key=14695981039346656037ULL;
  auto mix=[&](std::uint64_t x) {key=(key^x)*1099511628211ULL;};
  mix(static_cast<std::uint64_t>(inputs.size()));
  for (const auto& x:inputs) {
    mix(static_cast<std::uint64_t>(x.size));
    if (x.size) {
      mix(bits(x.data[0]));
      mix(bits(x.data[x.size/2]));
      mix(bits(x.data[x.size-1]));
    }
  }
  return key;
}
inline const char* search_copy_revision() {return "search_copy_opt5_v1";}
class Sequences {
  struct Entry {
    int kind;
    std::uint64_t parameter;
    std::uint64_t reject_key;
    std::vector<std::vector<double> > input;
    arma::mat value;
    std::size_t bytes;
  };
  std::deque<Entry> data_;
  std::size_t bytes_=0;
  const std::size_t limit_, byte_limit_;
public:
  Counts counts;
  explicit Sequences(std::size_t limit=24,std::size_t bytes=16*1024*1024)
    :limit_(limit),byte_limit_(bytes) {}
  // Read-only lookahead for batching two misses; it must not change FIFO order
  // or hit/miss counters before the two ordinary get() calls commit results.
  bool contains(int kind,double parameter,const std::vector<Span>& inputs) const {
    const auto parameter_bits=bits(parameter),reject_key=sequence_reject_key(inputs);
    for(auto it=data_.rbegin();it!=data_.rend();++it) {
      if(it->kind!=kind || it->parameter!=parameter_bits ||
         it->reject_key!=reject_key || it->input.size()!=inputs.size())continue;
      bool match=true;
      for(size_t j=0;j<inputs.size();++j)
        if(it->input[j].size()!=inputs[j].size ||
           !same_bytes(it->input[j].data(),inputs[j].data,inputs[j].size)){match=false;break;}
      if(match)return true;
    }
    return false;
  }
  template<class Compute> arma::mat get(int kind,double parameter,
                                        const std::vector<Span>& inputs,Compute compute) {
    const std::uint64_t parameter_bits=bits(parameter);
    const std::uint64_t reject_key=sequence_reject_key(inputs);
    // Search newest-first without moving entries: FIFO eviction stays identical.
    // Tail and interval callbacks are deterministic; identical keys have exactly
    // one resident entry because insertion follows a full exact-key search.
    for (auto it=data_.rbegin();it!=data_.rend();++it) {
      const Entry& e=*it;
      if (e.kind!=kind || e.parameter!=parameter_bits ||
          e.input.size()!=inputs.size() || e.reject_key!=reject_key) continue;
      bool match=true;
      for (std::size_t j=0;j<inputs.size();++j)
        if (e.input[j].size()!=inputs[j].size ||
            !same_bytes(e.input[j].data(),inputs[j].data,inputs[j].size)) {match=false;break;}
      if (match) {++counts.hits;return e.value;}
    }
    ++counts.misses;
    arma::mat value=compute();
    std::size_t nbytes=value.n_elem*sizeof(double);
    for (const auto& x:inputs) nbytes+=x.size*sizeof(double);
    if (limit_ && nbytes<=byte_limit_) {
      while (!data_.empty() && (data_.size()>=limit_ || bytes_+nbytes>byte_limit_)) {
        bytes_-=data_.front().bytes;data_.pop_front();++counts.evictions;
      }
      Entry e; e.kind=kind;e.parameter=parameter_bits;
      e.reject_key=sequence_reject_key(inputs);
      e.value=value;e.bytes=nbytes;
      for (const auto& x:inputs) {
        e.input.emplace_back();
        if (x.size) e.input.back().assign(x.data,x.data+x.size);
      }
      data_.push_back(std::move(e));bytes_+=nbytes;
    }
    return value;
  }
  std::size_t entries() const {return data_.size();}
  std::size_t bytes() const {return bytes_;}
};
// Cache exact selected-basis QR factors, NOT a different factorization.
class Factors {
  std::map<std::vector<arma::uword>,arma::mat> data_;
  std::deque<std::vector<arma::uword> > fifo_;
  std::size_t bytes_=0;
  const std::size_t limit_=512, byte_limit_=32*1024*1024;
public:
  Counts counts;
  template<class Compute> arma::mat get(const arma::uvec& idx,Compute compute) {
    std::vector<arma::uword> key(idx.begin(),idx.end());
    auto it=data_.find(key);
    if (it!=data_.end()) {++counts.hits;return it->second;}
    ++counts.misses;arma::mat value=compute();
    const std::size_t nbytes=value.n_elem*sizeof(double);
    if (nbytes<=byte_limit_) {
      while (!fifo_.empty() && (data_.size()>=limit_ || bytes_+nbytes>byte_limit_)) {
        auto old=data_.find(fifo_.front());bytes_-=old->second.n_elem*sizeof(double);
        data_.erase(old);fifo_.pop_front();++counts.evictions;
      }
      data_.emplace(key,value);fifo_.push_back(std::move(key));bytes_+=nbytes;
    }
    return value;
  }
};
} // namespace bnpmccr_opt2
#endif
