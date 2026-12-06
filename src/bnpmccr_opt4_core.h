#ifndef BNPMCCR_OPT4_CORE_H
#define BNPMCCR_OPT4_CORE_H
// Deterministic allocation/reuse only. Standalone tests compile this same core.
#include <armadillo>
#include "bnpmccr_exact_cache.h"
#include <memory>
#include <map>
#include <deque>
#include <stdexcept>
namespace bnpmccr_opt4 {
enum Mode { OFF=0, VERIFY=1, FAST=2 };
inline const char* version() { return "deterministic_reuse_opt4_v1"; }
inline arma::mat legacy_pair(const arma::mat& a,const arma::mat& b) {
  arma::mat out(a.n_rows+b.n_rows,a.n_cols+b.n_cols,arma::fill::zeros);
  if(a.n_elem) out.submat(0,0,a.n_rows-1,a.n_cols-1)=a;
  if(b.n_elem) out.submat(a.n_rows,a.n_cols,out.n_rows-1,out.n_cols-1)=b;
  return out;
}
// The Gram callbacks/expressions are unchanged. Only block copies differ.
class PriorBlocks {
  const arma::mat& fixed_;
  Mode mode_;
  arma::mat full_,legacy_;
  arma::uword next_,dim_;
public:
  PriorBlocks(const arma::mat& fixed,arma::uword dimension,Mode mode)
      :fixed_(fixed),mode_(mode),next_(fixed.n_rows),dim_(dimension) {
    if(fixed.n_rows!=fixed.n_cols || dimension<fixed.n_rows)
      throw std::invalid_argument("OPT4 invalid prior block dimensions.");
    if(mode_!=OFF) {
      full_.zeros(dimension,dimension);
      if(fixed.n_elem) full_.submat(0,0,fixed.n_rows-1,fixed.n_cols-1)=fixed;
    }
  }
  void append(const arma::mat& block) {
    if(block.n_rows!=block.n_cols || block.n_rows>dim_-next_)
      throw std::invalid_argument("OPT4 prior block dimensions differ.");
    if(mode_!=OFF && block.n_elem)
      full_.submat(next_,next_,next_+block.n_rows-1,next_+block.n_cols-1)=block;
    if(mode_!=FAST)
      legacy_=legacy_.n_elem ? legacy_pair(legacy_,block) : block;
    next_+=block.n_rows;
  }
  arma::mat finish() {
    if(next_!=dim_) throw std::invalid_argument("OPT4 incomplete prior blocks.");
    if(mode_!=FAST) {
      arma::mat ref=legacy_pair(fixed_,legacy_);
      if(mode_==OFF) return ref;
      if(!bnpmccr_opt2::same_matrix(full_,ref))
        throw std::runtime_error("OPT4 VERIFY block-diagonal mismatch.");
    }
    return std::move(full_);
  }
};
// Owned by ONE immutable PSBP Basis. Only a full, ordered reached set is cached.
// Payload, including the key, is byte-bounded; no latent, g, or RNG is cached.
class Whitening {
  struct Entry { arma::mat value; std::size_t bytes; };
  std::map<std::vector<arma::uword>,Entry> data_;
  std::deque<std::vector<arma::uword> > fifo_;
  std::size_t bytes_=0,limit_,max_entries_;
public:
  bnpmccr_opt2::Counts counts;
  explicit Whitening(std::size_t limit=16*1024*1024,std::size_t entries=16)
    :limit_(limit),max_entries_(entries) {}
  template<class Compute> arma::mat get(const arma::uvec& idx,Compute compute,Mode mode) {
    if(mode==OFF) return compute();
    std::vector<arma::uword> key(idx.begin(),idx.end());
    auto it=data_.find(key);
    if(it!=data_.end()) {
      ++counts.hits;
      if(mode==VERIFY && !bnpmccr_opt2::same_matrix(it->second.value,compute()))
        throw std::runtime_error("OPT4 VERIFY PSBP whitening mismatch.");
      return it->second.value;
    }
    ++counts.misses;
    arma::mat value=compute(); // An exception cannot leave a partial cache entry.
    const std::size_t nb=value.n_elem*sizeof(double)+2*key.size()*sizeof(arma::uword);
    if(max_entries_ && nb<=limit_) {
      while(!fifo_.empty() && (data_.size()>=max_entries_ || bytes_>limit_-nb)) {
        auto old=data_.find(fifo_.front());bytes_-=old->second.bytes;
        data_.erase(old);fifo_.pop_front();++counts.evictions;
      }
      data_.emplace(key,Entry{value,nb});fifo_.push_back(std::move(key));bytes_+=nb;
    }
    return value;
  }
  std::size_t bytes() const {return bytes_;}
  std::size_t entries() const {return data_.size();}
};
inline bool all_ordered_rows(const arma::uvec& rows,arma::uword n) {
  if(rows.n_elem!=n) return false;
  for(arma::uword i=0;i<n;++i) if(rows[i]!=i) return false;
  return true;
}
} // namespace bnpmccr_opt4
#endif
