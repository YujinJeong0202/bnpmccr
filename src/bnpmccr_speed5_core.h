#ifndef BNPMCCR_SPEED5_CORE_H
#define BNPMCCR_SPEED5_CORE_H
// Owned, read-only selected designs. No R API, random draws or numerical
// reparameterization. Returned shared_ptrs keep matrices alive across eviction.
#include <armadillo>
#include <map>
#include <deque>
#include <memory>
#include <vector>
#include <cstring>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <utility>
namespace bnpmccr_speed5 {
inline bool same_bits(const arma::mat& a,const arma::mat& b) {
  return a.n_rows==b.n_rows && a.n_cols==b.n_cols &&
    (a.n_elem==0 || std::memcmp(a.memptr(),b.memptr(),a.n_elem*sizeof(double))==0);
}
inline arma::mat select_copy(const arma::mat& x,const arma::uvec& idx) {
  if(x.n_rows==0 || idx.n_elem==0)return arma::mat(x.n_rows,idx.n_elem);
  return x.cols(idx);
}
struct SelectionKey {
  int source;
  arma::uword rows,columns;
  std::vector<arma::uword> indices;
  bool operator<(const SelectionKey& o) const {
    if(source!=o.source)return source<o.source;
    if(rows!=o.rows)return rows<o.rows;
    if(columns!=o.columns)return columns<o.columns;
    return indices<o.indices;
  }
};
struct MatrixStats {
  std::uint64_t hits=0,misses=0,stale=0,evictions=0,bypasses=0,verified=0;
  std::uint64_t compared_bytes=0,avoided_selected_bytes=0;
  std::size_t bytes=0;
};
class SelectedDesigns {
  struct Entry {std::shared_ptr<const arma::mat> value;std::size_t bytes;};
  std::map<SelectionKey,Entry> entries_;
  std::deque<SelectionKey> order_;
  std::size_t cap_,max_entries_;
  void erase(const SelectionKey& key) {
    auto it=entries_.find(key);if(it==entries_.end())return;
    stats.bytes-=it->second.bytes;entries_.erase(it);
    for(auto p=order_.begin();p!=order_.end();++p)if(!(key<*p)&&!(*p<key)){order_.erase(p);break;}
  }
 public:
  MatrixStats stats;
  explicit SelectedDesigns(std::size_t cap=16U*1024U*1024U,std::size_t max_entries=256):cap_(cap),max_entries_(max_entries){}
  std::size_t cap()const{return cap_;}
  std::size_t size()const{return entries_.size();}
  std::shared_ptr<const arma::mat> get(const arma::mat& x,const arma::uvec& idx,int source,bool verify=false,bool fixed_owned=false) {
    if(source<0||source>1)throw std::invalid_argument("SPEED5 design source must be 0 or 1.");
    for(arma::uword j=0;j<idx.n_elem;++j)if(idx[j]>=x.n_cols)throw std::out_of_range("SPEED5 selected column is out of range.");
    if(x.n_rows && idx.n_elem>std::numeric_limits<std::size_t>::max()/sizeof(double)/x.n_rows)
      throw std::overflow_error("SPEED5 selected matrix size overflow.");
    std::vector<arma::uword> columns;
    if(idx.n_elem)columns.assign(idx.begin(),idx.end());
    SelectionKey key{source+(fixed_owned?2:0),x.n_rows,x.n_cols,std::move(columns)};
    auto it=entries_.find(key);
    if(it!=entries_.end()) {
      bool equal=true;const auto& a=*it->second.value;
      for(arma::uword j=0;!fixed_owned && j<idx.n_elem;++j) {
        const auto nbytes=x.n_rows*sizeof(double);stats.compared_bytes+=nbytes;
        if(nbytes && std::memcmp(x.colptr(idx[j]),a.colptr(j),nbytes)!=0){equal=false;break;}
      }
      if(equal) {
        ++stats.hits;stats.avoided_selected_bytes+=a.n_elem*sizeof(double);
        if(verify){const arma::mat ref=select_copy(x,idx);if(!same_bits(a,ref))throw std::logic_error("SPEED5 selection verification failed.");++stats.verified;}
        return it->second.value;
      }
      ++stats.stale;erase(key);
    }
    ++stats.misses;
    // Same selection operation as the legacy OPT7 path; no weighted/full Gram.
    std::shared_ptr<const arma::mat> out=std::make_shared<arma::mat>(select_copy(x,idx));
    const std::size_t bytes=out->n_elem*sizeof(double);
    if(bytes>cap_ || max_entries_==0){++stats.bypasses;return out;}
    while(!order_.empty()&&(stats.bytes>cap_-bytes || entries_.size()>=max_entries_)){
      const auto first=order_.front();erase(first);++stats.evictions;
    }
    entries_.emplace(key,Entry{out,bytes});order_.push_back(key);stats.bytes+=bytes;
    return out;
  }
};
// Snapshots are private const matrices. Fast lookup is used only when the
// actual input is the owned object itself, or selected contents were checked.
// There is no inference that an arbitrary caller's matrix is immutable merely
// because its data pointer/address has not changed.
class OwnedDesigns {
  std::shared_ptr<const arma::mat> source_[2];
 public:
  SelectedDesigns cache;
  explicit OwnedDesigns(std::size_t cap=16U*1024U*1024U):cache(cap){}
  OwnedDesigns(const arma::mat& x,const arma::mat& w,std::size_t cap):cache(cap){
    if(x.n_rows!=w.n_rows)throw std::invalid_argument("SPEED5 design rows differ.");
    source_[0]=std::make_shared<arma::mat>(x);source_[1]=std::make_shared<arma::mat>(w);
  }
  bool has(int which)const{return which>=0&&which<2&&static_cast<bool>(source_[which]);}
  const arma::mat& source(int which)const{
    if(!has(which))throw std::invalid_argument("SPEED5 immutable design snapshot is missing.");
    return *source_[which];
  }
  std::size_t snapshot_bytes()const{
    return (has(0)?source_[0]->n_elem*sizeof(double):0)+(has(1)?source_[1]->n_elem*sizeof(double):0);
  }
  std::shared_ptr<const arma::mat> get(const arma::mat& x,const arma::uvec& idx,int which,bool verify=false){
    if(which<0||which>1)throw std::invalid_argument("SPEED5 design source must be 0 or 1.");
    for(arma::uword j=0;j<idx.n_elem;++j)if(idx[j]>=x.n_cols)throw std::out_of_range("SPEED5 selected column out of range.");
    if(has(which)){
      const arma::mat& owned=source(which);
      bool equal=&x==&owned;
      if(!equal && owned.n_rows==x.n_rows && owned.n_cols==x.n_cols){
        equal=true;
        for(arma::uword j=0;j<idx.n_elem;++j){
          const auto nb=x.n_rows*sizeof(double);cache.stats.compared_bytes+=nb;
          if(nb&&std::memcmp(x.colptr(idx[j]),owned.colptr(idx[j]),nb)!=0){equal=false;break;}
        }
      }
      if(equal)return cache.get(owned,idx,which,verify,true);
    }
    return cache.get(x,idx,which,verify,false);
  }
};
}
#endif
