#ifndef BNPMCCR_CORRELATION_CACHE_H
#define BNPMCCR_CORRELATION_CACHE_H
#include <RcppArmadillo.h>
#include "bnpmccr_tail_math.h"
#include <algorithm>
#include <cstdint>
#include <cstring>
#include <deque>
#include <map>
#include <memory>
#include <vector>

// OPT3-D. Owned, exact-value caches, local to ONE fit. Neither matrix addresses
// nor component labels alone identify a cached matrix. No latent/membership or
// RNG result is cached. Supplied invRCurr and C4's inv_sympd(R) stay SEPARATE.
namespace bnpmccr_opt3d {
enum Mode { OFF=0, VERIFY=1, FAST=2 };
inline const char* version() { return "corrected_correlation_prep_opt3d_v1"; }
inline Mode mode_from_R() {
  return FAST;
}
inline bool bits_equal(const double* a,const double* b,std::size_t n) {
  return n==0 || std::memcmp(a,b,n*sizeof(double))==0;
}
inline bool same_matrix(const arma::mat& a,const double* b,
                        std::size_t nr,std::size_t nc) {
  return a.n_rows==nr && a.n_cols==nc && bits_equal(a.memptr(),b,nr*nc);
}
inline void compare_vectors(const Rcpp::NumericVector& a,
                            const Rcpp::NumericVector& b,const char* where) {
  if (a.size()!=b.size() || !bits_equal(a.begin(),b.begin(),a.size()))
    Rcpp::stop("OPT3-D VERIFY mismatch in %s; leave D off and retain this input.",where);
}
struct Counters {
  std::uint64_t covariance_hits=0,covariance_builds=0,conditional_row_builds=0;
  std::uint64_t supplied_hits=0,supplied_copies=0,supplied_row_builds=0;
  std::uint64_t changed_covariances=0,changed_supplied=0;
  std::uint64_t verification_calls=0;
};
// A bounded FIFO keyed by component slot, with a full matrix snapshot compared
// before every hit. Shared ownership only prevents invalidation of a local
// reference while another entry is evicted; no entry aliases R data.
template<class Entry> class Store {
  std::map<std::size_t,std::shared_ptr<Entry> > data;
  std::deque<std::size_t> order;
  std::size_t bytes_=0;
 public:
  static const std::size_t max_entries=256;
  static const std::size_t max_bytes=8U*1024U*1024U;
  std::uint64_t evictions=0;
  std::shared_ptr<Entry> find(std::size_t slot) const {
    const auto it=data.find(slot);
    return it==data.end()?std::shared_ptr<Entry>():it->second;
  }
  void put(std::size_t slot,const std::shared_ptr<Entry>& p) {
    const std::size_t n=p->payload();
    auto old=data.find(slot);
    if (old!=data.end()) {
      bytes_-=old->second->payload(); data.erase(old);
      for (auto it=order.begin();it!=order.end();++it)
        if (*it==slot) {order.erase(it);break;}
    }
    if (n>max_bytes) return;
    while (!order.empty() && (data.size()>=max_entries || bytes_>max_bytes-n)) {
      const std::size_t key=order.front();order.pop_front();
      auto it=data.find(key);
      if (it!=data.end()) {bytes_-=it->second->payload();data.erase(it);++evictions;}
    }
    data[slot]=p;order.push_back(slot);bytes_+=n;
  }
  std::size_t size() const {return data.size();}
  std::size_t bytes() const {return bytes_;}
};
struct CovarianceEntry {
  arma::mat snapshot,precision,coefficients;
  arma::vec sds;
  std::vector<unsigned char> ready;
  explicit CovarianceEntry(const arma::mat& raw):snapshot(raw) {
    using namespace bnpmccr_c4;
    require(raw.n_rows==raw.n_cols && raw.is_finite(),
            "correlation matrix dimension/nonfinite error.");
    require(arma::abs(raw-raw.t()).max()<=1e-10 &&
            arma::abs(raw.diag()-1).max()<=1e-10,
            "matrix must be symmetric with unit diagonal.");
    arma::mat R=raw;
    R=0.5*(R+R.t());
    require(arma::inv_sympd(precision,R),"correlation matrix is not positive definite.");
    coefficients.set_size(raw.n_rows,raw.n_cols);
    sds.set_size(raw.n_rows);ready.assign(raw.n_rows,0);
  }
  std::size_t payload() const {
    return sizeof(double)*(snapshot.n_elem+precision.n_elem+coefficients.n_elem+sds.n_elem)+ready.size();
  }
  void prepare(int k,Counters& c) {
    using namespace bnpmccr_c4;
    if (ready[k]) return;
    const double diagonal=precision(k,k);
    require(std::isfinite(diagonal)&&diagonal>0,
            "conditional precision is not positive and finite.");
    // Same expression and same matrix inversion as the original C4 helper.
    arma::rowvec row=-precision.row(k)/diagonal;
    row(k)=0;
    const double sd=1.0/std::sqrt(diagonal);
    require(std::isfinite(sd)&&sd>0,
            "conditional standard deviation is not positive and finite.");
    coefficients.row(k)=row;sds[k]=sd;ready[k]=1;++c.conditional_row_builds;
  }
};
struct SuppliedEntry {
  arma::mat snapshot,rows;
  std::vector<unsigned char> ready;
  SuppliedEntry(const double* p,std::size_t nr,std::size_t nc) {
    snapshot.set_size(nr,nc);
    if (nr>0 && nc>0) std::copy(p,p+nr*nc,snapshot.memptr());
    rows.set_size(nr,nc);ready.assign(nr,0);
  }
  std::size_t payload() const {
    return sizeof(double)*(snapshot.n_elem+rows.n_elem)+ready.size();
  }
  void prepare(int k,Counters& c) {
    if (ready[k]) return;
    rows.row(k)=snapshot.row(k);ready[k]=1;++c.supplied_row_builds;
  }
};
struct Workspace {
  Store<CovarianceEntry> covariance;
  Store<SuppliedEntry> supplied;
  Counters counters;
  std::shared_ptr<CovarianceEntry> covariance_at(std::size_t h,const arma::mat& R,int k) {
    auto p=covariance.find(h);
    const bool same=p && same_matrix(p->snapshot,R.memptr(),R.n_rows,R.n_cols);
    if (same) {++counters.covariance_hits;p->prepare(k,counters);return p;}
    // Build and validate completely before committing a changed entry.
    auto next=std::make_shared<CovarianceEntry>(R);
    next->prepare(k,counters);
    if (p) ++counters.changed_covariances;
    ++counters.covariance_builds;covariance.put(h,next);return next;
  }
  std::shared_ptr<SuppliedEntry> supplied_at(std::size_t h,const Rcpp::NumericMatrix& R,int k) {
    auto p=supplied.find(h);
    const bool same=p && same_matrix(p->snapshot,R.begin(),R.nrow(),R.ncol());
    if (same) {++counters.supplied_hits;p->prepare(k,counters);return p;}
    auto next=std::make_shared<SuppliedEntry>(R.begin(),R.nrow(),R.ncol());
    next->prepare(k,counters);
    if (p) ++counters.changed_supplied;
    ++counters.supplied_copies;supplied.put(h,next);return next;
  }
};
inline Workspace* workspace(SEXP token) {
  if (Rf_isNull(token)) return nullptr;
#ifndef BNPMCCR_OPT3D_STANDALONE
  if (TYPEOF(token)!=EXTPTRSXP ||
      R_ExternalPtrTag(token)!=Rf_install("bnpmccr_correlation_workspace_opt3d_v1") ||
      R_ExternalPtrAddr(token)==nullptr)
    Rcpp::stop("Invalid/expired OPT3-D workspace; create a new cache in this R session.");
#endif
  Rcpp::XPtr<Workspace> ptr(token);return ptr.get();
}
// Converts/wraps each USED inverse matrix once per call instead of once per
// observation (and kk). Current membership is traversed afresh on every call.
// Supplied matrices are never recomputed, symmetrized, or substituted with C4
// covariance-derived precisions; this preserves their exact numeric entries.
inline std::vector<arma::rowvec> supplied_rows(const Rcpp::List& matrices,
  const Rcpp::IntegerVector& labels,int k,int minimum_columns,Workspace* cache) {
  const std::size_t H=matrices.size();
  std::vector<arma::rowvec> ans(H);
  std::vector<unsigned char> seen(H,0);
  for (R_xlen_t i=0;i<labels.size();++i) {
    const int label=labels[i];
    if (label<1 || static_cast<std::size_t>(label)>H)
      Rcpp::stop("OPT3-D precision component label is out of range.");
    const std::size_t h=label-1;
    if (seen[h]) continue;
    Rcpp::NumericMatrix R=matrices[h];
    if (k<0 || k>=R.nrow() || R.ncol()<minimum_columns)
      Rcpp::stop("OPT3-D supplied precision has an invalid margin/dimension.");
    if (cache) {
      auto entry=cache->supplied_at(h,R,k);
      ans[h]=entry->rows.row(k);
    } else {
      ans[h].set_size(R.ncol());
      for (int j=0;j<R.ncol();++j) ans[h][j]=R(k,j);
    }
    seen[h]=1;
  }
  return ans;
}
} // namespace bnpmccr_opt3d
#endif
