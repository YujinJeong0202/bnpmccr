#ifndef BNPMCCR_SPEED3_CORE_H
#define BNPMCCR_SPEED3_CORE_H
// Fit-owned, exact intermediate reuse. No R objects/pointers retained, no RNG.
#include <vector>
#include <cstdint>
#include <cstring>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>
namespace bnpmccr_speed3 {
inline bool same_bytes(const double* a,const double* b,std::size_t n) {
  return n==0 || (a && b && std::memcmp(a,b,n*sizeof(double))==0);
}
inline std::uint64_t bits(double x) {static_assert(sizeof(double)==sizeof(std::uint64_t),"SPEED3 needs 64-bit double.");std::uint64_t v;std::memcpy(&v,&x,sizeof(v));return v;}
// Exactly one successful Gamma preprocessing batch. A hit needs ALL input bytes.
// This is distinct from the existing output cache and log(y) cache.
class GammaScaled {
  std::vector<double> y_,eta_,scaled_;
  double shape_=0.; int kind_=0; bool ready_=false;
  const std::size_t max_bytes_;
public:
  std::uint64_t hits=0,misses=0,stores=0,rows_reused=0;
  explicit GammaScaled(std::size_t bytes=8U*1024U*1024U):max_bytes_(bytes) {}
  bool can_store(std::size_t n) const {return n>0 && n<=max_bytes_/(3*sizeof(double));}
  const std::vector<double>* find(int kind,double shape,const double* y,const double* eta,std::size_t n) {
    if(ready_ && kind==kind_ && bits(shape)==bits(shape_) && n==y_.size() &&
       same_bytes(eta,eta_.data(),n) && same_bytes(y,y_.data(),n)) {
      ++hits;rows_reused+=n;return &scaled_;
    }
    ++misses;return nullptr;
  }
  bool store(int kind,double shape,const double* y,const double* eta,std::size_t n,
             std::vector<double> scaled) {
    if(!can_store(n)) return false;
    if(!y||!eta||scaled.size()!=n||!std::isfinite(shape)||shape<=0)
      throw std::invalid_argument("SPEED3 invalid Gamma preprocessing cache input.");
    for(std::size_t i=0;i<n;++i)
      if(!std::isfinite(y[i])||y[i]<=0||!std::isfinite(eta[i])||!std::isfinite(scaled[i])||scaled[i]<=0)
        throw std::invalid_argument("SPEED3 refuses incomplete or nonfinite Gamma preprocessing.");
    // Commit only after validation and successful allocation. A failed call cannot
    // leave a partial key/value pair, and the caller's input is never modified.
    std::vector<double> yy(y,y+n),ee(eta,eta+n);
    y_.swap(yy);eta_.swap(ee);scaled_.swap(scaled);shape_=shape;kind_=kind;ready_=true;++stores;return true;
  }
  std::size_t payload_bytes() const {return (y_.size()+eta_.size()+scaled_.size())*sizeof(double);}
  std::size_t max_bytes() const {return max_bytes_;}
};
// Reuses vector capacity between interval batches. It stores only transient
// preprocessed jobs, never previously computed interval probabilities.
struct IntervalScratch {
  std::vector<std::size_t> jobs;
  std::vector<long double> starts,widths;
  std::vector<unsigned char> success;
  std::uint64_t batches=0,capacity_growths=0;
  bool busy=false;
  static std::size_t max_cached_rows() {return (8U*1024U*1024U)/(sizeof(std::size_t)+2*sizeof(long double)+sizeof(unsigned char));}
  void begin(std::size_t n) {
    jobs.clear();starts.clear();widths.clear();success.clear();
    if(jobs.capacity()<n){jobs.reserve(n);++capacity_growths;}
    if(starts.capacity()<n){starts.reserve(n);++capacity_growths;}
    if(widths.capacity()<n){widths.reserve(n);++capacity_growths;}
    if(success.capacity()<n){success.reserve(n);++capacity_growths;}
    ++batches;
  }
  std::size_t payload_bytes() const {
    return jobs.capacity()*sizeof(std::size_t)+(starts.capacity()+widths.capacity())*sizeof(long double)+success.capacity();
  }
};
// No concurrent/nested reuse of a borrowed workspace. Nested calls fall back to
// their own local workspace instead of touching the outer call's job vectors.
class ScratchLease {
  IntervalScratch* p_;
public:
  explicit ScratchLease(IntervalScratch* p):p_(p){if(p_)p_->busy=true;}
  ~ScratchLease(){if(p_)p_->busy=false;}
  ScratchLease(const ScratchLease&)=delete;ScratchLease& operator=(const ScratchLease&)=delete;
};
}
#endif
