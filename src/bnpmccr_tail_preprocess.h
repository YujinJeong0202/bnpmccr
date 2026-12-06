#ifndef BNPMCCR_TAIL_PREPROCESS_H
#define BNPMCCR_TAIL_PREPROCESS_H

// OPT3-B: hoist identical scalar preprocessing, NOT tail approximations.
// The original C4 scalar routines stay untouched in bnpmccr_tail_math.h.
// Double / long-double types, expression grouping, endpoint handling and
// Rmath calls below deliberately match those scalar routines.
#include "bnpmccr_tail_math.h"
#include "bnpmccr_opt8_tail.h"
#include "bnpmccr_opt10_bounds.h"
#include "bnpmccr_opt11_bounds.h"
#include "bnpmccr_gamma_tail_reuse.h"
#include <cstring>
#include <deque>
#include <vector>
#include <cstdint>
#include <utility>

namespace bnpmccr_opt3b {
inline const char* version() { return "corrected_tail_preprocess_opt3b_v1"; }
enum Mode { OFF=0, VERIFY=1, FAST=2 };
inline Mode mode_from_R() {
  return FAST;
}
inline bool same_double(double a,double b) {
  return std::memcmp(&a,&b,sizeof(double))==0;
}
inline void check_same(double proposed,double original,const char* name) {
  if (!same_double(proposed,original))
    Rcpp::stop("OPT3-B verification differs in %s. Leave bnpmccr.opt3b.mode='off'.",name);
}
// No std::string temporary is built on the successful path. The predicates,
// branch and qnorm call are the same as C4 normal_score().
inline double normal_score(double logF,double logS,const char* label) {
  using namespace bnpmccr_c4;
  if (!(!std::isnan(logF) && !std::isnan(logS) && logF<=0 && logS<=0))
    require(false,std::string(label)+": invalid log tails.");
  const bool lower=logF<=log_half();
  const double lp=lower?logF:logS;
  if (!std::isfinite(lp)) require(false,std::string(label)+": finite-input tail underflowed even in log form.");
  const double z=R::qnorm(lp,0,1,lower,1);
  if (!std::isfinite(z)) require(false,std::string(label)+": normal quantile is not finite.");
  return z;
}

// One object per vector evaluation. Cache the NB log(size) after the first
// valid row only; no math is moved ahead of original input/endpoint checks.
class CountBatch {
  const double parameter_;
  const bool binomial_;
  bnpmccr_opt8::TailPolicy tails_;
  bnpmccr_opt10::PreferredCountTail preferred_;
  bnpmccr_opt11::AdjacentBounds paired_;
  bool log_ready_=false;
  double log_parameter_=0;
  double binom_score(double y,double trials,double eta,double small) {
    using namespace bnpmccr_c4;
    if (y<0) return -infinity();
    if (y>=trials) return infinity();
    if (eta<=0) return preferred_.score(tails_,y>=trials*small,
      [&](){return R::pbinom(y,trials,small,1,1);},
      [&](){return R::pbinom(y,trials,small,0,1);},"binomial CDF");
    const double failures=trials-y-1;
    return preferred_.score(tails_,trials-y<=trials*small,
      [&](){return R::pbinom(failures,trials,small,0,1);},
      [&](){return R::pbinom(failures,trials,small,1,1);},"binomial CDF");
  }
  double nb_score(double y,double size,double log_ratio,double small) {
    using namespace bnpmccr_c4;
    if (y<0) return -infinity();
    const long double total=static_cast<long double>(size)+y+1;
    if (log_ratio>=0) return preferred_.score(tails_,static_cast<long double>(small)*total>size,
      [&](){return R::pbeta(small,size,y+1,1,1);},
      [&](){return R::pbeta(small,size,y+1,0,1);},"negative-binomial CDF");
    return preferred_.score(tails_,static_cast<long double>(small)*total<y+1,
      [&](){return R::pbeta(small,y+1,size,0,1);},
      [&](){return R::pbeta(small,y+1,size,1,1);},"negative-binomial CDF");
  }
  bnpmccr_c4::Bounds fast(double y,double eta,bool allow_pair=true) {
    using namespace bnpmccr_c4;
    require(integer_value(y) && y>=0 && y<4503599627370496.0,
            "count must be a nonnegative, exactly representable integer below 2^52.");
    require(std::isfinite(eta),"count linear predictor must be finite.");
    require(std::isfinite(parameter_) && (binomial_?parameter_>=0:parameter_>0),
            "binomial trials must be nonnegative/finite; NB size must be positive/finite.");
    if (binomial_) require(integer_value(parameter_) && parameter_<4503599627370496.0 && y<=parameter_,
            "binomial trials must be an integer below 2^52 and not less than y.");
    Bounds ans;
    if (binomial_) {
      // trials=0 is a genuine all-real latent interval. The old scalar code
      // never evaluates exp(-abs(eta)) in this case, even for extreme eta.
      if (parameter_==0) return Bounds{-infinity(),infinity()};
      const double e=std::exp(-std::fabs(eta));
      require(e>0,"binomial logit exceeds the representable Bernoulli tail range.");
      const double small=e/(1+e);
      if(allow_pair && paired_.evaluate(y,parameter_,eta,small,true,ans)) {
        if(paired_.mode==bnpmccr_opt11::VERIFY)paired_.check(ans,fast(y,eta,false));
        return ans;
      }
      ans.lower=binom_score(y-1,parameter_,eta,small);
      ans.upper=binom_score(y,parameter_,eta,small);
    } else {
      if (!log_ready_) { log_parameter_=std::log(parameter_); log_ready_=true; }
      const double log_ratio=eta-log_parameter_;
      require(std::isfinite(log_ratio),"negative-binomial log odds overflowed.");
      const double e=std::exp(-std::fabs(log_ratio));
      if(e==0) {
        ans.lower=negbin_score(y-1,parameter_,eta);
        ans.upper=negbin_score(y,parameter_,eta);
        require(ans.lower<ans.upper,"NB log-tail bounds coincide numerically.");
        return ans;
      }
      const double small=e/(1+e);
      if(allow_pair && paired_.evaluate(y,parameter_,log_ratio,small,false,ans)) {
        if(paired_.mode==bnpmccr_opt11::VERIFY)paired_.check(ans,fast(y,eta,false));
        return ans;
      }
      ans.lower=nb_score(y-1,parameter_,log_ratio,small);
      ans.upper=nb_score(y,parameter_,log_ratio,small);
    }
    require(ans.lower<ans.upper,"count bounds coincide numerically; no artificial interval was substituted.");
    return ans;
  }
public:
  CountBatch(double parameter,bool binomial,
    bnpmccr_opt8::Mode tail_mode=bnpmccr_opt8::mode_from_R("tails"),
    bnpmccr_opt10::Mode opt10_mode=bnpmccr_opt10::mode_from_R("bounds"),
    bnpmccr_opt11::Mode opt11_mode=bnpmccr_opt11::mode_from_R("bounds"))
    :parameter_(parameter),binomial_(binomial),tails_(tail_mode),preferred_(opt10_mode),paired_(opt11_mode) {}
  bnpmccr_c4::Bounds bounds(double y,double eta,Mode mode) {
    if (mode==OFF) return bnpmccr_c4::count_bounds(y,eta,parameter_,binomial_);
    const bnpmccr_c4::Bounds ans=fast(y,eta,mode!=VERIFY && tails_.mode!=bnpmccr_opt8::VERIFY && preferred_.mode!=bnpmccr_opt10::VERIFY);
    if (mode==VERIFY) {
      const bnpmccr_c4::Bounds ref=bnpmccr_c4::count_bounds(y,eta,parameter_,binomial_);
      check_same(ans.lower,ref.lower,"count lower bound");
      check_same(ans.upper,ref.upper,"count upper bound");
    }
    return ans;
  }
};

// Fit-owned bounded cache of log(long double(y)). This is independent of eta
// and shape. Values are inserted only after a whole Gamma evaluation succeeds.
// Never key by an R object address, round y, or narrow long double to double.
class GammaObservations {
  struct Entry { std::vector<double> y; std::vector<long double> log_y; };
  std::deque<Entry> entries_;
  std::size_t bytes_=0;
  const std::size_t limit_,byte_limit_;
public:
  std::uint64_t hits=0,misses=0,evictions=0;
  explicit GammaObservations(std::size_t limit=8,std::size_t bytes=8*1024*1024)
    :limit_(limit),byte_limit_(bytes) {}
  bool can_store(std::size_t n) const {
    return limit_ && n>0 && n<=byte_limit_/(sizeof(double)+sizeof(long double));
  }
  const std::vector<long double>* find(const double* y,std::size_t n) {
    for (const auto& e:entries_)
      if (e.y.size()==n && (n==0 || std::memcmp(e.y.data(),y,n*sizeof(double))==0)) {
        ++hits;return &e.log_y;
      }
    ++misses;return nullptr;
  }
  void store(const double* y,std::size_t n,const std::vector<long double>& logs) {
    if (!can_store(n)) return;
    if (logs.size()!=n) Rcpp::stop("OPT3-B observation-log cache size mismatch.");
    for (std::size_t i=0;i<n;++i)
      if (!(std::isfinite(y[i]) && y[i]>0 && std::isfinite(logs[i])))
        Rcpp::stop("OPT3-B observation-log cache refuses invalid entries.");
    const std::size_t need=n*(sizeof(double)+sizeof(long double));
    while (!entries_.empty() && (entries_.size()>=limit_ || bytes_+need>byte_limit_)) {
      bytes_-=entries_.front().y.size()*(sizeof(double)+sizeof(long double));
      entries_.pop_front();++evictions;
    }
    Entry e; e.y.assign(y,y+n); e.log_y=logs;
    entries_.push_back(std::move(e));bytes_+=need;
  }
  std::size_t entries() const {return entries_.size();}
  std::size_t bytes() const {return bytes_;}
};

class GammaBatch {
  const double shape_;
  bnpmccr_opt8::TailPolicy tails_;
  bnpmccr_gamma_fast::PreferredTail preferred_;
  bool log_ready_=false;
  long double log_shape_=0;
  const std::vector<long double>* saved_;
  std::vector<long double>* collect_;
  const std::vector<double>* scaled_saved_;
  std::vector<double>* scaled_collect_;
  double scaled_y(double y,double eta,std::size_t i) {
    using namespace bnpmccr_c4;
    require(std::isfinite(y) && y>0 && std::isfinite(eta) &&
            std::isfinite(shape_) && shape_>0,
            "Gamma y and shape must be positive/finite and eta finite.");
    const long double ly=saved_?(*saved_)[i]:std::log(static_cast<long double>(y));
    if (collect_) (*collect_)[i]=ly;
    if (!log_ready_) { log_shape_=std::log(static_cast<long double>(shape_));log_ready_=true; }
    const long double lx=ly+log_shape_-eta;
    // SPEED3: the original expression is evaluated on the first successful
    // batch; score/density can share its EXACT double result for the same inputs.
    const double x=scaled_saved_?(*scaled_saved_)[i]:static_cast<double>(std::exp(lx));
    require(std::isfinite(x) && x>0,
            "scaled Gamma observation is outside the positive finite double range.");
    if(scaled_collect_) (*scaled_collect_)[i]=x;
    return x;
  }
public:
  explicit GammaBatch(double shape,const std::vector<long double>* saved=nullptr,
                       std::vector<long double>* collect=nullptr,
                       bnpmccr_opt8::Mode tail_mode=bnpmccr_opt8::mode_from_R("tails"),
                       const std::vector<double>* scaled_saved=nullptr,
                       std::vector<double>* scaled_collect=nullptr)
    :shape_(shape),tails_(tail_mode),saved_(saved),collect_(collect),
     scaled_saved_(scaled_saved),scaled_collect_(scaled_collect) {}
  double value(double y,double eta,std::size_t i,bool density,Mode mode) {
    using namespace bnpmccr_c4;
    if (mode==OFF) return density?gamma_log_density(y,eta,shape_):gamma_score(y,eta,shape_);
    const double x=scaled_y(y,eta,i);
    double ans;
    if (density) {
      const long double a=R::dgamma(x,shape_,1.0,1)+log_shape_-eta;
      ans=finite_double(a,"Gamma log density");
    } else {
      ans=preferred_.score(tails_,x>=shape_,
                       [&](){return R::pgamma(x,shape_,1.0,1,1);},
                       [&](){return R::pgamma(x,shape_,1.0,0,1);},mode==VERIFY);
    }
    if (mode==VERIFY) {
      const double ref=density?gamma_log_density(y,eta,shape_):gamma_score(y,eta,shape_);
      check_same(ans,ref,density?"Gamma log density":"Gamma normal score");
    }
    return ans;
  }
  // The score and density use the identical scaled observation. Compute that
  // long-double expression once, then call the same Rmath routines as value().
  // No reduction or RNG operation is interleaved with these scalar calls.
  void pair(double y,double eta,std::size_t i,double& score,double& density,Mode mode) {
    using namespace bnpmccr_c4;
    if(mode==OFF) {
      score=gamma_score(y,eta,shape_);density=gamma_log_density(y,eta,shape_);return;
    }
    const double x=scaled_y(y,eta,i);
    score=preferred_.score(tails_,x>=shape_,
      [&](){return R::pgamma(x,shape_,1.0,1,1);},
      [&](){return R::pgamma(x,shape_,1.0,0,1);},mode==VERIFY);
    const long double a=R::dgamma(x,shape_,1.0,1)+log_shape_-eta;
    density=finite_double(a,"Gamma log density");
    if(mode==VERIFY) {
      check_same(score,gamma_score(y,eta,shape_),"paired Gamma normal score");
      check_same(density,gamma_log_density(y,eta,shape_),"paired Gamma log density");
    }
  }
};
} // namespace bnpmccr_opt3b
#endif
