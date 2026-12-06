#ifndef BNPMCCR_OPT8_MEMBERSHIP_H
#define BNPMCCR_OPT8_MEMBERSHIP_H
#include <algorithm>
#include <cstdint>
#include <utility>
#include <armadillo>
#include <cstring>
#include <vector>
#include <cmath>
#include <stdexcept>
#include "bnpmccr_block_timing.h"
#include "bnpmccr_psbp_tail_cache.h"
namespace bnpmccr_opt8 {
struct MembershipResult {
  arma::mat probabilities,log_weights;
  double min_log_weight=0,below_old_floor=0;
};
struct ComponentValue {arma::mat covariance,precision,delta;double logdet=0;};
class MembershipCache {
  std::vector<ComponentValue> values_;
  ComponentValue transient_;
  std::size_t slots_=0;
  static const std::size_t max_bytes=8U*1024U*1024U;
public:
  std::uint64_t builds=0,hits=0;
  void resize(std::size_t h) {
    if(slots_!=h){slots_=h;values_.clear();values_.resize(std::min<std::size_t>(h,256));transient_=ComponentValue();}
  }
  const ComponentValue& get(std::size_t h,const arma::mat& R,const arma::mat& P) {
    if(h>=slots_) throw std::invalid_argument("OPT8 component index out of range.");
    // Bound retained covariance/precision/delta snapshots. Oversized cases
    // still compute the same quantities but do not retain a per-slot copy.
    const bool keep=h<values_.size() && R.n_rows && R.n_cols &&
      R.n_rows<=max_bytes/sizeof(double)/3/std::max<std::size_t>(1,values_.size())/R.n_cols;
    if(!keep) transient_=ComponentValue();
    auto& e=keep?values_[h]:transient_;
    auto same=[](const arma::mat& a,const arma::mat& b) {
      return a.n_rows==b.n_rows && a.n_cols==b.n_cols &&
        (!a.n_elem || std::memcmp(a.memptr(),b.memptr(),a.n_elem*sizeof(double))==0);
    };
    if(same(e.covariance,R) && same(e.precision,P)) {++hits;return e;}
    if(R.n_rows!=R.n_cols || !R.n_rows || P.n_rows!=R.n_rows || P.n_cols!=R.n_cols ||
       !R.is_finite() || !P.is_finite()) throw std::invalid_argument("OPT8 invalid component matrices.");
    ComponentValue next;double sign;
    // LU log determinant, like R's determinant(), not a new SPD repair or inverse.
    if(!arma::log_det(next.logdet,sign,R) || sign<=0 || !std::isfinite(next.logdet))
      throw std::runtime_error("OPT8 invalid correlation determinant.");
    next.covariance=R;next.precision=P;next.delta=P;
    next.delta.diag()-=1.;e=std::move(next);++builds;return e;
  }
};
// R pnorm is injected by the adapter, permitting tests of this production core.
// No RNG, floors, probability clipping, or evaluation of final-stick padding.
template<class LogNormal,class Interrupt>
MembershipResult membership_probabilities(const arma::vec& alpha,const arma::mat& eta,
  const arma::mat& z,const std::vector<arma::mat>& R,const std::vector<arma::mat>& P,
  MembershipCache& cache,LogNormal log_normal,Interrupt interrupt,bool retain_logs=false,
  bnpmccr_psbp_tails::Cache* tails=nullptr) {
  const arma::uword n=z.n_rows,m=z.n_cols,H=eta.n_cols;
  if(!n || !m || !H || eta.n_rows!=n || alpha.n_elem!=H || R.size()!=H || P.size()!=H || !z.is_finite())
    throw std::invalid_argument("OPT8 membership dimensions/nonfinite latent error.");
  MembershipResult out;out.probabilities.zeros(n,H);
  arma::mat& scores=out.probabilities;
  if(retain_logs) out.log_weights.zeros(n,H);
  arma::vec remaining(n,arma::fill::zeros);cache.resize(H);
  {
    bnpmccr_timing::Scope timer("stick_log_weights");
    for(arma::uword h=0;h<H;++h) {
      const auto* saved=(tails&&h+1<H)?tails->find(h,alpha[h],eta.colptr(h),n):nullptr;
      if(saved)bnpmccr_timing::count("membership_tail_column_hits");
      for(arma::uword i=0;i<n;++i) {
        if((i&2047U)==0) interrupt();
        double value;
        if(h+1<H) {
          const double x=eta(i,h)+alpha[h];
          if(!std::isfinite(x)) throw std::runtime_error("OPT8 nonfinite active PSBP predictor.");
          const double lv=saved?saved->lower[i]:log_normal(x,true);
          const double lc=saved?saved->upper[i]:log_normal(x,false);
          if(!std::isfinite(lv) || !std::isfinite(lc))
            throw std::runtime_error("OPT8 PSBP tails out of range; no floor applied.");
          value=remaining[i]+lv;remaining[i]=remaining[i]+lc;
        } else value=remaining[i];
        if(!std::isfinite(value)) throw std::runtime_error("OPT8 cumulative stick weight overflow.");
        scores(i,h)=value;if(retain_logs)out.log_weights(i,h)=value;
        out.min_log_weight=std::min(out.min_log_weight,value);
        if(value<std::log(1e-12)) ++out.below_old_floor;
      }
    }
  }
  {
    bnpmccr_timing::Scope timer("copula_quadratic_forms");
    const auto before_builds=cache.builds,before_hits=cache.hits;
    for(arma::uword h=0;h<H;++h) {
      const auto& c=cache.get(h,R[h],P[h]);
      if(c.delta.n_rows!=m) throw std::invalid_argument("OPT8 copula matrix dimension mismatch.");
      const arma::mat product=z*c.delta;
      const double constant=-0.5*c.logdet;
      for(arma::uword i=0;i<n;++i) {
        // R rowSums uses long-double accumulation on supported platforms.
        long double sum=0;
        for(arma::uword j=0;j<m;++j) sum+=static_cast<double>(product(i,j)*z(i,j));
        const double q=static_cast<double>(sum);
        scores(i,h)=constant+(-0.5)*q+scores(i,h);
        if(std::isnan(scores(i,h)) || scores(i,h)==arma::datum::inf)
          throw std::runtime_error("OPT8 invalid component log score.");
      }
    }
    bnpmccr_timing::count("membership_covariance_builds",cache.builds-before_builds);
    bnpmccr_timing::count("membership_covariance_hits",cache.hits-before_hits);
  }
  {
    bnpmccr_timing::Scope timer("membership_softmax");
    for(arma::uword i=0;i<n;++i) {
      double maximum=scores(i,0);
      for(arma::uword h=1;h<H;++h) if(scores(i,h)>maximum) maximum=scores(i,h);
      if(!std::isfinite(maximum)) throw std::runtime_error("OPT8 all component scores nonfinite.");
      long double sum=0;
      for(arma::uword h=0;h<H;++h) {scores(i,h)=std::exp(scores(i,h)-maximum);sum+=scores(i,h);}
      const double denominator=static_cast<double>(sum);
      if(!std::isfinite(denominator) || denominator<=0) throw std::runtime_error("OPT8 invalid row normalizer.");
      for(arma::uword h=0;h<H;++h) scores(i,h)/=denominator;
    }
  }
  return out;
}
}
#endif
