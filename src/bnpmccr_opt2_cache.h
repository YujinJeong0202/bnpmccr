#ifndef BNPMCCR_OPT2_CACHE_H
#define BNPMCCR_OPT2_CACHE_H
#include <RcppArmadillo.h>
#include "bnpmccr_exact_cache.h"
#include "bnpmccr_psbp_core.h"
#include "bnpmccr_tail_math.h"
#include "bnpmccr_tail_preprocess.h"
#include <memory>
#include "bnpmccr_opt8_prior.h"
#include "bnpmccr_opt8_membership.h"
#include "bnpmccr_opt9_core.h"
#include "bnpmccr_opt9_mode.h"
#include "bnpmccr_opt11_intervals.h"

#include "bnpmccr_gamma_parallel.h"
namespace bnpmccr_opt2 {
inline const char* version() {return "corrected_profile_cache_opt2_v1";}
struct Workspace {
  ScaledGram gram;
  bnpmccr_opt8::FixedPriorGram fixed_prior;
  bnpmccr_opt8::Mode prior_mode=bnpmccr_opt8::OFF;
  bnpmccr_opt8::MembershipCache membership;
  bnpmccr_opt9::CurrentBounds current_bounds;
  bnpmccr_opt9::DesignOwner prior_owner;
  Sequences tails;
  Sequences intervals;
  bnpmccr_psbp::BasisCache psbp;
  bnpmccr_opt3b::GammaObservations gamma_observations;
  bnpmccr_speed3::GammaScaled gamma_scaled;
  bnpmccr_speed3::IntervalScratch interval_scratch;
};
inline Workspace* workspace(SEXP token) {
  if (Rf_isNull(token)) return nullptr;
#ifndef BNPMCCR_OPT2_STANDALONE
  if (TYPEOF(token)!=EXTPTRSXP ||
      R_ExternalPtrTag(token)!=Rf_install("bnpmccr_opt2_workspace_v1") ||
      R_ExternalPtrAddr(token)==nullptr)
    Rcpp::stop("Invalid/expired OPT2 workspace; create a new cache in this R session.");
#endif
  Rcpp::XPtr<Workspace> pointer(token);
  return pointer.get();
}
inline bnpmccr_opt9::DesignOwner design_owner(SEXP token) {
  if(Rf_isNull(token)) return {};
#ifndef BNPMCCR_OPT2_STANDALONE
  if(TYPEOF(token)!=EXTPTRSXP || R_ExternalPtrTag(token)!=Rf_install("bnpmccr_opt9_prior_design_v1") ||
     !R_ExternalPtrAddr(token)) Rcpp::stop("Invalid/expired OPT9 prior design handle.");
#endif
  Rcpp::XPtr<bnpmccr_opt9::DesignOwner> pointer(token);
  if(!*pointer) Rcpp::stop("Empty OPT9 prior design handle.");
  return *pointer;
}
inline void prepare_gram(Workspace* cache,const arma::mat& W,arma::uword stride,
                         SEXP opt9_design=R_NilValue) {
  if(!cache) return;
  bnpmccr_timing::Scope timer("prior_design_bind");
  const auto previous_mode=cache->prior_mode;
  const auto requested_mode=bnpmccr_opt8::mode_from_R("prior");
  const auto mode=bnpmccr_opt9::mode_from_R("design");
  if(mode!=bnpmccr_opt9::OFF && !Rf_isNull(opt9_design)) {
    const auto owner=design_owner(opt9_design);
    if(owner->stride!=stride || owner->value.n_rows!=W.n_rows || owner->value.n_cols!=W.n_cols)
      Rcpp::stop("OPT9 immutable prior design dimensions differ from the coefficient design.");
    if(mode==bnpmccr_opt9::VERIFY) {
      if(!same_matrix(owner->value,W)) Rcpp::stop("OPT9 immutable prior design differs from supplied W.");
      bnpmccr_timing::count("opt9_prior_design_verified");
    }
    if(cache->prior_owner==owner && previous_mode==requested_mode) {
      bnpmccr_timing::count("opt9_prior_design_bind_reused");return;
    }
    if(requested_mode!=bnpmccr_opt8::FAST) cache->gram.bind(owner->value);
    if(requested_mode!=bnpmccr_opt8::OFF) cache->fixed_prior.bind(owner->value,stride);
    cache->prior_mode=requested_mode;cache->prior_owner=owner;bnpmccr_timing::count("opt9_prior_design_bound");return;
  }
  // The NULL-handle public path retains the original full comparison, including
  // when W was changed in-place by an external caller.
  cache->prior_owner.reset();
  if(requested_mode!=bnpmccr_opt8::FAST) cache->gram.bind(W);
  if(requested_mode!=bnpmccr_opt8::OFF) cache->fixed_prior.bind(W,stride);
  cache->prior_mode=requested_mode;
}
inline arma::mat legacy_scaled_gram(Workspace* cache,const arma::mat& W,
                                    const arma::uvec& idx,double alpha) {
  if(cache) return cache->gram.get(idx,alpha);
  arma::mat selected=W.cols(idx);return alpha*(selected.t()*selected);
}
inline arma::mat scaled_gram(Workspace* cache,const arma::mat& W,
                             const arma::uvec& idx,double alpha) {
  bnpmccr_timing::Scope timer("prior_gram");
  if(cache && cache->prior_mode!=bnpmccr_opt8::OFF) {
    arma::mat value;
    const auto builds=cache->fixed_prior.builds,hits=cache->fixed_prior.hits;
    const bool used=cache->fixed_prior.get(idx,alpha,value);
    bnpmccr_timing::count("fixed_prior_block_builds",cache->fixed_prior.builds-builds);
    bnpmccr_timing::count("fixed_prior_block_hits",cache->fixed_prior.hits-hits);
    if(used) {
      if(cache->prior_mode==bnpmccr_opt8::VERIFY) {
        bnpmccr_timing::Scope check("prior_verification");
        const arma::mat ref=cache->gram.get(idx,alpha);
        if(!bnpmccr_opt8::prior_close(value,ref)) Rcpp::stop("OPT8 fixed-prior Gram verification mismatch.");
        bnpmccr_timing::count("fixed_prior_verified");
      }
      return value;
    }
    bnpmccr_timing::count("fixed_prior_budget_fallbacks");
    cache->gram.bind(cache->prior_owner?cache->prior_owner->value:W);
  }
  if(cache) return cache->gram.get(idx,alpha);
  arma::mat selected=W.cols(idx);return alpha*(selected.t()*selected);
}
inline arma::vec interval_values(Workspace* cache,const arma::vec& lower,const arma::vec& upper,
                                 const arma::vec& means,const arma::vec& sds) {
  bnpmccr_timing::Scope timer("interval_likelihood");
  if(upper.n_elem!=lower.n_elem || means.n_elem!=lower.n_elem || sds.n_elem!=lower.n_elem)
    Rcpp::stop("OPT8 interval vector dimensions differ.");
  const auto mode=bnpmccr_opt8::mode_from_R("tails");
  auto compute=[&]() {
    bnpmccr_timing::Scope timer("interval_evaluation");
    const auto opt11_mode=bnpmccr_opt11::mode_from_R("intervals");
    if(opt11_mode!=bnpmccr_opt11::OFF)
      return bnpmccr_opt11::interval_vector(lower,upper,means,sds,mode,opt11_mode,bnpmccr_opt11::requested_threads(),nullptr,nullptr,nullptr,
        bnpmccr_opt10::mode_from_R("intervals"),cache?&cache->interval_scratch:nullptr);
    bnpmccr_opt8::IntervalBatch batch(mode);
    arma::mat out(lower.n_elem,1);
    for(arma::uword i=0;i<lower.n_elem;++i) {
      out[i]=batch.value(lower[i],upper[i],means[i],sds[i]);
      if((i&1023U)==0) Rcpp::checkUserInterrupt();
    }
    return out;
  };
  if(!cache) return compute().col(0);
  arma::mat out=cache->intervals.get(5+1000*static_cast<int>(mode)+10000*static_cast<int>(bnpmccr_opt10::mode_from_R("intervals"))+100000*static_cast<int>(bnpmccr_opt11::mode_from_R("intervals"))+1000000*static_cast<int>(bnpmccr_speed7::mode_from_R()),0.0,
      {span(lower),span(upper),span(means),span(sds)},compute);
  return out.col(0);
}
inline arma::mat count(Workspace* cache,const double* y,const double* eta,
                       std::size_t n,double parameter,bool binomial) {
  bnpmccr_timing::Scope timer("count_bounds");
  const bnpmccr_opt3b::Mode mode=bnpmccr_opt3b::mode_from_R();
  auto compute=[&]() {
    bnpmccr_timing::Scope timer("count_bounds_evaluation");
    bnpmccr_opt3b::CountBatch prepared(parameter,binomial);
    arma::mat out(n,2);
    for (std::size_t i=0;i<n;++i) {
      const bnpmccr_c4::Bounds b=prepared.bounds(y[i],eta[i],mode);
      out(i,0)=b.lower;out(i,1)=b.upper;
    }
    return out;
  };
  if (!cache) return compute();
  const int kind=(binomial?1:2)+100*static_cast<int>(mode)+1000*static_cast<int>(bnpmccr_opt8::mode_from_R("tails"))+10000*static_cast<int>(bnpmccr_opt10::mode_from_R("bounds"))+100000*static_cast<int>(bnpmccr_opt11::mode_from_R("bounds"));
  const auto reuse_mode=bnpmccr_opt9::mode_from_R("bounds");
  if(reuse_mode!=bnpmccr_opt9::OFF) {
    const arma::mat* saved=cache->current_bounds.find(kind,parameter,y,eta,n);
    if(saved) {
      bnpmccr_timing::count("opt9_current_bounds_hits");
      if(reuse_mode==bnpmccr_opt9::VERIFY) {
        const arma::mat ref=compute();
        if(!same_matrix(*saved,ref)) Rcpp::stop("OPT9 exact current bounds verification mismatch.");
        bnpmccr_timing::count("opt9_current_bounds_verified");
      }
      return *saved;
    }
  }
  return cache->tails.get(kind,parameter,{{y,n},{eta,n}},compute);
}
inline void pin_count(Workspace* cache,int slot,const double* y,const double* eta,
                      std::size_t n,double parameter,bool binomial,const arma::mat& bounds) {
  if(!cache || bnpmccr_opt9::mode_from_R("bounds")==bnpmccr_opt9::OFF) return;
  const int kind=(binomial?1:2)+100*static_cast<int>(bnpmccr_opt3b::mode_from_R())+
    1000*static_cast<int>(bnpmccr_opt8::mode_from_R("tails"))+10000*static_cast<int>(bnpmccr_opt10::mode_from_R("bounds"))+100000*static_cast<int>(bnpmccr_opt11::mode_from_R("bounds"));
  const bool kept=cache->current_bounds.store(slot,kind,parameter,y,eta,n,bounds);
  bnpmccr_timing::count(kept?"opt9_current_bounds_stores":"opt9_current_bounds_budget_fallbacks");
}
inline arma::vec proposed_interval_values(Workspace* cache,const arma::vec& lc,const arma::vec& uc,
    const arma::vec& lp,const arma::vec& up,const arma::vec& means,const arma::vec& sds,
    const arma::vec& current) {
  const auto reuse_mode=bnpmccr_opt9::mode_from_R("intervals");
  if(reuse_mode==bnpmccr_opt9::OFF) return interval_values(cache,lp,up,means,sds);
  bnpmccr_timing::Scope timer("interval_likelihood");
  const auto mode=bnpmccr_opt8::mode_from_R("tails");
  auto compute=[&]() {
    bnpmccr_timing::Scope timer("interval_evaluation");
    const auto opt11_mode=bnpmccr_opt11::mode_from_R("intervals");
    if(opt11_mode!=bnpmccr_opt11::OFF)
      return bnpmccr_opt11::interval_vector(lp,up,means,sds,mode,opt11_mode,bnpmccr_opt11::requested_threads(),&lc,&uc,&current,
        bnpmccr_opt10::mode_from_R("intervals"),cache?&cache->interval_scratch:nullptr);
    bnpmccr_opt8::IntervalBatch batch(mode);std::uint64_t reused=0;
    arma::mat value=bnpmccr_opt9::common_interval_rows(lc,uc,lp,up,means,sds,current,
      [&](double lo,double hi,double mu,double sd){return batch.value(lo,hi,mu,sd);},
      [](){Rcpp::checkUserInterrupt();},reused);
    bnpmccr_timing::count("opt9_equal_interval_rows_reused",reused);
    return value;
  };
  const arma::mat out=cache?cache->intervals.get(5+1000*static_cast<int>(mode)+10000*static_cast<int>(bnpmccr_opt10::mode_from_R("intervals"))+100000*static_cast<int>(bnpmccr_opt11::mode_from_R("intervals"))+1000000*static_cast<int>(bnpmccr_speed7::mode_from_R()),0.,
      {span(lp),span(up),span(means),span(sds)},compute):compute();
  if(reuse_mode==bnpmccr_opt9::VERIFY) {
    bnpmccr_timing::Scope timer("opt9_interval_verification");
    const arma::vec ref=interval_values(nullptr,lp,up,means,sds);
    if(!same_bytes(out.memptr(),ref.memptr(),ref.n_elem))
      Rcpp::stop("OPT9 exact common-interval verification mismatch.");
    bnpmccr_timing::count("opt9_common_intervals_verified");
  }
  return out.col(0);
}
inline arma::vec gamma(Workspace* cache,const double* y,const double* eta,
                       std::size_t n,double shape,bool density=false) {
  bnpmccr_timing::Scope timer(density?"gamma_density":"gamma_score");
  const bnpmccr_opt3b::Mode mode=bnpmccr_opt3b::mode_from_R();
  auto compute=[&]() {
    bnpmccr_timing::Scope timer(density?"gamma_density_evaluation":"gamma_score_evaluation");
    const std::vector<long double>* saved=nullptr;
    std::vector<long double> new_logs;
    bool collect=false;
    if (cache && mode!=bnpmccr_opt3b::OFF && n>0) {
      saved=cache->gamma_observations.find(y,n);
      collect=!saved && cache->gamma_observations.can_store(n);
      if (collect) new_logs.resize(n);
    }
    const auto speed3_mode=bnpmccr_speed3::mode_from_R("gamma");
    const auto tail_mode=bnpmccr_opt8::mode_from_R("tails");
    const int scaled_kind=static_cast<int>(mode)+10*static_cast<int>(tail_mode);
    const std::vector<double>* scaled_saved=nullptr;
    std::vector<double> scaled_new;
    bool collect_scaled=false;
    if(cache && mode!=bnpmccr_opt3b::OFF && speed3_mode!=bnpmccr_speed3::OFF && n>0) {
      scaled_saved=cache->gamma_scaled.find(scaled_kind,shape,y,eta,n);
      collect_scaled=!scaled_saved && cache->gamma_scaled.can_store(n);
      if(collect_scaled)scaled_new.resize(n);
      bnpmccr_timing::count(scaled_saved?"speed3_gamma_scaled_hits":"speed3_gamma_scaled_misses");
      if(scaled_saved)bnpmccr_timing::count("speed3_gamma_exp_rows_saved",n);
    }
    bnpmccr_opt3b::GammaBatch prepared(shape,saved,collect?&new_logs:nullptr,tail_mode,
      scaled_saved,collect_scaled?&scaled_new:nullptr);
    arma::mat out(n,1);
    if(!bnpmccr_gamma_parallel::evaluate(y,eta,n,shape,saved,collect?&new_logs:nullptr,
      scaled_saved,collect_scaled?&scaled_new:nullptr,
      density?nullptr:out.colptr(0),density?out.colptr(0):nullptr,mode,tail_mode))
      for (std::size_t i=0;i<n;++i)
        out(i,0)=prepared.value(y[i],eta[i],i,density,mode);
    if(scaled_saved && speed3_mode==bnpmccr_speed3::VERIFY) {
      // Check only the reused preprocessing. No extra CDF/density or RNG call.
      const long double log_shape=std::log(static_cast<long double>(shape));
      for(std::size_t i=0;i<n;++i) {
        const long double ly=saved?(*saved)[i]:std::log(static_cast<long double>(y[i]));
        const long double lx=ly+log_shape-eta[i];
        const double reference=static_cast<double>(std::exp(lx));
        if(!bnpmccr_speed3::same_bytes(&reference,&(*scaled_saved)[i],1))
          Rcpp::stop("SPEED3 reused Gamma preprocessing differs from original expression.");
      }
      bnpmccr_timing::count("speed3_gamma_scaled_verified_rows",n);
    }
    if(collect_scaled)cache->gamma_scaled.store(scaled_kind,shape,y,eta,n,std::move(scaled_new));
    // Do not retain a partial observation-log vector after an exception.
    if (collect) cache->gamma_observations.store(y,n,new_logs);
    return out;
  };
  if (!cache) return compute().col(0);
  const arma::mat out=cache->tails.get((density?4:3)+100*static_cast<int>(mode)+1000*static_cast<int>(bnpmccr_opt8::mode_from_R("tails")),shape,{{y,n},{eta,n}},compute);
  return out.col(0);
}
// Native Gamma margins need BOTH outputs. A joint exact-input cache avoids
// duplicate y/eta keys, temporary arrays and scaled-observation cache copies.
inline arma::mat gamma_pair(Workspace* cache,const double* y,const double* eta,
                           std::size_t n,double shape) {
  bnpmccr_timing::Scope timer("gamma_score_density_pair");
  const auto mode=bnpmccr_opt3b::mode_from_R();
  const auto tail_mode=bnpmccr_opt8::mode_from_R("tails");
  auto compute=[&]() {
    bnpmccr_timing::Scope timer("gamma_score_density_pair_evaluation");
    const std::vector<long double>* saved=nullptr;
    std::vector<long double> new_logs;
    bool collect=false;
    if(cache&&mode!=bnpmccr_opt3b::OFF&&n>0) {
      saved=cache->gamma_observations.find(y,n);
      collect=!saved&&cache->gamma_observations.can_store(n);
      if(collect)new_logs.resize(n);
    }
    bnpmccr_opt3b::GammaBatch prepared(shape,saved,collect?&new_logs:nullptr,tail_mode);
    arma::mat out(n,2);
    if(!bnpmccr_gamma_parallel::evaluate(y,eta,n,shape,saved,collect?&new_logs:nullptr,
      nullptr,nullptr,out.colptr(0),out.colptr(1),mode,tail_mode))
      for(std::size_t i=0;i<n;++i)prepared.pair(y[i],eta[i],i,out(i,0),out(i,1),mode);
    if(collect)cache->gamma_observations.store(y,n,new_logs);
    bnpmccr_timing::count("gamma_paired_rows",n);
    return out;
  };
  if(!cache)return compute();
  return cache->tails.get(6+100*static_cast<int>(mode)+1000*static_cast<int>(tail_mode),
                         shape,{{y,n},{eta,n}},compute);
}
// Independent likelihoods with the same observations and shape. On cache hits,
// identical predictors, serial runtimes or any worker failure, use the two
// existing calls in their original order. Only two actual misses are batched.
inline std::pair<arma::mat,arma::mat> gamma_pair_two(Workspace* cache,const double* y,
    const double* first,const double* second,std::size_t n,double shape) {
  auto original=[&]() {
    arma::mat a=gamma_pair(cache,y,first,n,shape);
    arma::mat b=gamma_pair(cache,y,second,n,shape);
    return std::make_pair(std::move(a),std::move(b));
  };
  if(n<bnpmccr_gamma_parallel::minimum_rows || same_bytes(first,second,n))return original();
  const auto mode=bnpmccr_opt3b::mode_from_R();
  const auto tail_mode=bnpmccr_opt8::mode_from_R("tails");
  const int kind=6+100*static_cast<int>(mode)+1000*static_cast<int>(tail_mode);
  if(mode!=bnpmccr_opt3b::FAST || tail_mode!=bnpmccr_opt8::FAST ||
     bnpmccr_opt11::available_threads(bnpmccr_opt11::requested_threads())<2)return original();
  SEXP control=Rf_GetOption1(Rf_install("bnpmccr.gamma_parallel"));
  if(!Rf_isNull(control)&&Rcpp::as<std::string>(control)=="off")return original();
  const std::vector<Span> key_first{{y,n},{first,n}},key_second{{y,n},{second,n}};
  if(cache && (cache->tails.contains(kind,shape,key_first)||cache->tails.contains(kind,shape,key_second)))
    return original();
  const auto* saved=cache?cache->gamma_observations.find(y,n):nullptr;
  const bool collect=cache&&!saved&&cache->gamma_observations.can_store(n);
  std::vector<long double> new_logs(collect?n:0);
  arma::mat a(n,2),b(n,2);
  bool done;
  {
    bnpmccr_timing::Scope timer("gamma_score_density_pair_evaluation");
    done=bnpmccr_gamma_parallel::evaluate(y,first,n,shape,saved,collect?&new_logs:nullptr,
      nullptr,nullptr,a.colptr(0),a.colptr(1),mode,tail_mode,second,b.colptr(0),b.colptr(1));
  }
  if(!done)return original();
  if(collect)cache->gamma_observations.store(y,n,new_logs);
  bnpmccr_timing::count("gamma_paired_rows",2*n);
  if(cache) {
    a=cache->tails.get(kind,shape,key_first,[&](){return a;});
    b=cache->tails.get(kind,shape,key_second,[&](){return b;});
  }
  return std::make_pair(std::move(a),std::move(b));
}
} // namespace bnpmccr_opt2
#endif
