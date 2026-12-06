#ifndef BNPMCCR_OPT11_INTERVALS_H
#define BNPMCCR_OPT11_INTERVALS_H
#include <RcppArmadillo.h>
#include "bnpmccr_opt11_mode.h"
#include "bnpmccr_opt8_tail.h"
#include <vector>
#include <cstring>
#include "bnpmccr_speed3_core.h"
#include "bnpmccr_speed3_mode.h"
namespace bnpmccr_opt11 {
// This worker is intentionally restricted to C++ scalar arithmetic. It has NO
// R/Rcpp call, RNG, shared timer/cache, allocation, BLAS or exception path.
// Inputs were screened on the R main thread. A failed finite check is reported
// to the main thread, which re-evaluates using the original error handling.
inline bool quadrature_worker(long double a,long double width,bool fast,
    double& result,bnpmccr_opt10::QuadratureStats& stats) noexcept {
  static const long double node[8]={
    0.095012509837637440185319335424958L,0.281603550779258913230460501460496L,
    0.458016777657227386342419442983578L,0.617876244402643748446671764048791L,
    0.755404408355003033895101194847442L,0.865631202387831743880467897712393L,
    0.944575023073232576077988415534608L,0.989400934991649932596154173450333L};
  static const long double weight[8]={
    0.189450610455068496285396723208283L,0.182603415044923588866763667969220L,
    0.169156519395002538189312079030359L,0.149595988816576732081501730547479L,
    0.124628971255533872052476282192016L,0.095158511682492784809925107602246L,
    0.062253523938647892862843836994378L,0.027152459411754094851780572456018L};
  const long double offset=a>=0?0:((a+width)<=0?width:-a);
  const long double peak=a+offset;
  long double integral=0;
  for(int j=0;j<8;++j) for(int sign=-1;sign<=1;sign+=2) {
    const long double dx=width*(1+sign*node[j])/2-offset;
    bool polynomial=false;
    const long double value=(fast ? bnpmccr_opt10::bounded_exp(-dx*(2*peak+dx)/2,polynomial) : std::exp(-dx*(2*peak+dx)/2));
    integral+=weight[j]*value/2;
    if(polynomial) ++stats.polynomial_nodes; else ++stats.libm_nodes;
  }
  const long double ans=-peak*peak/2-
    0.91893853320467274178032973640561764L+std::log(width)+std::log(integral);
  result=static_cast<double>(ans);++stats.rows;
  return std::isfinite(ans) && std::isfinite(result);
}
inline bool equal_bits(double a,double b){return std::memcmp(&a,&b,sizeof(double))==0;}
// Optional current inputs implement OPT9's exact common-row reuse. The cache is
// consulted by the caller BEFORE reaching this function; it stays on the main thread.
inline arma::mat interval_vector_reference(const arma::vec& lower,const arma::vec& upper,
    const arma::vec& means,const arma::vec& sds,bnpmccr_opt8::Mode oldmode,
    Mode mode,int requested,const arma::vec* oldlower=nullptr,
    const arma::vec* oldupper=nullptr,const arma::vec* current=nullptr,
    bnpmccr_opt10::Mode qmode=bnpmccr_opt10::mode_from_R("intervals")) {
  const arma::uword n=lower.n_elem;
  if(upper.n_elem!=n || means.n_elem!=n || sds.n_elem!=n ||
      ((oldlower||oldupper||current) && (!oldlower||!oldupper||!current||oldlower->n_elem!=n||oldupper->n_elem!=n||current->n_elem!=n)))
    Rcpp::stop("OPT11 interval input sizes differ.");
  bnpmccr_opt8::IntervalBatch batch(oldmode,qmode);
  arma::mat out(n,1);std::vector<arma::uword> jobs;std::vector<long double> starts,widths;
  std::uint64_t reused=0;
  const bool parallel=mode!=OFF && oldmode==bnpmccr_opt8::FAST && qmode!=bnpmccr_opt10::VERIFY && n>=512 && available_threads(requested)>1;
  {
    bnpmccr_timing::Scope timer("opt11_interval_prepare");
    for(arma::uword i=0;i<n;++i) {
      if((i&1023U)==0)Rcpp::checkUserInterrupt();
      if(current && equal_bits(lower[i],(*oldlower)[i]) && equal_bits(upper[i],(*oldupper)[i])) {
        out[i]=(*current)[i];++reused;continue;
      }
      bool eligible=false;long double a=0,width=0;
      if(parallel && std::isfinite(lower[i]) && std::isfinite(upper[i])) {
        bnpmccr_c4::validate_interval(lower[i],upper[i],means[i],sds[i]);
        a=(static_cast<long double>(lower[i])-means[i])/sds[i];
        const long double b=(static_cast<long double>(upper[i])-means[i])/sds[i];
        width=(static_cast<long double>(upper[i])-lower[i])/sds[i];
        const long double peak=a>=0?a:(b<=0?b:0);
        eligible=std::isfinite(a)&&std::isfinite(b)&&std::isfinite(width)&&width>0&&width*(std::fabs(peak)+width/2)<=1;
      }
      if(eligible){jobs.push_back(i);starts.push_back(a);widths.push_back(width);}
      else out[i]=batch.value(lower[i],upper[i],means[i],sds[i]);
    }
  }
  const int nt=jobs.size()>=256?available_threads(requested):1;
  std::vector<bnpmccr_opt10::QuadratureStats> stats(nt);
  std::vector<unsigned char> success(jobs.size(),0);
  double* target=out.memptr();const bool fast=qmode!=bnpmccr_opt10::OFF;
  {
    bnpmccr_timing::Scope timer("opt11_parallel_quadrature");
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nt) if(nt>1)
#endif
    for(std::ptrdiff_t j=0;j<static_cast<std::ptrdiff_t>(jobs.size());++j) {
      int thread=0;
#ifdef _OPENMP
      thread=omp_get_thread_num();
#endif
      success[j]=quadrature_worker(starts[j],widths[j],fast,target[jobs[j]],stats[thread])?1:0;
    }
  }
  // All R errors, verification, counters and interrupts happen after the join.
  for(std::size_t j=0;j<jobs.size();++j)if(!success[j]) {
    const auto i=jobs[j];out[i]=batch.value(lower[i],upper[i],means[i],sds[i]);
    Rcpp::stop("OPT11 quadrature worker could not represent a result; original path was rechecked.");
  }
  batch.rows+=jobs.size();batch.quadrature+=jobs.size();
  for(const auto& s:stats){batch.opt10_stats.rows+=s.rows;batch.opt10_stats.polynomial_nodes+=s.polynomial_nodes;batch.opt10_stats.libm_nodes+=s.libm_nodes;}
  if(mode==VERIFY) {
    bnpmccr_timing::Scope timer("opt11_interval_verification");
    bnpmccr_opt8::IntervalBatch ref(oldmode,qmode);
    for(arma::uword i=0;i<n;++i) {
      const double expected=current && equal_bits(lower[i],(*oldlower)[i]) && equal_bits(upper[i],(*oldupper)[i])?
        (*current)[i]:ref.value(lower[i],upper[i],means[i],sds[i]);
      if(!equal_bits(out[i],expected))Rcpp::stop("OPT11 serial/parallel interval values are not bit-identical.");
    }
    bnpmccr_timing::count("opt11_interval_verified_rows",n);
  }
  bnpmccr_timing::count("opt9_equal_interval_rows_reused",reused);
  bnpmccr_timing::count("opt11_parallel_quadrature_rows",nt>1?jobs.size():0);
  bnpmccr_timing::count("opt11_serial_quadrature_rows",nt==1?jobs.size():0);
  bnpmccr_timing::count("opt11_parallel_batches",nt>1?1:0);
  Rcpp::checkUserInterrupt();return out;
}
inline arma::mat interval_vector_prepared(const arma::vec& lower,const arma::vec& upper,
    const arma::vec& means,const arma::vec& sds,bnpmccr_opt8::Mode oldmode,
    Mode mode,int requested,const arma::vec* oldlower=nullptr,
    const arma::vec* oldupper=nullptr,const arma::vec* current=nullptr,
    bnpmccr_opt10::Mode qmode=bnpmccr_opt10::mode_from_R("intervals"),
    bnpmccr_speed3::IntervalScratch* persistent=nullptr) {
  const arma::uword n=lower.n_elem;
  if(upper.n_elem!=n || means.n_elem!=n || sds.n_elem!=n ||
      ((oldlower||oldupper||current) && (!oldlower||!oldupper||!current||oldlower->n_elem!=n||oldupper->n_elem!=n||current->n_elem!=n)))
    Rcpp::stop("OPT11 interval input sizes differ.");
  bnpmccr_opt8::IntervalBatch batch(oldmode,qmode);
  arma::mat out(n,1);
  bnpmccr_speed3::IntervalScratch local;
  const bool cacheable=persistent && !persistent->busy && n<=bnpmccr_speed3::IntervalScratch::max_cached_rows();
  auto& scratch=cacheable?*persistent:local;
  bnpmccr_speed3::ScratchLease lease(cacheable?persistent:nullptr);
  const bool parallel=mode!=OFF && oldmode==bnpmccr_opt8::FAST && qmode!=bnpmccr_opt10::VERIFY && n>=512 && available_threads(requested)>1;
  const auto before=scratch.capacity_growths;
  scratch.begin(parallel?n:0);
  auto& jobs=scratch.jobs;auto& starts=scratch.starts;auto& widths=scratch.widths;
  bnpmccr_timing::count("speed3_interval_scratch_batches",1);
  bnpmccr_timing::count("speed3_interval_capacity_growths",scratch.capacity_growths-before);
  std::uint64_t reused=0,prepared_reused=0;
  {
    bnpmccr_timing::Scope timer("opt11_interval_prepare");
    for(arma::uword i=0;i<n;++i) {
      if((i&1023U)==0)Rcpp::checkUserInterrupt();
      if(current && equal_bits(lower[i],(*oldlower)[i]) && equal_bits(upper[i],(*oldupper)[i])) {
        out[i]=(*current)[i];++reused;continue;
      }
      bool eligible=false,screened=false;long double a=0,b=0,width=0;
      if(parallel && std::isfinite(lower[i]) && std::isfinite(upper[i])) {
        bnpmccr_c4::validate_interval(lower[i],upper[i],means[i],sds[i]);
        a=(static_cast<long double>(lower[i])-means[i])/sds[i];
        b=(static_cast<long double>(upper[i])-means[i])/sds[i];
        screened=true;
        width=(static_cast<long double>(upper[i])-lower[i])/sds[i];
        const long double peak=a>=0?a:(b<=0?b:0);
        eligible=std::isfinite(a)&&std::isfinite(b)&&std::isfinite(width)&&width>0&&width*(std::fabs(peak)+width/2)<=1;
      }
      if(eligible){jobs.push_back(i);starts.push_back(a);widths.push_back(width);}
      else if(screened && batch.speed7_mode!=bnpmccr_speed7::OFF) {
        out[i]=batch.prepared_wide(a,b); ++prepared_reused;
      } else out[i]=batch.value(lower[i],upper[i],means[i],sds[i]);
    }
  }
  const int nt=jobs.size()>=256?available_threads(requested):1;
  std::vector<bnpmccr_opt10::QuadratureStats> stats(nt);
  auto& success=scratch.success;success.assign(jobs.size(),0);
  double* target=out.memptr();const bool fast=qmode!=bnpmccr_opt10::OFF;
  const bool paired=fast && batch.speed7_mode!=bnpmccr_speed7::OFF;
  auto worker=[&](std::ptrdiff_t j,bnpmccr_opt10::QuadratureStats& counts) noexcept {
    return paired?bnpmccr_speed7::paired_integral(starts[j],widths[j],target[jobs[j]],counts):
      quadrature_worker(starts[j],widths[j],fast,target[jobs[j]],counts);
  };
  {
    bnpmccr_timing::Scope timer("opt11_parallel_quadrature");
// Each worker accumulates in its own stack object. The old implementation
    // updated adjacent 56-byte counters at EVERY quadrature node, which can
    // cause cache-line contention. Output arithmetic and row ownership are unchanged.
#ifdef _OPENMP
#pragma omp parallel num_threads(nt) if(nt>1)
    {
      const int thread=omp_get_thread_num();
      bnpmccr_opt10::QuadratureStats private_stats;
#pragma omp for schedule(static)
      for(std::ptrdiff_t j=0;j<static_cast<std::ptrdiff_t>(jobs.size());++j)
        success[j]=worker(j,private_stats)?1:0;
      stats[thread]=private_stats;
    }
#else
    bnpmccr_opt10::QuadratureStats private_stats;
    for(std::ptrdiff_t j=0;j<static_cast<std::ptrdiff_t>(jobs.size());++j)
      success[j]=worker(j,private_stats)?1:0;
    stats[0]=private_stats;
#endif
  }
  // All R errors, verification, counters and interrupts happen after the join.
  for(std::size_t j=0;j<jobs.size();++j)if(!success[j]) {
    const auto i=jobs[j];out[i]=batch.value(lower[i],upper[i],means[i],sds[i]);
    Rcpp::stop("OPT11 quadrature worker could not represent a result; original path was rechecked.");
  }
  batch.rows+=jobs.size();batch.quadrature+=jobs.size();
  for(const auto& s:stats){batch.opt10_stats.rows+=s.rows;batch.opt10_stats.polynomial_nodes+=s.polynomial_nodes;batch.opt10_stats.libm_nodes+=s.libm_nodes;}
  if(mode==VERIFY || batch.speed7_mode==bnpmccr_speed7::VERIFY) {
    bnpmccr_timing::Scope timer("opt11_interval_verification");
    bnpmccr_opt8::IntervalBatch ref(oldmode,qmode,bnpmccr_speed7::OFF);
    for(arma::uword i=0;i<n;++i) {
      const double expected=current && equal_bits(lower[i],(*oldlower)[i]) && equal_bits(upper[i],(*oldupper)[i])?
        (*current)[i]:ref.value(lower[i],upper[i],means[i],sds[i]);
      if(!equal_bits(out[i],expected))Rcpp::stop("OPT11 serial/parallel interval values are not bit-identical.");
    }
    if(mode==VERIFY) bnpmccr_timing::count("opt11_interval_verified_rows",n);
    if(batch.speed7_mode==bnpmccr_speed7::VERIFY)
      bnpmccr_timing::count("speed7_interval_verified_rows",n);
  }
  if(batch.speed7_mode!=bnpmccr_speed7::OFF) {
    bnpmccr_timing::count("speed7_preflight_rows_reused",prepared_reused);
    if(paired) bnpmccr_timing::count("speed7_paired_quadrature_rows",jobs.size());
  }
  bnpmccr_timing::count("opt9_equal_interval_rows_reused",reused);
  bnpmccr_timing::count("opt11_parallel_quadrature_rows",nt>1?jobs.size():0);
  bnpmccr_timing::count("opt11_serial_quadrature_rows",nt==1?jobs.size():0);
  bnpmccr_timing::count("opt11_parallel_batches",nt>1?1:0);
  Rcpp::checkUserInterrupt();return out;
}

// Public/native call signature retained; the final scratch argument is optional.
inline arma::mat interval_vector(const arma::vec& lower,const arma::vec& upper,
    const arma::vec& means,const arma::vec& sds,bnpmccr_opt8::Mode oldmode,
    Mode mode,int requested,const arma::vec* oldlower=nullptr,
    const arma::vec* oldupper=nullptr,const arma::vec* current=nullptr,
    bnpmccr_opt10::Mode qmode=bnpmccr_opt10::mode_from_R("intervals"),
    bnpmccr_speed3::IntervalScratch* scratch=nullptr) {
  const auto speed=bnpmccr_speed3::mode_from_R("intervals");
  if(speed==bnpmccr_speed3::OFF)
    return interval_vector_reference(lower,upper,means,sds,oldmode,mode,requested,oldlower,oldupper,current,qmode);
  arma::mat out=interval_vector_prepared(lower,upper,means,sds,oldmode,mode,requested,oldlower,oldupper,current,qmode,scratch);
  if(speed==bnpmccr_speed3::VERIFY) {
    const arma::mat ref=interval_vector_reference(lower,upper,means,sds,oldmode,mode,requested,oldlower,oldupper,current,qmode);
    if(out.n_rows!=ref.n_rows || out.n_cols!=ref.n_cols ||
       !bnpmccr_speed3::same_bytes(out.memptr(),ref.memptr(),out.n_elem))
      Rcpp::stop("SPEED3 interval workspace/private-counter result differs from SPEED2.");
    bnpmccr_timing::count("speed3_interval_verified_rows",out.n_elem);
  }
  return out;
}

}
#endif
