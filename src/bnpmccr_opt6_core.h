#ifndef BNPMCCR_OPT6_CORE_H
#define BNPMCCR_OPT6_CORE_H
// OPT6: sufficient statistics and bordered/deleted Cholesky factors.
// This is the production core used by both Rcpp wrappers and standalone tests.
// No RNG, jitter, rank truncation, pseudo-inverse, or change to a prior is here.
#include <armadillo>
#include "bnpmccr_block_timing.h"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

namespace bnpmccr_opt6 {
enum Mode { OFF=0, VERIFY=1, FAST=2 };
inline const char* version() { return "sufficient_statistics_opt6_v1"; }
inline bool eligible(arma::uword n, arma::uword p) {
  const std::size_t cap=64u*1024u*1024u;
  return n>4 && p>0 && p<=512 && n<=cap/sizeof(double)/p;
}
inline bool close_scalar(double x,double y,double rtol=2e-8,double atol=2e-7) {
  return std::isfinite(x) && std::isfinite(y) &&
    std::abs(x-y)<=atol+rtol*std::max(std::abs(x),std::abs(y));
}
inline bool close_matrix(const arma::mat& x,const arma::mat& y,
                         double rtol=2e-8,double atol=2e-9) {
  if(x.n_rows!=y.n_rows || x.n_cols!=y.n_cols || !x.is_finite() || !y.is_finite()) return false;
  for(arma::uword i=0;i<x.n_elem;++i)
    if(std::abs(x[i]-y[i])>atol+rtol*std::max(std::abs(x[i]),std::abs(y[i]))) return false;
  return true;
}
struct Counts {
  std::uint64_t builds=0, candidates=0, additions=0, deletions=0;
  std::uint64_t refactors=0, guarded_refactors=0, checked=0;
};
// Cholesky factor of A[old + new,old + new], with the new coordinate appended.
// The caller may keep a non-sorted factor ordering: the score is permutation invariant.
inline bool chol_append(const arma::mat& U,const arma::vec& cross,double diagonal,
                        arma::mat& result) {
  const arma::uword d=U.n_rows;
  if(U.n_cols!=d || cross.n_elem!=d || !std::isfinite(diagonal)) return false;
  arma::vec v;
  if(!arma::solve(v,arma::trimatl(U.t()),cross,
                 arma::solve_opts::fast+arma::solve_opts::no_approx) || !v.is_finite()) return false;
  const double vv=arma::dot(v,v), pivot=diagonal-vv;
  const double guard=512*std::numeric_limits<double>::epsilon()*std::max(std::abs(diagonal),std::abs(vv));
  if(!std::isfinite(pivot) || pivot<=guard) return false;
  result.zeros(d+1,d+1);
  if(d) {result.submat(0,0,d-1,d-1)=U;result.submat(0,d,d-1,d)=v;}
  result(d,d)=std::sqrt(pivot);
  return result.is_finite();
}
// Delete one coordinate from U'U. Givens rotations restore upper triangularity.
inline bool chol_delete(const arma::mat& U,arma::uword where,arma::mat& result) {
  const arma::uword d=U.n_rows;
  if(U.n_cols!=d || where>=d || d<=1) return false;
  arma::mat work=U;work.shed_col(where);
  for(arma::uword k=where;k+1<d;++k) {
    const double a=work(k,k),b=work(k+1,k),r=std::hypot(a,b);
    if(!std::isfinite(r) || r<=0) return false;
    const double c=a/r,s=b/r;
    for(arma::uword j=k;j<d-1;++j) {
      const double x=work(k,j),y=work(k+1,j);
      work(k,j)=c*x+s*y;work(k+1,j)=-s*x+c*y;
    }
    work(k,k)=r;work(k+1,k)=0;
  }
  work.shed_row(d-1);result=std::move(work);
  return result.is_finite() && arma::all(result.diag()>0);
}
struct KnotScore {
  arma::uvec order;
  arma::mat posterior,prior; // Upper factors, same coordinate ordering.
  double logdet=0,quad=0,logdet_prior=0;
  unsigned depth=0;
};
// Only small selected matrices are accepted here. The caller retains OPT3's
// lazy ordered-pair Gram cache; no full p-by-p likelihood Gram is forced.
class SelectedKnotSystem {
public:
  Counts counts;
  KnotScore score(const arma::uvec& indices,arma::mat precision,arma::mat prior,
                  const arma::vec& rhs,const KnotScore* previous=nullptr) {
    bnpmccr_timing::Scope timer("knot_factors");
    ++counts.candidates;
    const arma::uword d=indices.n_elem;
    if(!d || arma::uvec(arma::unique(indices)).n_elem!=d ||
       precision.n_rows!=d || precision.n_cols!=d || prior.n_rows!=d || prior.n_cols!=d || rhs.n_elem!=d ||
       !precision.is_finite() || !prior.is_finite() || !rhs.is_finite())
      throw std::invalid_argument("OPT6 invalid selected Gaussian system.");
    precision=0.5*(precision+precision.t());prior=0.5*(prior+prior.t());
    KnotScore out;bool updated=false,attempted=false;int update_kind=0;
    if(previous && previous->depth<12) {
      bnpmccr_timing::Scope timer("knot_factor_update_attempt");
      const arma::uvec& old=previous->order;
      if(d==old.n_elem+1) {
        arma::uword added=d;unsigned number=0;
        for(arma::uword j=0;j<d;++j) if(!arma::any(old==indices[j])) {added=j;++number;}
        arma::uvec map(old.n_elem);bool valid=number==1;
        for(arma::uword j=0;j<old.n_elem;++j) {
          arma::uvec at=arma::find(indices==old[j]);if(at.n_elem!=1){valid=false;break;}map[j]=at[0];
        }
        if(valid) {
          attempted=true;
          arma::vec cp=arma::vec(precision.col(added)).elem(map),cr=arma::vec(prior.col(added)).elem(map);
          updated=chol_append(previous->posterior,cp,precision(added,added),out.posterior) &&
            chol_append(previous->prior,cr,prior(added,added),out.prior);
          if(updated) {out.order.set_size(d);out.order.head(old.n_elem)=old;out.order[d-1]=indices[added];update_kind=1;}
        }
      } else if(d+1==old.n_elem) {
        arma::uword removed=old.n_elem;unsigned number=0;
        for(arma::uword j=0;j<old.n_elem;++j) if(!arma::any(indices==old[j])) {removed=j;++number;}
        bool valid=number==1;
        for(arma::uword v:indices) valid=valid && arma::any(old==v);
        if(valid) {
          attempted=true;
          updated=chol_delete(previous->posterior,removed,out.posterior) &&
            chol_delete(previous->prior,removed,out.prior);
          if(updated) {out.order=old;out.order.shed_row(removed);update_kind=-1;}
        }
      }
    }
    if(updated) {
      // Triangular condition estimation costs O(d^2). In ill-conditioned
      // candidates, refactor the ORIGINAL selected matrices rather than
      // accepting accumulated update error or changing the model support.
      const double a=arma::rcond(arma::trimatu(out.posterior));
      const double b=arma::rcond(arma::trimatu(out.prior));
      if(!std::isfinite(a) || !std::isfinite(b) || a<1e-3 || b<1e-3) updated=false;
    }
    if(!updated) {
      bnpmccr_timing::Scope timer("knot_full_refactor");
      ++counts.refactors;if(attempted)++counts.guarded_refactors;
      out.order=indices;arma::mat L;
      // Same lower-Cholesky expression as the OPT5 score calculation.
      if(!arma::chol(L,precision,"lower"))
        throw std::runtime_error("OPT6 marginal posterior is not SPD; no ridge fallback.");
      out.posterior=L.t();
      // Keep the original prior logdet routine on this reference arithmetic path.
      out.logdet_prior=arma::log_det_sympd(prior);
      if(!arma::chol(out.prior,prior))
        throw std::runtime_error("OPT6 marginal prior is not SPD; no ridge fallback.");
      out.depth=0;
    } else {
      if(update_kind==1)++counts.additions;else if(update_kind==-1)++counts.deletions;
      out.depth=previous->depth+1;
      out.logdet_prior=2*arma::sum(arma::log(out.prior.diag()));
    }
    arma::uvec map(d);
    for(arma::uword j=0;j<d;++j) {arma::uvec at=arma::find(indices==out.order[j]);map[j]=at[0];}
    arma::vec y=arma::solve(arma::trimatl(out.posterior.t()),rhs.elem(map));
    out.logdet=2*arma::sum(arma::log(out.posterior.diag()));out.quad=arma::dot(y,y);
    if(!std::isfinite(out.logdet) || !std::isfinite(out.logdet_prior) || !std::isfinite(out.quad))
      throw std::runtime_error("OPT6 nonfinite marginal score.");
    return out;
  }
};
} // namespace bnpmccr_opt6
#endif
