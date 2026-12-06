#ifndef BNPMCCR_PSBP_CORE_H
#define BNPMCCR_PSBP_CORE_H

// Actual production linear-algebra/update core. This header is also compiled
// by the standalone tests. RNG is injected: the package wrapper uses Rmath,
// whereas the standalone test uses std::random (not an R/Rcpp runtime test).
#include <armadillo>
#include "bnpmccr_knot_prior.h"
#include <string>
#include <memory>
#include "bnpmccr_exact_cache.h"
#include "bnpmccr_opt4_core.h"
#include "bnpmccr_opt6_core.h"

namespace bnpmccr_psbp {
inline arma::uvec included(const arma::vec& gamma) {
  if (!gamma.is_finite() || gamma.n_elem < 1 || gamma[0] != 1.0)
    throw std::invalid_argument("PSBP linear basis must be included.");
  for (arma::uword j=0; j<gamma.n_elem; ++j)
    if (gamma[j] != 0.0 && gamma[j] != 1.0)
      throw std::invalid_argument("PSBP indicators must be 0 or 1.");
  return arma::find(gamma == 1.0);
}
struct Basis {
  arma::mat full;
  arma::mat upper;
  arma::vec scales;
  mutable std::shared_ptr<bnpmccr_opt2::Factors> factor_cache;
  mutable bnpmccr_opt4::Whitening whitening_cache;
  // OPT6 caches only functions of this owned, immutable full design.
  mutable arma::mat orthogonal, orthogonal_gram;
  mutable arma::vec orthogonal_sum;
  mutable bnpmccr_opt2::Factors projection_factors;
  explicit Basis(const arma::mat& B, bool memoize=false, bool keep_orthogonal=false): full(B) {
    if (memoize) factor_cache=std::make_shared<bnpmccr_opt2::Factors>();
    if (!B.is_finite() || B.n_cols < 1 || B.n_rows < B.n_cols)
      throw std::invalid_argument("PSBP full basis must be finite, nonempty, and full column rank.");
    scales.set_size(B.n_cols);
    arma::mat scaled = B;
    for (arma::uword j=0; j<B.n_cols; ++j) {
      scales[j] = arma::norm(B.col(j), 2);
      if (!std::isfinite(scales[j]) || scales[j] <= 0.0)
        throw std::invalid_argument("PSBP full basis has a zero/nonfinite column.");
      scaled.col(j) /= scales[j];
    }
    arma::mat Q;
    if (!arma::qr_econ(Q, upper, scaled) || !upper.is_finite())
      throw std::runtime_error("PSBP full-basis QR decomposition failed.");
    // No ridge, dropping candidate knots, or pseudo-inverse is used. If this
    // conservative numerical rank check fails, the requested inverse-Gram
    // prior cannot be safely represented: stop and inspect the design.
    const double tol = 64.0 * std::numeric_limits<double>::epsilon() *
      std::max(B.n_rows, B.n_cols);
    if (arma::any(arma::abs(upper.diag()) <= tol))
      throw std::runtime_error("PSBP full basis is numerically rank deficient; no prior or knot support was altered.");
    if(keep_orthogonal && bnpmccr_opt6::eligible(B.n_rows,B.n_cols)) orthogonal=std::move(Q);
  }
  void prepare_orthogonal() const {
    if(orthogonal.n_elem==0) {
      arma::mat scaled=full;
      for(arma::uword j=0;j<scaled.n_cols;++j) scaled.col(j)/=scales[j];
      arma::mat q,r;
      if(!arma::qr_econ(q,r,scaled) || !q.is_finite() || !bnpmccr_opt2::same_matrix(r,upper))
        throw std::runtime_error("OPT6 cannot reproduce the existing full-design QR; use opt6.mode='off'.");
      orthogonal=std::move(q);
    }
    if(orthogonal_gram.n_elem==0) {
      orthogonal_gram=orthogonal.t()*orthogonal;
      orthogonal_sum=arma::sum(orthogonal,0).t();
    }
  }
  arma::mat projected_factor(const arma::uvec& idx) const {
    if(!idx.n_elem || idx.max()>=full.n_cols)
      throw std::invalid_argument("Invalid selected PSBP basis indices.");
    return projection_factors.get(idx,[&]() {
      // SAME selected full-design QR as factor_uncached(). Keep its Q as well
      // as T, avoiding normal equations in the ill-conditioned spline basis.
      arma::mat q,T;arma::mat columns=upper.cols(idx);
      if(!arma::qr_econ(q,T,columns)) throw std::runtime_error("OPT6 selected PSBP QR failed.");
      for(arma::uword j=0;j<idx.n_elem;++j) T.col(j)*=scales[idx[j]];
      if(!q.is_finite() || !T.is_finite() || arma::any(T.diag()==0))
        throw std::runtime_error("OPT6 invalid selected PSBP factor.");
      arma::mat packed(q.n_rows+T.n_rows,idx.n_elem);
      packed.rows(0,q.n_rows-1)=q;packed.rows(q.n_rows,packed.n_rows-1)=T;
      return packed;
    });
  }
  arma::mat factor_uncached(const arma::uvec& idx) const {
    if (idx.n_elem < 1 || idx.max() >= full.n_cols)
      throw std::invalid_argument("Invalid selected PSBP basis indices.");
    // If B = Q * upper * diag(scales), a QR of upper[,idx] provides
    // T with T' T = B[,idx]' B[,idx], without forming the Gram matrix.
    arma::mat q, T;
    arma::mat columns = upper.cols(idx);
    if (!arma::qr_econ(q, T, columns))
      throw std::runtime_error("PSBP selected-basis QR failed.");
    for (arma::uword j=0; j<idx.n_elem; ++j) T.col(j) *= scales[idx[j]];
    if (!T.is_finite() || arma::any(T.diag() == 0.0))
      throw std::runtime_error("Invalid PSBP prior factor.");
    return T;
  }
  arma::mat factor(const arma::uvec& idx) const {
    if (!factor_cache) return factor_uncached(idx);
    return factor_cache->get(idx,[&](){return factor_uncached(idx);});
  }
};
// One owner per fit. Exact input validation prevents stale reuse in direct calls
// and if a caller changes the basis without starting a new fit.
struct BasisCache {
  std::shared_ptr<Basis> value;
  std::uint64_t hits=0, misses=0;
  const Basis& get(const arma::mat& B, bool keep_orthogonal=false) {
    if (value && bnpmccr_opt2::same_matrix(value->full,B)) {++hits;return *value;}
    ++misses;
    std::shared_ptr<Basis> next=std::make_shared<Basis>(B,true,keep_orthogonal);
    value=next;return *value;
  }
};
inline arma::vec solve_upper_vec(const arma::mat& T, const arma::vec& x) {
  arma::vec out;
  if (!arma::solve(out, arma::trimatu(T), x, arma::solve_opts::fast + arma::solve_opts::no_approx) || !out.is_finite())
    throw std::runtime_error("PSBP triangular solve failed.");
  return out;
}
struct Conditional {
  arma::uvec idx;
  arma::mat T;
  arma::mat chol_upper;
  arma::vec whitened_mean;
  double sqrtg;
  double log_marginal;
};
inline Conditional conditional(const Basis& basis, const arma::vec& gamma,
                               double g, const arma::uvec& rows,
                               const arma::vec& z,
                               bnpmccr_opt4::Mode opt4_mode=bnpmccr_opt4::OFF,
                               bool cache_full_rows=false) {
  if (!std::isfinite(g) || g <= 0.0 || rows.n_elem != z.n_elem || !z.is_finite() ||
      (rows.n_elem && rows.max() >= basis.full.n_rows))
    throw std::invalid_argument("Invalid PSBP Gaussian conditional input.");
  Conditional out;
  out.idx = included(gamma);
  if (gamma.n_elem != basis.full.n_cols)
    throw std::invalid_argument("PSBP gamma/basis dimension mismatch.");
  out.T = basis.factor(out.idx);
  out.sqrtg = std::sqrt(g);
  arma::mat X(rows.n_elem, out.idx.n_elem + 1, arma::fill::ones);
  if (rows.n_elem) {
    auto compute_whitening = [&]() {
      arma::mat reached = basis.full.submat(rows, out.idx);
      arma::mat value;
      if (!arma::solve(value, arma::trimatl(out.T.t()), reached.t(),
                       arma::solve_opts::fast + arma::solve_opts::no_approx))
        throw std::runtime_error("PSBP prior whitening failed.");
      return value;
    };
    const bool eligible=cache_full_rows && opt4_mode!=bnpmccr_opt4::OFF &&
      bnpmccr_opt4::all_ordered_rows(rows,basis.full.n_rows);
    arma::mat whitened_transpose=eligible ?
      basis.whitening_cache.get(out.idx,compute_whitening,opt4_mode) : compute_whitening();
    X.cols(1, out.idx.n_elem) = out.sqrtg * whitened_transpose.t();
  }
  // alpha ~ N(0,1), beta = sqrt(g)*T^{-1}v, v ~ N(0,I).
  // The original normalized Gaussian prior is now an identity precision.
  arma::mat precision = arma::eye(out.idx.n_elem+1, out.idx.n_elem+1) + X.t()*X;
  precision = 0.5*(precision + precision.t());
  if (!precision.is_finite() || !arma::chol(out.chol_upper, precision))
    throw std::runtime_error("PSBP posterior Cholesky failed; no zero/ridge fallback.");
  arma::vec b = X.t()*z;
  arma::vec y;
  if (!arma::solve(y, arma::trimatl(out.chol_upper.t()), b, arma::solve_opts::fast + arma::solve_opts::no_approx))
    throw std::runtime_error("PSBP conditional-mean solve failed.");
  out.whitened_mean = solve_upper_vec(out.chol_upper, y);
  // Constants independent of gamma are omitted: -z'z/2 - n_h log(2*pi)/2.
  out.log_marginal = -arma::sum(arma::log(out.chol_upper.diag())) + 0.5*arma::dot(y,y);
  if (!std::isfinite(out.log_marginal))
    throw std::runtime_error("PSBP collapsed log likelihood overflow.");
  return out;
}
// One reached set / stick. g and knot masks are NOT part of these statistics.
// Q comes from the FULL design's QR, never a reached-design prior.
struct StickStatistics {
  arma::mat gram;
  arma::vec sum,rhs;
  double n,zsum;
  StickStatistics(const Basis& basis,const arma::uvec& rows,const arma::vec& z) {
    if(rows.n_elem!=z.n_elem || !z.is_finite() ||
       (rows.n_elem && rows.max()>=basis.full.n_rows))
      throw std::invalid_argument("OPT6 invalid reached-set statistics.");
    basis.prepare_orthogonal();n=static_cast<double>(rows.n_elem);zsum=arma::sum(z);
    if(bnpmccr_opt4::all_ordered_rows(rows,basis.full.n_rows)) {
      gram=basis.orthogonal_gram;sum=basis.orthogonal_sum;
      rhs=basis.orthogonal.t()*z;
    } else {
      arma::mat reached=basis.orthogonal.rows(rows);
      gram=reached.t()*reached;sum=arma::sum(reached,0).t();rhs=reached.t()*z;
    }
  }
};
inline Conditional conditional_statistics(const Basis& basis,const arma::vec& gamma,
                                          double g,const StickStatistics& stats) {
  if(!std::isfinite(g) || g<=0 || gamma.n_elem!=basis.full.n_cols)
    throw std::invalid_argument("OPT6 invalid PSBP conditional input.");
  Conditional out;out.idx=included(gamma);out.sqrtg=std::sqrt(g);
  const arma::uword p=basis.full.n_cols,d=out.idx.n_elem;
  arma::mat packed=basis.projected_factor(out.idx);
  arma::mat projection=packed.rows(0,p-1);out.T=packed.rows(p,p+d-1);
  arma::mat precision(d+1,d+1,arma::fill::zeros);
  precision(0,0)=1+stats.n;
  arma::vec cross=out.sqrtg*(projection.t()*stats.sum);
  precision.submat(1,0,d,0)=cross;precision.submat(0,1,0,d)=cross.t();
  precision.submat(1,1,d,d)=arma::eye(d,d)+g*(projection.t()*stats.gram*projection);
  precision=0.5*(precision+precision.t());
  if(!precision.is_finite() || !arma::chol(out.chol_upper,precision))
    throw std::runtime_error("OPT6 PSBP Cholesky failed; no jitter or prior change.");
  arma::vec b(d+1);b[0]=stats.zsum;b.tail(d)=out.sqrtg*(projection.t()*stats.rhs);
  arma::vec y;
  if(!arma::solve(y,arma::trimatl(out.chol_upper.t()),b,
                  arma::solve_opts::fast+arma::solve_opts::no_approx))
    throw std::runtime_error("OPT6 PSBP conditional-mean solve failed.");
  out.whitened_mean=solve_upper_vec(out.chol_upper,y);
  out.log_marginal=-arma::sum(arma::log(out.chol_upper.diag()))+0.5*arma::dot(y,y);
  if(!std::isfinite(out.log_marginal)) throw std::runtime_error("OPT6 nonfinite PSBP score.");
  return out;
}
inline bool equivalent_conditional(const Conditional& value,const Conditional& ref) {
  return bnpmccr_opt2::same_matrix(value.T,ref.T) &&
    value.chol_upper.is_finite() && ref.chol_upper.is_finite() &&
    arma::norm(value.chol_upper-ref.chol_upper,"inf") <=
      2e-9+2e-8*std::max(1.0,arma::norm(ref.chol_upper,"inf")) &&
    bnpmccr_opt6::close_matrix(value.whitened_mean,ref.whitened_mean) &&
    bnpmccr_opt6::close_scalar(value.log_marginal,ref.log_marginal);
}
inline arma::vec unwhiten(const Conditional& c, const arma::vec& v) {
  arma::vec theta(v.n_elem);
  theta[0] = v[0];
  theta.tail(c.idx.n_elem) = c.sqrtg * solve_upper_vec(c.T, v.tail(c.idx.n_elem));
  if (!theta.is_finite()) throw std::runtime_error("PSBP coefficient overflow.");
  return theta;
}
inline arma::mat covariance(const Conditional& c) {
  const arma::uword d = c.idx.n_elem;
  arma::mat M(d+1,d+1,arma::fill::zeros);
  M(0,0)=1;
  arma::mat invT;
  if (!arma::solve(invT, arma::trimatu(c.T), arma::eye(d,d), arma::solve_opts::fast + arma::solve_opts::no_approx))
    throw std::runtime_error("PSBP prior covariance solve failed.");
  M.submat(1,1,d,d) = c.sqrtg*invT;
  arma::mat invU;
  if (!arma::solve(invU, arma::trimatu(c.chol_upper), arma::eye(d+1,d+1), arma::solve_opts::fast + arma::solve_opts::no_approx))
    throw std::runtime_error("PSBP posterior covariance solve failed.");
  arma::mat F = M*invU;
  return F*F.t();
}
template<class RNG> arma::vec draw_theta(const Conditional& c, RNG& rng) {
  arma::vec e(c.whitened_mean.n_elem);
  for (arma::uword j=0; j<e.n_elem; ++j) e[j] = rng.normal();
  return unwhiten(c, c.whitened_mean + solve_upper_vec(c.chol_upper,e));
}
template<class RNG> double draw_g(double shape, double rate, RNG& rng) {
  if (!std::isfinite(shape) || shape <= 0 || !std::isfinite(rate) || rate <= 0)
    throw std::runtime_error("Invalid PSBP inverse-gamma parameters.");
  const double precision = rng.gamma(shape, 1.0/rate);
  const double ans = 1.0/precision;
  if (!std::isfinite(ans) || ans <= 0)
    throw std::runtime_error("PSBP inverse-gamma draw outside floating-point range; not clamped/redrawn.");
  return ans;
}
struct State {
  arma::vec gamma, g, alpha, beta;
  arma::mat eta;
  arma::ivec reached;
  arma::ivec empty, singleton, knots;
};
template<class RNG> State update(const arma::mat& B, const arma::mat& zstar,
                                const arma::ivec& membership, int H, int p2,
                                const arma::vec& gamma, const arma::vec& g,
                                const arma::vec& alpha, const arma::vec& beta,
                                const arma::mat& eta, const arma::ivec& reached,
                                double omega, RNG& rng, BasisCache* opt2_basis_cache=nullptr,
                                bnpmccr_opt4::Mode opt4_mode=bnpmccr_opt4::OFF,
                                bnpmccr_opt6::Mode opt6_mode=bnpmccr_opt6::OFF) {
  bnpmccr_knot::require_omega(omega);
  const arma::uword n=B.n_rows;
  if (H < 1 || p2 < 1 || B.n_cols != static_cast<arma::uword>(p2) ||
      membership.n_elem != n || zstar.n_rows != n || zstar.n_cols != static_cast<arma::uword>(H-1) ||
      gamma.n_elem != static_cast<arma::uword>(H*p2) || beta.n_elem != gamma.n_elem ||
      g.n_elem != static_cast<arma::uword>(H) || alpha.n_elem != g.n_elem || reached.n_elem != g.n_elem ||
      eta.n_rows != n || eta.n_cols != static_cast<arma::uword>(H))
    throw std::invalid_argument("PSBP input dimension mismatch.");
  if (n<1) throw std::invalid_argument("PSBP requires observations in the full design.");
  for (arma::uword i=0;i<n;++i)
    if (membership[i]<1 || membership[i]>H)
      throw std::invalid_argument("PSBP membership is outside 1,...,H.");
  State out;
  // Explicit owned copies: caller state is not mutated while this update runs.
  out.gamma=gamma; out.g=g; out.alpha=alpha; out.beta=beta; out.eta=eta; out.reached=reached;
  out.empty.zeros(H-1); out.singleton.zeros(H-1); out.knots.zeros(H-1);
  if (H==1) return out; // no stick for the last residual component
  std::unique_ptr<Basis> local_basis;
  if (!opt2_basis_cache) local_basis.reset(new Basis(B,false,opt6_mode!=bnpmccr_opt6::OFF));
  const Basis& basis=opt2_basis_cache ? opt2_basis_cache->get(B,opt6_mode!=bnpmccr_opt6::OFF) : *local_basis;
  const int L=p2-1;
  for (int h=0;h<H-1;++h) {
    rng.interrupt();
    const arma::uword begin=h*p2, finish=(h+1)*p2-1;
    arma::uvec rows=arma::find(membership >= h+1);
    arma::vec current=out.gamma.subvec(begin,finish);
    included(current); // never silently repair an inconsistent incoming mask
    if (!std::isfinite(out.g[h]) || out.g[h]<=0.0)
      throw std::invalid_argument("Invalid current PSBP g.");
    out.reached[h]=static_cast<int>(rows.n_elem);
    out.empty[h]=(rows.n_elem==0);
    out.singleton[h]=(rows.n_elem==1);
    arma::vec z=arma::vec(zstar.col(h)).elem(rows);
    if (!z.is_finite()) throw std::runtime_error("Nonfinite reached PSBP stick latent.");
    // OPT1: a cache scoped to ONE stick, with g, rows and z fixed. Retain
    // the actual Conditional (not just its likelihood), so the final draw
    // uses precisely the same QR/Cholesky factors and Gaussian mean.
    std::unique_ptr<StickStatistics> statistics;
    if(opt6_mode!=bnpmccr_opt6::OFF && p2>1 &&
       bnpmccr_opt6::eligible(n,p2) && rows.n_elem>4) {
      statistics.reset(new StickStatistics(basis,rows,z));
    }
    arma::vec saved_gamma;
    std::shared_ptr<Conditional> saved_conditional;
    auto get_conditional = [&](const arma::vec& candidate) -> std::shared_ptr<Conditional> {
      if (saved_conditional && arma::all(candidate == saved_gamma))
        return saved_conditional;
      if(!statistics)
        return std::make_shared<Conditional>(conditional(basis,candidate,out.g[h],rows,z,opt4_mode,h==0));
      Conditional value;
      try {value=conditional_statistics(basis,candidate,out.g[h],*statistics);}
      catch(const std::runtime_error&) {
        // Restore the existing computation, never repair an SPD matrix.
        return std::make_shared<Conditional>(conditional(basis,candidate,out.g[h],rows,z,opt4_mode,h==0));
      }
      if(opt6_mode==bnpmccr_opt6::VERIFY) {
        const Conditional ref=conditional(basis,candidate,out.g[h],rows,z,opt4_mode,h==0);
        if(!equivalent_conditional(value,ref))
          throw std::runtime_error("OPT6 VERIFY PSBP conditional mismatch. Use opt6.mode='off'; an aborted fit is not a result.");
      }
      return std::make_shared<Conditional>(std::move(value));
    };
    if (rows.n_elem==0) {
      // No likelihood. Draw the ENTIRE block from its joint prior.
      current.zeros(); current[0]=1;
      const int J=bnpmccr_knot::draw_count(omega,L,rng);
      const std::vector<int> subset=bnpmccr_knot::draw_subset(L,J,rng);
      for (int j: subset) current[j+1]=1;
      out.g[h]=draw_g(0.5, n/2.0, rng);
    } else {
      // Collapsed Gibbs for optional knots conditional on g: integrate both
      // alpha and active beta. Rank of the REACHED design is not a restriction.
      for (int j=1;j<p2;++j) {
        arma::vec absent=current, present=current;
        absent[j]=0; present[j]=1;
        const int r=static_cast<int>(arma::accu(absent))-1; // remove linear
        const double odds=bnpmccr_knot::log_inclusion_odds(omega,L,r);
        const std::shared_ptr<Conditional> c0=get_conditional(absent);
        const std::shared_ptr<Conditional> c1=get_conditional(present);
        const double l0=c0->log_marginal;
        const double l1=c1->log_marginal;
        const double p=bnpmccr_knot::logistic(l1-l0+odds);
        current[j]=(rng.uniform()<p)?1.0:0.0;
        saved_conditional=current[j] ? c1 : c0;
        saved_gamma=current;
      }
    }
    const std::shared_ptr<Conditional> final_conditional=get_conditional(current);
    const Conditional& c=*final_conditional;
    const arma::vec theta=draw_theta(c,rng);
    out.gamma.subvec(begin,finish)=current;
    out.beta.subvec(begin,finish).zeros();
    out.alpha[h]=theta[0];
    for (arma::uword j=0;j<c.idx.n_elem;++j) out.beta[begin+c.idx[j]]=theta[j+1];
    // Recompute all n rows, including observations not currently reaching h.
    out.eta.col(h)=B*out.beta.subvec(begin,finish);
    if (!out.eta.col(h).is_finite()) throw std::runtime_error("PSBP predictor overflow.");
    out.knots[h]=static_cast<int>(c.idx.n_elem)-1;
    if (rows.n_elem>0) {
      // Dimension includes the mandatory linear coefficient, excludes alpha.
      // n here is the FULL design size, not the reached-set size.
      const double rate=(n+arma::dot(out.eta.col(h),out.eta.col(h)))/2.0;
      out.g[h]=draw_g(0.5+c.idx.n_elem/2.0,rate,rng);
    }
    // In the empty case g and beta were drawn jointly; no deterministic g reset.
  }
  return out;
}
} // namespace bnpmccr_psbp
#endif
