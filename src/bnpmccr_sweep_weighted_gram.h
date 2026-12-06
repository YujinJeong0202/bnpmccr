#ifndef BNPMCCR_SWEEP_WEIGHTED_GRAM_OPT3A_H
#define BNPMCCR_SWEEP_WEIGHTED_GRAM_OPT3A_H

// OPT3-A, on top of corrected OPT2 (+ the include-order compile fix).
// This is CALL-LOCAL: the design, Rh and sigma_scale must not change while it
// exists. It never owns or changes an MCMC state, RNG, prior, or factorization.
//
// Adapted from the ordered-pair reuse idea in the supplied optimized-v9
// sweep_weighted_gram.h. The production path here is SERIAL. The original
// selected-matrix product is retained for OFF/VERIFY and tiny/wide cases.
// DGEMM(1,1,n) is algebraically equivalent to the selected-matrix product,
// but its rounding is BLAS-dependent. VERIFY checks EVERY requested precision
// bit-for-bit. FAST must be enabled only after local equivalence tests; those
// tests do not prove equality for all future matrices/platforms.
#include <RcppArmadillo.h>
#include <cstring>
#include <limits>
#include <stdexcept>
#include <vector>
#include "bnpmccr_opt10_mode.h"
#include "bnpmccr_opt10_gram_kernel.h"
#include <algorithm>
#include "bnpmccr_block_timing.h"

namespace bnpmccr_opt3a {

enum Mode { OFF = 0, VERIFY = 1, FAST = 2 };
inline const char* version() { return "corrected_weighted_gram_opt3a_v1"; }

inline bool same_bits(const arma::mat& x, const arma::mat& y) {
  return x.n_rows == y.n_rows && x.n_cols == y.n_cols &&
    (x.n_elem == 0 || std::memcmp(x.memptr(), y.memptr(),
      static_cast<std::size_t>(x.n_elem) * sizeof(double)) == 0);
}

struct Counters {
  std::size_t requests = 0;
  std::size_t reference_requests = 0;
  std::size_t tiny_or_wide_fallbacks = 0;
  std::size_t checked_requests = 0;
  std::size_t mismatched_requests = 0;
  std::size_t ordered_pair_misses = 0;
  std::size_t ordered_pair_hits = 0;
  std::size_t weighted_columns = 0;
};

class SweepWeightedGram {
  const arma::mat& design_;
  const arma::vec& weights_;
  const double scale_;
  const Mode mode_;
  const bool eligible_;
  arma::mat weighted_;
  arma::mat values_;
  std::vector<unsigned char> column_ready_;
  std::vector<unsigned char> pair_ready_;
  Counters counts_;
  bnpmccr_opt10::Mode opt10_mode_;
  std::uint64_t block_calls_=0,block_pairs_=0,scalar_calls_=0,verified_pairs_=0;
  double max_abs_error_=0,max_scaled_error_=0;

  // Misses with the same row set are evaluated as small column tiles.
  // Only pairs actually requested by this candidate are computed. Both
  // ordered directions are retained; scale is applied to each completed sum.
  // Four-lane sums differ in rounding from GEMM(1,1,n), never in weights.
  // No n-by-d packing, dense full-Gram preparation or cross-sweep reuse.
  arma::mat grouped_precision(const arma::uvec& indices,const arma::mat& prior) {
    bnpmccr_timing::Scope timer("opt10_weighted_grouped");
    struct Group { std::vector<arma::uword> rows,cols; };
    std::vector<Group> groups;
    for(arma::uword j=0;j<indices.n_elem;++j) {
      const arma::uword col=indices[j];
      if(!column_ready_[col]) {
        weighted_.col(col)=design_.col(col);weighted_.col(col)%=weights_;
        column_ready_[col]=1;++counts_.weighted_columns;
      }
      std::vector<arma::uword> missing;
      for(arma::uword i=0;i<indices.n_elem;++i) {
        const auto row=indices[i],slot=col*design_.n_cols+row;
        if(pair_ready_[slot]) ++counts_.ordered_pair_hits;
        else if(std::find(missing.begin(),missing.end(),row)==missing.end()) missing.push_back(row);
      }
      if(missing.empty()) continue;
      auto it=std::find_if(groups.begin(),groups.end(),[&](const Group& g){return g.rows==missing;});
      if(it==groups.end()) {Group g;g.rows=std::move(missing);g.cols.push_back(col);groups.push_back(std::move(g));}
      else if(std::find(it->cols.begin(),it->cols.end(),col)==it->cols.end()) it->cols.push_back(col);
    }
    const char trans='T',normal='N';
    const arma::blas_int n=static_cast<arma::blas_int>(design_.n_rows),one=1;
    const double zero=0.;
    for(const auto& group:groups) {
      const arma::uword nr=group.rows.size(),nc=group.cols.size();
      const bool blocked=scale_!=0.;
      arma::mat block(nr,nc);
      if(blocked) {
        bnpmccr_timing::Scope multiply("opt10_weighted_tiled_products");
        for(arma::uword j=0;j<nc;++j) {
          const double* b=weighted_.colptr(group.cols[j]);arma::uword i=0;
          for(;i+3<nr;i+=4) {
            double out[4];
            bnpmccr_opt10::dot_four_columns(design_.colptr(group.rows[i]),design_.colptr(group.rows[i+1]),
              design_.colptr(group.rows[i+2]),design_.colptr(group.rows[i+3]),b,design_.n_rows,out);
            for(int q=0;q<4;++q) block(i+q,j)=scale_*out[q];
          }
          for(;i<nr;++i) block(i,j)=scale_*bnpmccr_opt10::dot_four_lanes(design_.colptr(group.rows[i]),b,design_.n_rows);
        }
        ++block_calls_;block_pairs_+=nr*nc;
      }
      for(arma::uword j=0;j<nc;++j) for(arma::uword i=0;i<nr;++i) {
        const auto row=group.rows[i],col=group.cols[j];
        double value=blocked?block(i,j):0.;
        if(!blocked || !std::isfinite(value)) {
          arma::blas::gemm<double>(&trans,&normal,&one,&one,&n,&scale_,
            design_.colptr(row),&n,weighted_.colptr(col),&n,&zero,&value,&one);
          ++scalar_calls_;
        } else if(opt10_mode_==bnpmccr_opt10::VERIFY) {
          double ref;
          arma::blas::gemm<double>(&trans,&normal,&one,&one,&n,&scale_,
            design_.colptr(row),&n,weighted_.colptr(col),&n,&zero,&ref,&one);
          long double magnitude=0;
          for(arma::uword k=0;k<design_.n_rows;++k)
            magnitude+=std::fabs(static_cast<long double>(design_(k,row))*weighted_(k,col));
          magnitude*=std::fabs(static_cast<long double>(scale_));
          const double err=std::abs(value-ref);
          const double scaled=static_cast<double>(static_cast<long double>(err)/(1+magnitude));
          if(!std::isfinite(ref) || !std::isfinite(value) || scaled>5e-13)
            Rcpp::stop("OPT10 tiled weighted Gram exceeds the ordered-pair error tolerance.");
          ++verified_pairs_;max_abs_error_=std::max(max_abs_error_,err);
          max_scaled_error_=std::max(max_scaled_error_,scaled);
        }
        values_(row,col)=value;pair_ready_[col*design_.n_cols+row]=1;
        ++counts_.ordered_pair_misses;
      }
    }
    arma::mat gram(indices.n_elem,indices.n_elem);
    for(arma::uword j=0;j<indices.n_elem;++j) for(arma::uword i=0;i<indices.n_elem;++i)
      gram(i,j)=values_(indices[i],indices[j]);
    return gram+prior;
  }

  static bool eligible(const arma::mat& W, Mode mode) {
    // Bound the extra n*p workspace (64 MiB), pair table (< 9 MiB) and
    // dimensions passed to this BLAS interface. Tiny matrix kernels can have
    // a different summation order, so leave them on the original expression.
    const std::size_t max_bytes = 64u * 1024u * 1024u;
    return mode != OFF && W.n_rows > 4 && W.n_cols >= 2 && W.n_cols <= 1024 &&
      W.n_rows <= static_cast<arma::uword>(std::numeric_limits<arma::blas_int>::max()) &&
      W.n_rows <= max_bytes / sizeof(double) / W.n_cols;
  }

  arma::mat reference(const arma::mat& selected, const arma::mat& prior) {
    ++counts_.reference_requests;
    arma::mat W_weighted = selected;
    W_weighted.each_col() %= weights_;
    // Keep the BASELINE expression (including its scale placement) intact.
    arma::mat Sigma = scale_ * (selected.t() * W_weighted) + prior;
    return Sigma;
  }

public:
  SweepWeightedGram(const arma::mat& W, const arma::vec& weights,
                    double scale, Mode mode,
                    bnpmccr_opt10::Mode opt10_mode=bnpmccr_opt10::mode_from_R("gram"))
    : design_(W), weights_(weights), scale_(scale), mode_(mode),
      eligible_(eligible(W, mode)),
      weighted_(eligible_ ? W.n_rows : 0, eligible_ ? W.n_cols : 0),
      values_(eligible_ ? W.n_cols : 0, eligible_ ? W.n_cols : 0),
      column_ready_(eligible_ ? W.n_cols : 0, 0),
      pair_ready_(eligible_ ? W.n_cols * W.n_cols : 0, 0), opt10_mode_(opt10_mode) {
    if (mode != OFF && mode != VERIFY && mode != FAST)
      throw std::invalid_argument("OPT3-A mode must be OFF, VERIFY or FAST.");
    if (weights.n_elem != W.n_rows)
      throw std::invalid_argument("OPT3-A weight length must match design rows.");
  }

  ~SweepWeightedGram() noexcept {
    if(opt10_mode_==bnpmccr_opt10::OFF) return;
    try {
      bnpmccr_timing::count("opt10_weighted_tile_groups",block_calls_);
      bnpmccr_timing::count("opt10_weighted_tiled_pairs",block_pairs_);
      bnpmccr_timing::count("opt10_weighted_scalar_calls",scalar_calls_);
      bnpmccr_timing::count("opt10_weighted_verified_pairs",verified_pairs_);
      auto& state=bnpmccr_timing::state();
      if(state.enabled && state.running) {
        state.counters["opt10_weighted_max_abs_error"]=std::max(state.counters["opt10_weighted_max_abs_error"],max_abs_error_);
        state.counters["opt10_weighted_max_scaled_error"]=std::max(state.counters["opt10_weighted_max_scaled_error"],max_scaled_error_);
      }
    } catch(...) {bnpmccr_timing::state().valid=false;}
  }
  const Counters& counters() const { return counts_; }
  bool enabled_for_dimensions() const { return eligible_; }

  // SPEED6: copy existing products only. No new dot products or cache misses.
  bool copy_ready_weighted(const arma::uvec& indices, arma::mat& out) const {
    if (!eligible_) return false;
    for (arma::uword j=0;j<indices.n_elem;++j)
      if (indices[j]>=column_ready_.size() || !column_ready_[indices[j]]) return false;
    out=weighted_.cols(indices);
    return true;
  }


  arma::mat precision(const arma::uvec& indices, const arma::mat& selected,
                      const arma::mat& prior) {
    ++counts_.requests;
    if (selected.n_rows != design_.n_rows || selected.n_cols != indices.n_elem ||
        prior.n_rows != indices.n_elem || prior.n_cols != indices.n_elem ||
        (indices.n_elem && indices.max() >= design_.n_cols))
      throw std::invalid_argument("OPT3-A selected-design/prior dimensions are inconsistent.");
    if (!eligible_ || indices.n_elem < 2) {
      if (mode_ != OFF) ++counts_.tiny_or_wide_fallbacks;
      return reference(selected, prior);
    }

    if(opt10_mode_!=bnpmccr_opt10::OFF && mode_==FAST)
      return grouped_precision(indices,prior);

    const char trans = 'T', normal = 'N';
    const arma::blas_int one = 1, n = static_cast<arma::blas_int>(design_.n_rows);
    const double zero = 0.0;
    arma::mat gram(indices.n_elem, indices.n_elem);
    for (arma::uword j = 0; j < indices.n_elem; ++j) {
      const arma::uword col = indices[j];
      if (!column_ready_[col]) {
        // Same elementwise multiplication as W_weighted.each_col() %= Rh.
        weighted_.col(col) = design_.col(col);
        weighted_.col(col) %= weights_;
        column_ready_[col] = 1;
        ++counts_.weighted_columns;
      }
      for (arma::uword i = 0; i < indices.n_elem; ++i) {
        const arma::uword row = indices[i];
        const arma::uword slot = col * design_.n_cols + row;
        if (!pair_ready_[slot]) {
          double value;
          // Do NOT substitute dot/GEMV, symmetrize the pair cache, or move
          // scale after the dot product. Both ordered directions are retained.
          arma::blas::gemm<double>(&trans, &normal, &one, &one, &n, &scale_,
            design_.colptr(row), &n, weighted_.colptr(col), &n,
            &zero, &value, &one);
          values_(row, col) = value;
          pair_ready_[slot] = 1;
          ++counts_.ordered_pair_misses;
        } else {
          ++counts_.ordered_pair_hits;
        }
        gram(i, j) = values_(row, col);
      }
    }
    arma::mat Sigma = gram + prior;
    if (mode_ == VERIFY) {
      const arma::mat expected = reference(selected, prior);
      ++counts_.checked_requests;
      if (!same_bits(Sigma, expected)) {
        ++counts_.mismatched_requests;
        // Fail BEFORE a knot decision uses this matrix. No tolerance, silent
        // precision changes, partial acceptance, or RNG-consuming repair.
        throw std::runtime_error(
          "OPT3-A weighted precision differs bit-for-bit from the original "
          "selected-matrix expression in this BLAS environment. Set "
          "options(bnpmccr.opt3a.mode = 'off') and rerun from the same seed. "
          "Do not treat an aborted fit as a completed result.");
      }
    }
    return Sigma;
  }

  // OPT6: identical cached pair arithmetic, without an n-by-d selected copy.
  arma::mat precision_from_indices(const arma::uvec& indices,const arma::mat& prior) {
    ++counts_.requests;
    if (prior.n_rows != indices.n_elem || prior.n_cols != indices.n_elem ||
        (indices.n_elem && indices.max() >= design_.n_cols))
      throw std::invalid_argument("OPT3-A selected-design/prior dimensions are inconsistent.");
    if (!eligible_ || indices.n_elem < 2) {
      if (mode_ != OFF) ++counts_.tiny_or_wide_fallbacks;
      const arma::mat selected=design_.cols(indices);
      return reference(selected, prior);
    }

    if(opt10_mode_!=bnpmccr_opt10::OFF && mode_==FAST)
      return grouped_precision(indices,prior);

    const char trans = 'T', normal = 'N';
    const arma::blas_int one = 1, n = static_cast<arma::blas_int>(design_.n_rows);
    const double zero = 0.0;
    arma::mat gram(indices.n_elem, indices.n_elem);
    for (arma::uword j = 0; j < indices.n_elem; ++j) {
      const arma::uword col = indices[j];
      if (!column_ready_[col]) {
        // Same elementwise multiplication as W_weighted.each_col() %= Rh.
        weighted_.col(col) = design_.col(col);
        weighted_.col(col) %= weights_;
        column_ready_[col] = 1;
        ++counts_.weighted_columns;
      }
      for (arma::uword i = 0; i < indices.n_elem; ++i) {
        const arma::uword row = indices[i];
        const arma::uword slot = col * design_.n_cols + row;
        if (!pair_ready_[slot]) {
          double value;
          // Do NOT substitute dot/GEMV, symmetrize the pair cache, or move
          // scale after the dot product. Both ordered directions are retained.
          arma::blas::gemm<double>(&trans, &normal, &one, &one, &n, &scale_,
            design_.colptr(row), &n, weighted_.colptr(col), &n,
            &zero, &value, &one);
          values_(row, col) = value;
          pair_ready_[slot] = 1;
          ++counts_.ordered_pair_misses;
        } else {
          ++counts_.ordered_pair_hits;
        }
        gram(i, j) = values_(row, col);
      }
    }
    arma::mat Sigma = gram + prior;
    if (mode_ == VERIFY) {
      const arma::mat selected=design_.cols(indices);
      const arma::mat expected = reference(selected, prior);
      ++counts_.checked_requests;
      if (!same_bits(Sigma, expected)) {
        ++counts_.mismatched_requests;
        // Fail BEFORE a knot decision uses this matrix. No tolerance, silent
        // precision changes, partial acceptance, or RNG-consuming repair.
        throw std::runtime_error(
          "OPT3-A weighted precision differs bit-for-bit from the original "
          "selected-matrix expression in this BLAS environment. Set "
          "options(bnpmccr.opt3a.mode = 'off') and rerun from the same seed. "
          "Do not treat an aborted fit as a completed result.");
      }
    }
    return Sigma;
  }
};
} // namespace bnpmccr_opt3a
#endif
