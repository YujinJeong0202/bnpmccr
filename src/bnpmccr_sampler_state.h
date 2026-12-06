#ifndef BNPMCCR_SAMPLER_STATE_H
#define BNPMCCR_SAMPLER_STATE_H
#include "bnpmccr_native_numeric.h"
#include "bnpmccr_knot_prior.h"
#include "bnpmccr_marginal_swap.h"
#include "bnpmccr_block_timing.h"
namespace bnpmccr_native {
struct Geometry {
  int j, block;
  Idx small, large;
  Vec projection, unit;
  double norm, gain, gap;
};
struct Mapped {
  Vec beta, indicator;
  double auxiliary, jacobian;
  bool birth;
};
struct LocalMetric {
  Idx selected, pivot;
  Mat X, U;
  std::vector<Idx> positions;
  std::vector<Mat> blocks;
  Vec scale, g;
  double minimum;
  std::string factor;
};
struct MarginState {
  Vec beta, indicator, g, eta, z, lower, upper;
  double shape;
  std::string type = "gamma";
  double reference_weight() const {
    return type == "negative binomial" ? shape / (1 + shape)
           : type == "binomial"        ? shape / 4
                                       : shape;
  }
};
struct SamplerState {
  bnpmccr_swap::State marginal_swaps;
  Idx count_guided_steps;
  Vec count_knot_seconds;
  int gamma_intercept_guided_steps = 0, gamma_intercept_swap_steps = 0;
  Vec gamma_intercept_extra_seconds;
  const int n, p, nb;
  const double omega;
  const Mat design, W, fixed;
  Mat fixed_U;
  std::map<Idx, std::shared_ptr<QR>> qr_cache;
  std::deque<Idx> qr_order;
  size_t qr_bytes = 0;
  std::map<Idx, std::shared_ptr<Geometry>> geometry_cache;
  std::deque<Idx> geometry_order;
  // W is immutable for this fit. Cache the ORIGINAL selected-block dsyrk,
  // never a submatrix of a differently sized BLAS product. g scaling remains
  // outside the cache, with the original division order on every call.
  mutable std::map<Idx,Mat> prior_gram_cache;
  mutable std::deque<Idx> prior_gram_order;
  mutable size_t prior_gram_bytes=0;
  const size_t cache_cap = 64u * 1024u * 1024u;
  int geometry_cap;
  unsigned long calls = 0, geometry_hits = 0, geometry_misses = 0;
  unsigned long binomial_calls = 0, negbin_calls = 0, count_refreshes = 0;
  unsigned long gaussian_calls = 0, binary_calls = 0, ordinal_calls = 0;
  unsigned long conjugate_refreshes = 0;
  SamplerState(const Mat &x, const Mat &w, const Mat &f, int pp, int bb, double om, int cap)
      : n(x.n_rows), p(pp), nb(bb), omega(om), design(x), W(w), fixed(f), geometry_cap(cap) {
    check_arithmetic();
    require(p > 0 && nb >= 2 && int(x.n_cols) == p * nb && int(w.n_cols) == p * (nb - 1) &&
                int(w.n_rows) == n,
            "design dimensions");
    require(x.is_finite() && w.is_finite() && f.is_finite(), "nonfinite design");
    require(chol_upper(symmetrize(f), fixed_U), "fixed prior is not positive definite");
  }
  Idx optional(int q = -1) const {
    Idx out;
    for (int b = 0; b < p; ++b)
      if (q < 0 || q == b)
        for (int j = 1; j < nb - 1; ++j)
          out.push_back(p + b * (nb - 1) + j);
    return out;
  }
  Idx counts(const Vec &indicator) const {
    require(indicator.size() == size_t(p * nb), "indicator size");
    Idx out(p, 0);
    for (int q = 0; q < p; ++q) {
      require(indicator[q] == 1 && indicator[p + q * (nb - 1)] == 1, "mandatory indicator changed");
      for (int j : optional(q)) {
        require(indicator[j] == 0 || indicator[j] == 1, "nonbinary indicator");
        out[q] += indicator[j] == 1;
      }
    }
    return out;
  }
  double knot_ratio(const Vec &prop, const Vec &cur) const {
    Idx a = counts(prop), b = counts(cur);
    Vec v(p);
    for (int q = 0; q < p; ++q)
      v[q] =
          bnpmccr_knot::log_mass(omega, nb - 2, a[q]) - bnpmccr_knot::log_mass(omega, nb - 2, b[q]);
    return sum(v);
  }
  std::shared_ptr<QR> qr(const Idx &cols) {
    auto it = qr_cache.find(cols);
    if (it != qr_cache.end())
      return it->second;
    auto z = std::make_shared<QR>(qr_factor(columns(design, cols)));
    size_t bytes = (z->Q.n_elem + z->U.n_elem + z->scales.size()) * sizeof(double) +
                   z->pivot.size() * sizeof(int);
    if (bytes <= cache_cap) {
      while (!qr_order.empty() && qr_bytes + bytes > cache_cap) {
        auto old = qr_cache.at(qr_order.front());
        qr_bytes -= (old->Q.n_elem + old->U.n_elem + old->scales.size()) * sizeof(double) +
                    old->pivot.size() * sizeof(int);
        qr_cache.erase(qr_order.front());
        qr_order.pop_front();
      }
      qr_cache[cols] = z;
      qr_order.push_back(cols);
      qr_bytes += bytes;
    }
    return z;
  }
  std::shared_ptr<Geometry> geometry(const Vec &indicator, int j) {
    counts(indicator);
    int q = (j - p) / (nb - 1);
    require(j >= p && q < p && (j - p) % (nb - 1) > 0, "optional knot required");
    Idx small;
    for (int i = p + q * (nb - 1); i < p + (q + 1) * (nb - 1); ++i)
      if (indicator[i] == 1 && i != j)
        small.push_back(i);
    Idx key = small;
    key.insert(key.begin(), j);
    auto found = geometry_cache.find(key);
    if (found != geometry_cache.end()) {
      ++geometry_hits;
      return found->second;
    }
    ++geometry_misses;
    auto z = std::make_shared<Geometry>();
    z->j = j;
    z->block = q;
    z->small = small;
    z->large = small;
    z->large.push_back(j);
    std::sort(z->large.begin(), z->large.end());
    Mat X = columns(design, small);
    Vec x = column(design, j);
    auto fit = qr(small);
    Vec coef = backsolve(fit->U, multiply(fit->Q, x, true));
    z->projection = Vec(small.size());
    for (size_t i = 0; i < small.size(); ++i)
      z->projection[fit->pivot[i]] = coef[i];
    for (size_t i = 0; i < small.size(); ++i)
      z->projection[i] /= fit->scales[i];
    Vec residual = add(x, multiply(X, z->projection), -1);
    z->norm = std::sqrt(dot_sum(residual, residual));
    require(R_FINITE(z->norm) && z->norm > 0, "singular knot residual");
    z->unit = residual;
    for (double &v : z->unit)
      v /= z->norm;
    auto full = qr(z->large);
    z->gain = full->log_volume - fit->log_volume;
    z->gap = (full->log_volume - fit->log_volume) - std::log(z->norm);
    if (int(geometry_order.size()) >= geometry_cap) {
      geometry_cache.erase(geometry_order.front());
      geometry_order.pop_front();
    }
    geometry_order.push_back(key);
    geometry_cache[key] = z;
    return z;
  }
  Mapped map(const Geometry &geo, const Vec &beta, const Vec &indicator,
             double auxiliary = NA_REAL) const {
    Mapped out{beta, indicator, auxiliary, 0, indicator[geo.j] == 0};
    if (out.birth) {
      require(R_FINITE(auxiliary), "invalid birth auxiliary");
      double u = auxiliary / geo.norm;
      for (size_t i = 0; i < geo.small.size(); ++i)
        out.beta[geo.small[i]] = beta[geo.small[i]] - geo.projection[i] * u;
      out.beta[geo.j] = u;
      out.indicator[geo.j] = 1;
      out.jacobian = -std::log(geo.norm);
    } else {
      out.auxiliary = beta[geo.j] * geo.norm;
      for (size_t i = 0; i < geo.small.size(); ++i)
        out.beta[geo.small[i]] = beta[geo.small[i]] + geo.projection[i] * beta[geo.j];
      out.beta[geo.j] = 0;
      out.indicator[geo.j] = 0;
      out.jacobian = std::log(geo.norm);
    }
    finite(out.beta);
    return out;
  }
  double prior_ratio(const Geometry &geo, const Vec &current, const Vec &prop, double g,
                     bool birth) const {
    Mat X = columns(design, geo.large);
    Vec a = subset(prop, geo.large), b = subset(current, geo.large);
    Vec delta = multiply(X, add(a, b, -1)), added = multiply(X, add(a, b));
    double sign = birth ? 1 : -1;
    double ans = sign * (geo.gain - 0.5 * std::log(g) - 0.5 * std::log(2 * M_PI)) -
                 0.5 * dot_sum(delta, added) / g;
    require(R_FINITE(ans), "knot prior-ratio overflow");
    return ans;
  }
  Vec predictor(const Vec &beta, const Vec &indicator) const {
    Idx ind = selected(indicator);
    Vec out = multiply(columns(design, ind), subset(beta, ind));
    finite(out);
    return out;
  }
  Mat prior_gram(const Idx& cols,const Mat& block) const {
    auto found=prior_gram_cache.find(cols);
    if(found!=prior_gram_cache.end()) {
      bnpmccr_timing::count("native_prior_gram_hits");return found->second;
    }
    bnpmccr_timing::count("native_prior_gram_builds");
    Mat value=gram(block);
    const size_t bytes=value.n_elem*sizeof(double),limit=8u*1024u*1024u;
    if(bytes<=limit) {
      while(!prior_gram_order.empty()&&(prior_gram_cache.size()>=4096u||prior_gram_bytes+bytes>limit)) {
        auto old=prior_gram_cache.find(prior_gram_order.front());
        prior_gram_bytes-=old->second.n_elem*sizeof(double);
        prior_gram_cache.erase(old);prior_gram_order.pop_front();
      }
      prior_gram_cache.emplace(cols,value);prior_gram_order.push_back(cols);prior_gram_bytes+=bytes;
    }
    return value;
  }
  LocalMetric metric(const Vec &indicator, const Vec &g, const Vec &Rh, double shape) const {
    LocalMetric z;
    z.selected = selected(indicator);
    int d = z.selected.size();
    z.X = columns(design, z.selected);
    z.g = g;
    z.positions.resize(p);
    z.blocks.resize(p);
    Mat P(d, d, arma::fill::zeros);
    for (int j = 0; j < p; ++j)
      for (int i = 0; i < p; ++i)
        P(i, j) = fixed(i, j);
    for (int q = 0; q < p; ++q) {
      Idx cols;
      for (int a = 0; a < d; ++a)
        if (z.selected[a] >= p + q * (nb - 1) && z.selected[a] < p + (q + 1) * (nb - 1)) {
          z.positions[q].push_back(a);
          cols.push_back(z.selected[a] - p);
        }
      if (cols.empty())
        continue;
      z.blocks[q] = columns(W, cols);
      Mat G = prior_gram(cols,z.blocks[q]);
      for (size_t j = 0; j < cols.size(); ++j)
        for (size_t i = 0; i < cols.size(); ++i)
          P(z.positions[q][i], z.positions[q][j]) = G(i, j) / g[q];
    }
    P = symmetrize(P);
    Mat weighted(n, d);
    Vec weights(n);
    for (int i = 0; i < n; ++i)
      weights[i] = std::sqrt(Rh[i] * shape);
    for (int j = 0; j < d; ++j)
      for (int i = 0; i < n; ++i)
        weighted(i, j) = z.X(i, j) * weights[i];
    Mat G = gram(weighted);
    for (size_t i = 0; i < G.n_elem; ++i)
      G[i] += P[i];
    G = symmetrize(G);
    z.scale = Vec(d);
    for (int j = 0; j < d; ++j)
      z.scale[j] = 1 / std::sqrt(G(j, j));
    Mat A(d, d);
    for (int j = 0; j < d; ++j)
      for (int i = 0; i < d; ++i) {
        double outer = z.scale[i] * z.scale[j];
        A(i, j) = G(i, j) * outer;
      }
    A = symmetrize(A);
    z.pivot = Idx(d);
    std::iota(z.pivot.begin(), z.pivot.end(), 0);
    z.factor = "equilibrated_cholesky";
    if (!chol_upper(A, z.U)) {
      int rows = n + p;
      for (int q = 0; q < p; ++q)
        if (!z.positions[q].empty())
          rows += n;
      Mat aug(rows, d, arma::fill::zeros);
      aug.rows(0, n - 1) = weighted;
      for (int j = 0; j < p; ++j)
        for (int i = 0; i < p; ++i)
          aug(n + i, j) = fixed_U(i, j);
      int at = n + p;
      for (int q = 0; q < p; ++q)
        if (!z.positions[q].empty()) {
          double sd = std::sqrt(g[q]);
          for (size_t j = 0; j < z.positions[q].size(); ++j)
            for (int i = 0; i < n; ++i)
              aug(at + i, z.positions[q][j]) = z.blocks[q](i, j) / sd;
          at += n;
        }
      for (int j = 0; j < d; ++j)
        for (int i = 0; i < rows; ++i)
          aug(i, j) *= z.scale[j];
      QR qr = qr_factor(aug, false);
      z.U = qr.U;
      z.pivot = qr.pivot;
      z.factor = "augmented_qr";
    }
    z.minimum = R_PosInf;
    for (int j = 0; j < d; ++j)
      z.minimum = std::min(z.minimum, std::abs(z.U(j, j)));
    require(z.minimum > 0 && R_FINITE(z.minimum), "invalid local factor");
    return z;
  }
  Vec noise(const LocalMetric &z) const {
    Vec e(z.selected.size());
    for (double &v : e)
      v = R::rnorm(0, 1);
    Vec perm = backsolve(z.U, e), out(e.size());
    for (size_t j = 0; j < e.size(); ++j)
      out[z.pivot[j]] = perm[j];
    for (size_t j = 0; j < e.size(); ++j)
      out[j] = z.scale[j] * out[j];
    return out;
  }
  double local_prior(const LocalMetric &z, const Vec &proposed, const Vec &current) const {
    Vec delta = add(proposed, current, -1), added = add(proposed, current);
    Idx fixed_idx(p);
    std::iota(fixed_idx.begin(), fixed_idx.end(), 0);
    double ans = dot_sum(multiply(fixed_U, subset(delta, fixed_idx)),
                         multiply(fixed_U, subset(added, fixed_idx)));
    for (int q = 0; q < p; ++q)
      if (!z.positions[q].empty())
        ans = ans + dot_sum(multiply(z.blocks[q], subset(delta, z.positions[q])),
                            multiply(z.blocks[q], subset(added, z.positions[q]))) /
                        z.g[q];
    return -0.5 * ans;
  }
};
} // namespace bnpmccr_native
#endif
