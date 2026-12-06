#ifndef BNPMCCR_KNOT_PRIOR_H
#define BNPMCCR_KNOT_PRIOR_H

// Shared count/subset prior. Optional knots ONLY: the always-included linear
// basis is a coefficient, not one of these indicators.
#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>
#include <numeric>
#include <algorithm>

namespace bnpmccr_knot {
inline void require_omega(double omega) {
  if (!std::isfinite(omega) || omega <= 0.0 || omega >= 1.0)
    throw std::invalid_argument("Knot prior requires 0 < omega < 1.");
}
inline double log_choose(int L, int J) {
  if (L < 0 || J < 0 || J > L)
    throw std::invalid_argument("Invalid optional knot count.");
  return std::lgamma(L + 1.0) - std::lgamma(J + 1.0) -
    std::lgamma(L - J + 1.0);
}
inline double log_mass(double omega, int L, int J) {
  require_omega(omega);
  if (L < 0 || J < 0 || J > L)
    throw std::invalid_argument("Invalid optional knot count.");
  if (L == 0) return 0.0;
  const double logq = std::log1p(-omega);
  const double log_normalizer = std::log(-std::expm1((L + 1.0) * logq));
  return std::log(omega) + J * logq - log_normalizer - log_choose(L, J);
}
inline double log_inclusion_odds(double omega, int L, int r) {
  require_omega(omega);
  if (L < 1 || r < 0 || r >= L)
    throw std::invalid_argument("Invalid leave-one-out optional knot count.");
  return std::log1p(-omega) + std::log(r + 1.0) - std::log(L - r);
}
inline double logistic(double x) {
  if (std::isnan(x)) throw std::runtime_error("NaN knot log odds.");
  if (x >= 0.0) return 1.0 / (1.0 + std::exp(-x));
  const double y = std::exp(x);
  return y / (1.0 + y);
}
// rng.uniform() must return a number in [0,1). R wrappers use R's RNG.
template<class RNG> int draw_count(double omega, int L, RNG& rng) {
  require_omega(omega);
  if (L < 0) throw std::invalid_argument("Negative optional knot count.");
  if (L == 0) return 0;
  const double u = rng.uniform();
  if (!(u >= 0.0 && u < 1.0)) throw std::runtime_error("Invalid RNG uniform.");
  // Count probabilities are proportional to (1-omega)^J, J=0,...,L.
  // Finite enumeration avoids rounding an inverse CDF outside 0,...,L.
  const long double logq = std::log1p(-static_cast<long double>(omega));
  std::vector<long double> mass(L + 1);
  long double total = 0.0L;
  for (int j = 0; j <= L; ++j) {
    mass[j] = std::exp(j * logq);
    total += mass[j];
  }
  long double cumulative = 0.0L;
  const long double target = static_cast<long double>(u) * total;
  for (int j = 0; j < L; ++j) {
    cumulative += mass[j];
    if (target < cumulative) return j;
  }
  return L; // the remaining final-category interval, not an out-of-range clamp
}
template<class RNG> std::vector<int> draw_subset(int L, int J, RNG& rng) {
  if (L < 0 || J < 0 || J > L)
    throw std::invalid_argument("Invalid uniform subset size.");
  std::vector<int> pool(L);
  std::iota(pool.begin(), pool.end(), 0);
  for (int j = 0; j < J; ++j) {
    const double u = rng.uniform();
    if (!(u >= 0.0 && u < 1.0)) throw std::runtime_error("Invalid RNG uniform.");
    const int at = j + static_cast<int>(std::floor(u * (L - j)));
    std::swap(pool[j], pool[at]);
  }
  pool.resize(J);
  std::sort(pool.begin(), pool.end());
  return pool;
}
} // namespace bnpmccr_knot
#endif
