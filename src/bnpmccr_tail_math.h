#ifndef BNPMCCR_TAIL_MATH_H
#define BNPMCCR_TAIL_MATH_H

// C4_tail_numerics_v1
// Shared by the R-facing and proposal-internal paths. No probability floors,
// endpoint clipping, artificial intervals, or silent numerical rejection.
// Rmath supplies distribution functions; all tail probabilities stay in log form.
// The truncated-normal exponential envelope follows Robert (1995).
#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <string>

namespace bnpmccr_c4 {

inline const char* version() { return "C4_tail_numerics_v1"; }
inline double infinity() { return std::numeric_limits<double>::infinity(); }
inline double log_half() { return -0.693147180559945309417232121458; }
inline void require(bool condition, const std::string& message) {
  if (!condition) Rcpp::stop("C4: " + message);
}
// OPT2: successful literal checks allocate no diagnostic string. All predicates
// and all failure messages remain unchanged.
inline void require(bool condition, const char* message) {
  if (!condition) Rcpp::stop("C4: " + std::string(message));
}
inline double finite_double(long double x, const std::string& what) {
  double ans = static_cast<double>(x);
  if (!std::isfinite(ans)) require(false, what + " is outside the finite double range.");
  return ans;
}
inline double finite_double(long double x, const char* what) {
  double ans = static_cast<double>(x);
  if (!std::isfinite(ans)) require(false, std::string(what) + " is outside the finite double range.");
  return ans;
}
inline double log1mexp(double x) {
  require(!std::isnan(x) && x <= 0, "log1mexp requires x <= 0.");
  if (x == -infinity()) return 0.0;
  if (x == 0.0) return -infinity();
  return x < log_half() ? std::log1p(-std::exp(x)) : std::log(-std::expm1(x));
}
inline double log_subtract(double a, double b) {
  require(!std::isnan(a) && !std::isnan(b) && a >= b && a <= 0,
          "invalid ordered log probabilities.");
  if (b == -infinity()) return a;
  if (a == b) return -infinity();
  return a + log1mexp(b - a);
}
inline double open_uniform() {
  double u;
  do { u = R::runif(0.0, 1.0); } while (u <= 0.0 || u >= 1.0);
  return u;
}
inline void validate_interval(double lower, double upper, double mean, double sd) {
  require(!std::isnan(lower) && !std::isnan(upper) && lower < upper,
          "bounds must satisfy lower < upper; collapsed bounds are not repaired.");
  require(std::isfinite(mean) && std::isfinite(sd) && sd > 0.0,
          "normal mean must be finite and standard deviation positive and finite.");
}

// Integral on a short interval. Factoring out the density at the interval mode
// avoids subtracting two nearly equal log CDFs, including intervals across zero.
// A 16-point Gauss-Legendre rule is used ONLY when the log-density variation is
// <= 1. It integrates the smooth scaled density to floating-point precision;
// this is numerical quadrature, not a replacement of the interval by a point.
inline double short_normal_log_integral(long double a, long double width) {
  static const long double node[8] = {
    0.095012509837637440185319335424958L, 0.281603550779258913230460501460496L,
    0.458016777657227386342419442983578L, 0.617876244402643748446671764048791L,
    0.755404408355003033895101194847442L, 0.865631202387831743880467897712393L,
    0.944575023073232576077988415534608L, 0.989400934991649932596154173450333L
  };
  static const long double weight[8] = {
    0.189450610455068496285396723208283L, 0.182603415044923588866763667969220L,
    0.169156519395002538189312079030359L, 0.149595988816576732081501730547479L,
    0.124628971255533872052476282192016L, 0.095158511682492784809925107602246L,
    0.062253523938647892862843836994378L, 0.027152459411754094851780572456018L
  };
  const long double offset = a >= 0 ? 0 : ((a + width) <= 0 ? width : -a);
  const long double mode = a + offset;
  long double integral = 0;
  for (int j = 0; j < 8; ++j) {
    for (int sign = -1; sign <= 1; sign += 2) {
      const long double dx = width * (1 + sign * node[j]) / 2 - offset;
      integral += weight[j] * std::exp(-dx * (2 * mode + dx) / 2) / 2;
    }
  }
  const long double ans = -mode * mode / 2 -
    0.91893853320467274178032973640561764L + std::log(width) + std::log(integral);
  return finite_double(ans, "normal interval log probability");
}

inline double normal_log_interval(double lower, double upper, double mean, double sd) {
  validate_interval(lower, upper, mean, sd);
  if (lower == -infinity() && upper == infinity()) return 0.0;
  const long double a = (static_cast<long double>(lower) - mean) / sd;
  const long double b = (static_cast<long double>(upper) - mean) / sd;
  require((!std::isfinite(lower) || std::isfinite(a)) &&
          (!std::isfinite(upper) || std::isfinite(b)),
          "standardized normal bounds overflowed.");
  if (std::isfinite(lower) && std::isfinite(upper)) {
    const long double width = (static_cast<long double>(upper) - lower) / sd;
    const long double mode = a >= 0 ? a : (b <= 0 ? b : 0);
    if (std::isfinite(width) && width > 0 &&
        width * (std::fabs(mode) + width / 2) <= 1) {
      return short_normal_log_integral(a, width);
    }
  }
  const double ad = static_cast<double>(a), bd = static_cast<double>(b);
  require((!std::isfinite(lower) || std::isfinite(ad)) &&
          (!std::isfinite(upper) || std::isfinite(bd)) && ad < bd,
          "standardized bounds cannot be distinguished in double precision.");
  double ans;
  if (ad >= 0) {
    ans = log_subtract(R::pnorm(ad, 0, 1, 0, 1), R::pnorm(bd, 0, 1, 0, 1));
  } else {
    ans = log_subtract(R::pnorm(bd, 0, 1, 1, 1), R::pnorm(ad, 0, 1, 1, 1));
  }
  require(std::isfinite(ans) && ans <= 0,
          "normal interval log probability is unresolved; no small constant was substituted.");
  return ans;
}

inline long double truncated_standard(long double a, long double b) {
  require(a < b, "standardized truncation interval collapsed.");
  // Reflection is exact and uses the same generator on the opposite tail.
  if (b <= 0) return -truncated_standard(-b, -a);
  const bool finite_interval = std::isfinite(a) && std::isfinite(b);
  const long double width = finite_interval ? b - a : infinity();
  const long double mode = a >= 0 ? a : 0;
  const bool uniform_envelope = finite_interval &&
    width * (std::fabs(mode) + width / 2) <= 1;
  const long double lambda = a >= 0 ? a / 2 + std::hypot(a, 2.0L) / 2 : 0;

  for (unsigned long attempt = 1; attempt <= 10000000UL; ++attempt) {
    if ((attempt & 1023UL) == 0) Rcpp::checkUserInterrupt();
    long double x;
    if (uniform_envelope) {
      const long double offset = width * open_uniform();
      x = a + offset;
      const long double displacement = x - mode;
      const long double log_accept = -displacement * (x + mode) / 2;
      if (std::log(open_uniform()) <= log_accept) return x;
    } else if (a >= 0) {
      x = a - std::log(open_uniform()) / lambda;
      if (x > b) continue;
      const long double delta = x - lambda;
      if (std::log(open_uniform()) <= -delta * delta / 2) return x;
    } else {
      // This interval contains zero. For a narrow interval the uniform branch
      // above applies; otherwise ordinary normal rejection has adequate mass.
      x = R::rnorm(0.0, 1.0);
      if (x > a && x < b) return x;
    }
  }
  Rcpp::stop("C4: truncated-normal rejection limit exceeded; no substitute draw returned.");
  return 0; // unreachable, for compilers that do not mark stop as noreturn
}

inline double truncated_normal(double lower, double upper, double mean, double sd) {
  validate_interval(lower, upper, mean, sd);
  if (std::isfinite(lower) && std::isfinite(upper)) {
    require(std::nextafter(lower, upper) < upper,
            "truncation interval has no representable interior double.");
  }
  const long double a = (static_cast<long double>(lower) - mean) / sd;
  const long double b = (static_cast<long double>(upper) - mean) / sd;
  require((!std::isfinite(lower) || std::isfinite(a)) &&
          (!std::isfinite(upper) || std::isfinite(b)),
          "standardized truncation bounds overflowed.");
  const long double x = truncated_standard(a, b);
  const double result = finite_double(static_cast<long double>(mean) + sd * x,
                                      "truncated-normal result");
  require(result > lower && result < upper,
          "truncated-normal result rounded to/outside a bound; no clipping was applied.");
  return result;
}

inline double normal_score(double logF, double logS, const std::string& label) {
  if (!(!std::isnan(logF) && !std::isnan(logS) && logF <= 0 && logS <= 0))
    require(false, label + ": invalid log tails.");
  const bool lower = logF <= log_half();
  const double lp = lower ? logF : logS;
  if (!std::isfinite(lp)) require(false, label + ": finite-input tail underflowed even in log form.");
  const double z = R::qnorm(lp, 0, 1, lower, 1);
  if (!std::isfinite(z)) require(false, label + ": normal quantile is not finite.");
  return z;
}
inline bool integer_value(double x) {
  return std::isfinite(x) && std::floor(x) == x;
}

// Symmetry keeps the Bernoulli parameter <= 1/2; computing 1-plogis(eta)
// would lose the failure probability for a moderately large positive eta.
inline double binomial_score(double y, double trials, double eta) {
  if (y < 0) return -infinity();
  if (y >= trials) return infinity();
  const double e = std::exp(-std::fabs(eta));
  require(e > 0, "binomial logit exceeds the representable Bernoulli tail range.");
  const double small = e / (1 + e);
  double logF, logS;
  if (eta <= 0) {
    logF = R::pbinom(y, trials, small, 1, 1);
    logS = R::pbinom(y, trials, small, 0, 1);
  } else {
    const double failures = trials - y - 1;
    logF = R::pbinom(failures, trials, small, 0, 1);
    logS = R::pbinom(failures, trials, small, 1, 1);
  }
  return normal_score(logF, logS, "binomial CDF");
}

// F_NB(y)=I_p(size,y+1), p=size/(size+exp(eta)). Evaluate the beta CDF
// at the smaller of p and 1-p, with the correct swapped shapes/tail.

// NB tiny-beta continuation. The smaller beta argument x has underflowed
// double, so x < 2.5e-324. For integer counts, use a finite product for
// the beta normalizer; this also avoids cancellation at very small size.
// The omitted log integral correction is bounded by |b-1|*x/(1-x).
// The bound is <= 9e-16 even for the largest finite double b.
inline double negbin_underflow_score(double y, double size, double log_ratio) {
  require(integer_value(y) && y>=0 && y<=100000,
          "NB log-tail continuation supports integer counts up to 100000.");
  require(std::isfinite(size) && size>0 && std::isfinite(log_ratio),
          "invalid NB log-tail continuation input.");
  const long double r=static_cast<long double>(size);
  const long double v=-std::fabs(static_cast<long double>(log_ratio));
  const long double logx=v-std::log1p(std::exp(v));
  long double normalizer=0;
  for(int j=1;j<=static_cast<int>(y);++j)
    normalizer+=std::log1p(r/static_cast<long double>(j));
  const long double lp=log_ratio>=0 ? r*logx+normalizer :
    (static_cast<long double>(y)+1)*logx+std::log(r)-
    std::log(static_cast<long double>(y)+1)+normalizer;
  require(std::isfinite(lp) && lp<0,"invalid NB tiny-beta log probability.");
  const long double complement=std::log(-std::expm1(lp));
  const double logsmall=finite_double(lp,"NB tiny-beta log probability");
  const double logother=finite_double(complement,"NB tiny-beta log complement");
  return log_ratio>=0 ? normal_score(logsmall,logother,"NB log-tail CDF") :
    normal_score(logother,logsmall,"NB log-tail CDF");
}
inline double negbin_score(double y, double size, double eta) {
  if (y < 0) return -infinity();
  const double log_ratio = eta - std::log(size);
  require(std::isfinite(log_ratio), "negative-binomial log odds overflowed.");
  const double e = std::exp(-std::fabs(log_ratio));
  if (e == 0) return negbin_underflow_score(y, size, log_ratio);
  const double small = e / (1 + e);
  double logF, logS;
  if (log_ratio >= 0) {
    logF = R::pbeta(small, size, y + 1, 1, 1);
    logS = R::pbeta(small, size, y + 1, 0, 1);
  } else {
    logF = R::pbeta(small, y + 1, size, 0, 1);
    logS = R::pbeta(small, y + 1, size, 1, 1);
  }
  return normal_score(logF, logS, "negative-binomial CDF");
}

struct Bounds { double lower; double upper; };
inline Bounds count_bounds(double y, double eta, double parameter, bool binomial) {
  require(integer_value(y) && y >= 0 && y < 4503599627370496.0,
          "count must be a nonnegative, exactly representable integer below 2^52.");
  require(std::isfinite(eta), "count linear predictor must be finite.");
  require(std::isfinite(parameter) && (binomial ? parameter >= 0 : parameter > 0),
          "binomial trials must be nonnegative/finite; NB size must be positive/finite.");
  if (binomial) {
    require(integer_value(parameter) && parameter < 4503599627370496.0 && y <= parameter,
            "binomial trials must be an integer below 2^52 and not less than y.");
  }
  Bounds ans;
  if (binomial) {
    ans.lower = binomial_score(y - 1, parameter, eta);
    ans.upper = binomial_score(y, parameter, eta);
  } else {
    ans.lower = negbin_score(y - 1, parameter, eta);
    ans.upper = negbin_score(y, parameter, eta);
  }
  require(ans.lower < ans.upper,
          "count bounds coincide numerically; no artificial interval was substituted.");
  return ans;
}

// Work in unit-scale Gamma coordinates without forming exp(eta) itself.
// Values outside Rmath's finite double range fail visibly rather than being
// replaced by fixed CDF endpoints. Both Gamma wrappers call these same routines.
inline double gamma_scaled_y(double y, double eta, double shape) {
  require(std::isfinite(y) && y > 0 && std::isfinite(eta) &&
          std::isfinite(shape) && shape > 0,
          "Gamma y and shape must be positive/finite and eta finite.");
  const long double lx = std::log(static_cast<long double>(y)) +
    std::log(static_cast<long double>(shape)) - eta;
  const double x = static_cast<double>(std::exp(lx));
  require(std::isfinite(x) && x > 0,
          "scaled Gamma observation is outside the positive finite double range.");
  return x;
}
inline double gamma_score(double y, double eta, double shape) {
  const double x = gamma_scaled_y(y, eta, shape);
  const double logF = R::pgamma(x, shape, 1.0, 1, 1);
  const double logS = R::pgamma(x, shape, 1.0, 0, 1);
  return normal_score(logF, logS, "Gamma CDF");
}
inline double gamma_log_density(double y, double eta, double shape) {
  const double x = gamma_scaled_y(y, eta, shape);
  const long double ans = R::dgamma(x, shape, 1.0, 1) +
    std::log(static_cast<long double>(shape)) - eta;
  return finite_double(ans, "Gamma log density");
}

} // namespace bnpmccr_c4
#endif
