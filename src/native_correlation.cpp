// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(cpp11)]]
#include "bnpmccr_native_numeric.h"
#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC optimize("fp-contract=off")
#endif
using namespace Rcpp;
using namespace bnpmccr_native;
SEXP speed1TableCreate();
void speed1TableAppend(SEXP handle, List row);
void opt9RecordIW(int reused, int verified, double max_error, int bit_differences);

namespace {
void check(bool ok, const char *message) {
  if (!ok)
    stop("Native correlation: %s", message);
}
struct SPD {
  Mat a, inverse;
  double logdet;
};
SPD prepare(const Mat &a, bool inverse = true) {
  const int m = a.n_rows;
  check(m > 0 && m == int(a.n_cols) && a.is_finite(), "invalid SPD matrix");
  double mx = 1, asym = 0;
  for (int j = 0; j < m; ++j)
    for (int i = 0; i < m; ++i) {
      mx = std::max(mx, std::abs(a(i, j)));
      asym = std::max(asym, std::abs(a(i, j) - a(j, i)));
    }
  check(asym <= 1e-10 * mx, "matrix is not symmetric");
  SPD out;
  out.a = symmetrize(a);
  Mat u;
  check(chol_upper(out.a, u), "matrix is not positive definite; no repair applied");
  Vec logs(m);
  for (int j = 0; j < m; ++j)
    logs[j] = std::log(u(j, j));
  out.logdet = 2.0 * bnpmccr_native::sum(logs);
  if (inverse) {
    out.inverse = u;
    check(lapack_chol_inverse(m, out.inverse.memptr()) == 0, "chol2inv failed");
    for (int j = 0; j < m; ++j)
      for (int i = j + 1; i < m; ++i)
        out.inverse(i, j) = out.inverse(j, i);
  }
  return out;
}
struct State {
  SPD sigma;
  Vec d;
  Mat r, inverse_r;
  double logdet_r;
};
Mat outer(const Vec &d) {
  int m = d.size();
  Mat a(m, m);
  for (int j = 0; j < m; ++j)
    for (int i = 0; i < m; ++i)
      a(i, j) = d[i] * d[j];
  return a;
}
State state(const Mat &sigma) {
  State out;
  out.sigma = prepare(sigma);
  const int m = sigma.n_rows;
  out.d.resize(m);
  Vec logs(m);
  for (int j = 0; j < m; ++j) {
    out.d[j] = std::sqrt(out.sigma.a(j, j));
    logs[j] = std::log(out.d[j]);
  }
  const Mat dd = outer(out.d);
  out.r = Mat(m, m);
  out.inverse_r = Mat(m, m);
  for (int j = 0; j < m; ++j)
    for (int i = 0; i < m; ++i) {
      out.r(i, j) = out.sigma.a(i, j) / dd(i, j);
      out.inverse_r(i, j) = out.sigma.inverse(i, j) * dd(i, j);
    }
  for (int j = 0; j < m; ++j)
    out.r(j, j) = 1.0;
  out.logdet_r = out.sigma.logdet - 2.0 * bnpmccr_native::sum(logs);
  return out;
}
Mat wishart(double nu, const Mat &scale) {
  // Bartlett construction, with the draw order and R BLAS operations used by
  // stats::rWishart: column diagonal chi-square, then its upper normal entries;
  // right triangular multiplication, then crossproduct. No R function callback.
  // Reference for compatibility: R 4.3 src/library/stats/src/rWishart.c.
  const int m = scale.n_rows;
  check(m > 0 && m == int(scale.n_cols) && R_FINITE(nu) && nu >= m,
        "invalid Wishart dimensions/degrees of freedom");
  Mat u;
  check(scale.is_finite() && chol_upper(scale, u), "Wishart scale is not positive definite");
  Mat bartlett(m, m, arma::fill::zeros);
  for (int col = 0; col < m; ++col) {
    bartlett(col, col) = std::sqrt(R::rchisq(nu - double(col)));
    for (int row = 0; row < col; ++row)
      bartlett(row, col) = norm_rand();
  }
  blas_right_upper(m, u.memptr(), bartlett.memptr());
  return gram(bartlett);
}
Mat iw(double nu, const SPD &scale) { return prepare(wishart(nu, scale.inverse)).inverse; }
Mat psi(const State &s, const Mat &scatter, double nu, bool local) {
  int m = scatter.n_rows;
  Mat a(m, m);
  if (local) {
    double c = nu - m - 1.0;
    for (size_t i = 0; i < a.n_elem; ++i)
      a[i] = c * s.sigma.a[i];
  } else {
    Mat dd = outer(s.d);
    for (int j = 0; j < m; ++j)
      for (int i = 0; i < m; ++i)
        a(i, j) = double(i == j) + scatter(i, j) * dd(i, j);
  }
  return a;
}
double trace_product(const Mat &a, const Mat &b) {
  Vec values(a.n_elem);
  int m = a.n_rows;
  for (int j = 0; j < m; ++j)
    for (int i = 0; i < m; ++i)
      values[i + m * j] = a(i, j) * b(j, i);
  return bnpmccr_native::sum(values);
}
double prior(const State &s, double kappa) {
  int m = s.d.size();
  Vec diag(m);
  for (int i = 0; i < m; ++i)
    diag[i] = s.sigma.inverse(i, i);
  return -(kappa + m + 1.0) / 2.0 * s.sigma.logdet - bnpmccr_native::sum(diag) / 2.0;
}
double likelihood(const State &s, const Mat &scatter, int n) {
  return -(double(n) * s.logdet_r + trace_product(s.inverse_r, scatter)) / 2.0;
}
double density(const State &s, double nu, const SPD &scale, double lgamma_m) {
  int m = s.d.size();
  double value = nu / 2.0 * scale.logdet;
  value = value - (nu + m + 1.0) / 2.0 * s.sigma.logdet;
  value = value - trace_product(scale.a, s.sigma.inverse) / 2.0;
  value = value - nu * double(m) / 2.0 * std::log(2.0);
  return value - lgamma_m;
}
struct Update {
  State current;
  Mat start;
  bool empty;
  double nu;
  std::vector<int> accepted;
  Vec ratios, likelihoods, priors, proposals, jumps;
  int accept_count = 0;
};
Update update(const Mat &r, const Mat &z, double kappa, bool local, double nu, int steps,
              bool diagnostics, bool profile) {
  SPD corr = prepare(r);
  const int m = r.n_rows, n = z.n_rows;
  for (int i = 0; i < m; ++i)
    check(std::abs(r(i, i) - 1.0) <= 1e-10, "correlation diagonal is not one");
  check(z.n_cols == r.n_cols && z.is_finite(), "invalid fixed latent matrix");
  check(R_FINITE(kappa) && kappa >= m && steps > 0, "invalid kappa/steps");
  const Mat scatter = gram(z);
  Update out;
  out.empty = n == 0;
  if (out.empty) {
    out.current = state(iw(kappa, prepare(Mat(m, m, arma::fill::eye))));
    out.nu = NA_REAL;
    return out;
  }
  if (R_IsNA(nu))
    nu = local ? m + 1.0 + std::max(n, m + 2) : kappa + n;
  check(R_FINITE(nu) && nu >= m && (!local || nu > m + 1), "invalid IW proposal df");
  out.nu = nu;
  Vec d(m);
  for (int i = 0; i < m; ++i) {
    // R's rgamma(rate=...) computes the reciprocal of the already-divided rate.
    const double precision = R::rgamma(kappa / 2.0, 1.0 / (corr.inverse(i, i) / 2.0));
    check(R_FINITE(precision) && precision > 0, "invalid auxiliary gamma draw");
    d[i] = 1.0 / std::sqrt(precision);
  }
  Mat dd = outer(d), sigma(m, m);
  for (size_t i = 0; i < sigma.n_elem; ++i)
    sigma[i] = corr.a[i] * dd[i];
  out.current = state(sigma);
  out.start = out.current.sigma.a;
  Vec gamma(m);
  for (int i = 0; i < m; ++i)
    gamma[i] = R::lgammafn((nu + 1.0 - (i + 1)) / 2.0);
  double gamma_m = double(m) * (m - 1.0) / 4.0 * std::log(M_PI) + bnpmccr_native::sum(gamma);
  for (int j = 0; j < steps; ++j) {
    SPD forward = prepare(psi(out.current, scatter, nu, local));
    State proposed = state(iw(nu, forward));
    SPD reverse = prepare(psi(proposed, scatter, nu, local), false);
    double lp = prior(proposed, kappa), lc = prior(out.current, kappa);
    double yp = likelihood(proposed, scatter, n), yc = likelihood(out.current, scatter, n);
    double qr = density(out.current, nu, reverse, gamma_m),
           qf = density(proposed, nu, forward, gamma_m);
    double la = (lp + yp) - (lc + yc) + qr - qf;
    check(R_FINITE(la), "nonfinite MH ratio");
    out.ratios.push_back(la);
    if (diagnostics) {
      Vec delta;
      for (int col = 0; col < m; ++col)
        for (int row = col + 1; row < m; ++row) {
          double v = proposed.r(row, col) - out.current.r(row, col);
          delta.push_back(v * v);
        }
      out.likelihoods.push_back(yp - yc);
      out.priors.push_back(lp - lc);
      out.proposals.push_back(qr - qf);
      out.jumps.push_back(bnpmccr_native::sum(delta));
    }
    const bool accepted = std::log(R::runif(0, 1)) < std::min(0.0, la);
    out.accepted.push_back(accepted);
    if (accepted) {
      ++out.accept_count;
      out.current = std::move(proposed);
    }
  }
  if (profile)
    opt9RecordIW(steps, 0, 0, 0);
  return out;
}
Mat diagonal(const Vec &d) {
  Mat a(d.size(), d.size(), arma::fill::zeros);
  for (size_t i = 0; i < d.size(); ++i)
    a(i, i) = d[i];
  return a;
}
List export_update(const Update &u, bool local, bool diagnostics, bool raw) {
  const State &s = u.current;
  LogicalVector accepted(u.accepted.begin(), u.accepted.end());
  List ans = List::create(
      _["Sigma"] = s.sigma.a, _["invSigma"] = s.sigma.inverse, _["logdetSigma"] = s.sigma.logdet,
      _["d"] = rv(s.d), _["R"] = s.r, _["invR"] = s.inverse_r, _["logdetR"] = s.logdet_r,
      _["D"] = diagonal(s.d), _["accepted"] = accepted, _["accept_count"] = u.accept_count,
      _["proposal_count"] = int(u.ratios.size()), _["log_accept_ratio"] = rv(u.ratios),
      _["exact_prior_draw"] = u.empty, _["proposal"] = local ? "local" : "scatter",
      _["proposal_df"] = u.nu);
  if (!u.empty)
    ans["Sigma_start"] = u.start;
  if (diagnostics) {
    int n = u.ratios.size();
    IntegerVector steps(n);
    NumericVector jump_accepted(n);
    for (int j = 0; j < n; ++j) {
      steps[j] = j + 1;
      jump_accepted[j] = u.jumps[j] * u.accepted[j];
    }
    List diag =
        List::create(_["step"] = steps, _["accepted"] = accepted, _["log_ratio"] = rv(u.ratios),
                     _["log_likelihood"] = rv(u.likelihoods), _["log_prior"] = rv(u.priors),
                     _["log_proposal"] = rv(u.proposals), _["proposal_jump_sq"] = rv(u.jumps),
                     _["accepted_jump_sq"] = jump_accepted);
    if (raw && n == 1) {
      const char *fields[] = {"log_likelihood", "log_prior", "log_proposal", "proposal_jump_sq",
                              "accepted_jump_sq"};
      for (int j = 0; j < 5; ++j) {
        NumericVector value = diag[fields[j]];
        value.attr("names") = CharacterVector::create(fields[j == 4 ? 3 : j]);
      }
    }
    if (!raw) {
      diag.attr("class") = "data.frame";
      diag.attr("row.names") = n ? IntegerVector::create(NA_INTEGER, -n) : IntegerVector(0);
    }
    ans["proposal_diagnostics"] = diag;
  }
  return ans;
}
void freeze(Environment control, int iteration) {
  if (iteration <= as<int>(control["burnin"]))
    return;
  if (!as<bool>(control["frozen"])) {
    control["frozen_log_multiplier"] = clone(as<NumericVector>(control["log_multiplier"]));
    control["frozen"] = true;
  }
  NumericVector current = control["log_multiplier"], frozen = control["frozen_log_multiplier"];
  check(current.size() == frozen.size() &&
            (current.size() == 0 ||
             std::memcmp(current.begin(), frozen.begin(), current.size() * sizeof(double)) == 0),
        "tuning changed after burn-in");
}
Update step(Environment control, const Mat &r, const Mat &z, double kappa, int h, int iteration,
            bool profile) {
  freeze(control, iteration);
  int H = as<int>(control["H"]), m = as<int>(control["m"]);
  check(h >= 0 && h < H && iteration >= 1 && iteration <= as<int>(control["niter"]),
        "step index out of range");
  IntegerVector obs = clone(as<IntegerVector>(control["observations"]));
  check(iteration == obs[h] + 1, "one call per component per iteration required");
  NumericVector tuning = clone(as<NumericVector>(control["log_multiplier"]));
  std::string method = as<std::string>(control["method"]);
  bool local = method != "scatter", record = as<bool>(control["record"]);
  const int n = z.n_rows;
  double before = std::exp(tuning[h]);
  double nu = local ? m + 1.0 + std::max(4.0, std::max(n, m + 2) * before) : NA_REAL;
  check(!local || (R_FINITE(nu) && nu > m + 3), "invalid adaptive IW concentration");
  Update ans = update(r, z, kappa, local, nu, 1, record, profile);
  double prob = ans.empty ? NA_REAL : std::exp(std::min(0.0, ans.ratios[0]));
  double gain = 0;
  if (method == "adaptive_local" && !as<bool>(control["frozen"]) &&
      iteration <= as<int>(control["burnin"]) && R_FINITE(prob)) {
    check(prob >= 0 && prob <= 1, "invalid MH probability");
    IntegerVector counts = clone(as<IntegerVector>(control["adaptation_updates"]));
    IntegerVector bounds = clone(as<IntegerVector>(control["bound_hits"]));
    List settings = control["settings"];
    ++counts[h];
    gain =
        as<double>(settings["gain"]) /
        R_pow(1.0 + counts[h] / as<double>(settings["time_scale"]), as<double>(settings["decay"]));
    double next = tuning[h] + 2.0 * gain * (as<double>(settings["target"]) - prob);
    double lo = std::log(as<double>(settings["min_multiplier"]));
    double hi = std::log(as<double>(settings["max_multiplier"]));
    if (next < lo || next > hi)
      ++bounds[h];
    tuning[h] = std::min(hi, std::max(lo, next));
    control["adaptation_updates"] = counts;
    control["bound_hits"] = bounds;
    control["log_multiplier"] = tuning;
  }
  obs[h] = iteration;
  control["observations"] = obs;
  if (record) {
    NumericVector values = NumericVector::create(
        double(iteration), double(h + 1), double(n), ans.nu, local ? before : NA_REAL,
        double(ans.accept_count), double(ans.ratios.size()), double(ans.empty), prob,
        ans.empty ? NA_REAL : ans.ratios[0], ans.empty ? NA_REAL : ans.likelihoods[0],
        ans.empty ? NA_REAL : ans.priors[0], ans.empty ? NA_REAL : ans.proposals[0],
        ans.empty ? NA_REAL : ans.jumps[0], ans.empty ? NA_REAL : ans.jumps[0] * ans.accepted[0],
        gain, local ? std::exp(tuning[h]) : NA_REAL);
    int at = (iteration - 1) * H + h;
    if (as<bool>(control["speed1_records"])) {
      Environment tables = control["speed1_tables"], counts = control["speed1_counts"];
      if (!tables.exists("trace")) {
        tables["trace"] = speed1TableCreate();
        counts["trace"] = 0;
      }
      check(as<int>(counts["trace"]) == at, "trace append order differs");
      List row(values.size());
      for (int i = 0; i < values.size(); ++i)
        row[i] = values[i];
      row.attr("names") = control["speed1_trace_fields"];
      speed1TableAppend(tables["trace"], row);
      counts["trace"] = at + 1;
    } else {
      NumericMatrix trace = clone(as<NumericMatrix>(control["trace"]));
      for (int j = 0; j < values.size(); ++j)
        trace(at, j) = values[j];
      control["trace"] = trace;
    }
  }
  return ans;
}
struct CorrelationOwner {
  int sweeps = 0, components = 0, prior_draws = 0, mh_proposals = 0;
};
CorrelationOwner &owner(SEXP handle) {
  check(TYPEOF(handle) == EXTPTRSXP &&
            R_ExternalPtrTag(handle) == Rf_install("bnpmccr_native_correlation_v1") &&
            R_ExternalPtrAddr(handle),
        "invalid native owner");
  return *static_cast<CorrelationOwner *>(R_ExternalPtrAddr(handle));
}
} // namespace

// Internal validation entry points use exactly the production kernels.



std::string nativeCorrelationVersion() { return "native_correlation_transitions_v1"; }
// [[Rcpp::export(rng = false)]]
SEXP nativeCorrelationCreate() {
  check_arithmetic();
  XPtr<CorrelationOwner> p(new CorrelationOwner(), true);
  R_SetExternalPtrTag(p, Rf_install("bnpmccr_native_correlation_v1"));
  return p;
}
void nativeCorrelationStep(SEXP handle, Environment frame, int iteration) {
  CorrelationOwner &count = owner(handle);
  Environment control = frame["rprop1"];
  const int H = as<int>(frame["H"]), m = as<int>(frame["m"]), burnin = as<int>(frame["burnin"]);
  NumericMatrix z = frame["latent_z"];
  // Read-only view. Compare raw bytes after all components as the latent audit.
  Vec snapshot(z.begin(), z.end());
  SEXP membership_rows = frame["membership_rows"];
  std::vector<Idx> rows(H);
  if (membership_rows == R_NilValue) {
    NumericVector membership = as<NumericVector>(frame["component_membership"]);
    for (int i = 0; i < membership.size(); ++i) {
      int h = membership[i] - 1;
      check(h >= 0 && h < H, "invalid membership");
      rows[h].push_back(i);
    }
  } else {
    List rr(membership_rows);
    for (int h = 0; h < H; ++h) {
      IntegerVector r = as<IntegerVector>(rr[h]);
      for (int i : r)
        rows[h].push_back(i - 1);
    }
  }
  List r = clone(as<List>(frame["RCurr"])), ir = clone(as<List>(frame["invRCurr"]));
  List d = clone(as<List>(frame["D"])), sigma = clone(as<List>(frame["Sigma"])),
       inv = clone(as<List>(frame["invSigma"]));
  const char *keys[] = {"c1_accept_count",        "c1_proposal_count",
                        "c1_empty_draw_count",    "c1_accept_count_post",
                        "c1_proposal_count_post", "c1_empty_draw_count_post"};
  std::vector<NumericVector> counters;
  for (const char *key : keys)
    counters.push_back(clone(as<NumericVector>(frame[key])));
  bool profile = as<bool>(frame["profile_on"]);
  for (int h = 0; h < H; ++h) {
    try {
      Mat zh(rows[h].size(), m);
      for (int col = 0; col < m; ++col)
        for (size_t i = 0; i < rows[h].size(); ++i) {
          check(rows[h][i] >= 0 && rows[h][i] < z.nrow(), "membership row out of range");
          zh(i, col) = z(rows[h][i], col);
        }
      Update result = step(control, as<Mat>(r[h]), zh, m + 1.0, h, iteration, profile);
      r[h] = result.current.r;
      ir[h] = result.current.inverse_r;
      d[h] = diagonal(result.current.d);
      sigma[h] = result.current.sigma.a;
      inv[h] = result.current.sigma.inverse;
      const double amounts[] = {double(result.accept_count), double(result.ratios.size()),
                                double(result.empty)};
      for (int j = 0; j < 3; ++j) {
        counters[j][h] += amounts[j];
        if (iteration > burnin)
          counters[j + 3][h] += amounts[j];
      }
      ++count.components;
      count.prior_draws += result.empty;
      count.mh_proposals += result.ratios.size();
    } catch (std::exception &e) {
      stop("C1 IW-MH failed at iteration %d, component %d: %s", iteration, h + 1, e.what());
    }
  }
  check(snapshot.empty() ||
            std::memcmp(snapshot.data(), z.begin(), snapshot.size() * sizeof(double)) == 0,
        "fixed latent matrix changed");
  frame["RCurr"] = r;
  frame["invRCurr"] = ir;
  frame["D"] = d;
  frame["Sigma"] = sigma;
  frame["invSigma"] = inv;
  for (int i = 0; i < 6; ++i)
    frame[keys[i]] = counters[i];
  frame["c1_latent_check_count"] = as<int>(frame["c1_latent_check_count"]) + 1;
  ++count.sweeps;
}
// [[Rcpp::export(rng = false)]]
List nativeCorrelationInfo(SEXP handle) {
  CorrelationOwner &c = owner(handle);
  return List::create(_["version"] = nativeCorrelationVersion(), _["sweeps"] = c.sweeps,
                      _["component_transitions"] = c.components,
                      _["exact_prior_draws"] = c.prior_draws, _["mh_proposals"] = c.mh_proposals,
                      _["uses_R_callbacks"] = false, _["outer_loop_in_R"] = true);
}
