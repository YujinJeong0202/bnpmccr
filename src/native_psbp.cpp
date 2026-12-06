// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(cpp11)]]
#include "bnpmccr_native_numeric.h"
#include "bnpmccr_block_timing.h"
#include "bnpmccr_opt9_rmath.h"
#include "bnpmccr_psbp_tail_cache.h"
#include "bnpmccr_psbp_core.h"
#include "bnpmccr_psbp_latent.h"
#include <R_ext/Utils.h>
#include <chrono>
#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC optimize("fp-contract=off")
#elif defined(__clang__)
#pragma clang fp contract(off)
#endif
using namespace Rcpp;
using namespace bnpmccr_native;
SEXP speed1TableCreate();
void speed1TableAppend(SEXP handle, List row);
List membershipOpt8(const arma::vec &, const arma::mat &, const arma::mat &, const List &,
                    const List &, SEXP, bool, bool);
List membershipOpt8WithTails(const arma::vec&,const arma::mat&,const arma::mat&,
    const List&,const List&,SEXP,bool,bool,bnpmccr_psbp_tails::Cache*);
NumericMatrix update_Z_star(IntegerVector, NumericMatrix, NumericMatrix, NumericVector, int);
bnpmccr_psbp::State updateDPParametersNative(int, int, const arma::ivec&, const arma::vec&,
    const arma::mat&, const arma::mat&, const arma::vec&, double, const arma::ivec&,
    const arma::vec&, const arma::vec&, const arma::mat&, SEXP);

namespace {
void check(bool ok, const char *message) {
  if (!ok)
    stop("Native PSBP: %s", message);
}
double total(const Vec &x) { return bnpmccr_native::sum(x); }
double number(List x, const char *key) { return as<double>(x[key]); }
int integer(List x, const char *key) { return as<int>(x[key]); }
Mat product(const Mat &a, const Mat &b) {
  check(a.n_cols == b.n_rows, "matrix product dimensions");
  check(a.is_finite() && b.is_finite(), "nonfinite matrix product");
  Mat c(a.n_rows, b.n_cols, arma::fill::zeros);
  if (a.n_rows && a.n_cols && b.n_cols)
    blas_matprod(a.n_rows, a.n_cols, b.n_cols, a.memptr(), b.memptr(), c.memptr());
  return c;
}
Vec all(const Mat &a) { return Vec(a.begin(), a.end()); }
Mat take_rows(const Mat &a, const Idx &idx) {
  Mat b(idx.size(), a.n_cols);
  for (size_t j = 0; j < a.n_cols; ++j)
    for (size_t i = 0; i < idx.size(); ++i)
      b(i, j) = a(idx[i], j);
  return b;
}
Idx indices(SEXP x) {
  IntegerVector a = as<IntegerVector>(x);
  Idx out;
  for (int i : a)
    out.push_back(i - 1);
  return out;
}
Mat permute(const Mat &a, int left, int right) {
  Mat b = a;
  b.swap_cols(left, right);
  return b;
}
void put_column(Mat &a, int h, const Vec &x) {
  check(x.size() == a.n_rows, "column size");
  std::copy(x.begin(), x.end(), a.colptr(h));
}
Mat log_weights(const Vec &alpha, const Mat &eta,bnpmccr_psbp_tails::Cache* cache=nullptr) {
  const int n = eta.n_rows, H = eta.n_cols;
  check(n > 0 && H > 0 && int(alpha.size()) == H, "weight dimensions");
  Mat out(n, H, arma::fill::zeros);
  Vec remaining(n, 0);
  auto pair=[](double x,double& lo,double& hi) {
    check(R_FINITE(x), "nonfinite active probit");
    bnpmccr_opt9::normal_log_pair(x,lo,hi);
    check(R_FINITE(lo) && R_FINITE(hi), "nonfinite log tails; no flooring");
  };
  for (int h = 0; h < H - 1; ++h) {
    const auto* tails=cache?cache->get(h,alpha[h],eta.colptr(h),n,pair):nullptr;
    for (int i = 0; i < n; ++i) {
      double lo, hi;
      if(tails) {lo=tails->lower[i];hi=tails->upper[i];}
      else pair(eta(i,h)+alpha[h],lo,hi);
      out(i, h) = remaining[i] + lo;
      remaining[i] = remaining[i] + hi;
    }
  }
  put_column(out, H - 1, remaining);
  check(out.is_finite(), "log-weight overflow");
  return out;
}
Mat exp_matrix(const Mat &a) {
  Mat b(a.n_rows, a.n_cols);
  for (size_t i = 0; i < a.n_elem; ++i)
    b[i] = std::exp(a[i]);
  return b;
}
Mat emissions(const Mat &z, const List &r, const List &inv) {
  const int n = z.n_rows, m = z.n_cols, H = r.size();
  check(n > 0 && m > 0 && z.is_finite() && inv.size() == H, "emission dimensions");
  Mat out(n, H);
  for (int h = 0; h < H; ++h) {
    Mat a = as<Mat>(r[h]), p = as<Mat>(inv[h]), u;
    check(a.n_rows == size_t(m) && a.n_cols == size_t(m) && p.n_rows == size_t(m) &&
              p.n_cols == size_t(m),
          "component dimensions");
    check(a.is_finite() && p.is_finite() && chol_upper(a, u), "invalid component covariance");
    Vec logs(m);
    for (int j = 0; j < m; ++j)
      logs[j] = std::log(u(j, j));
    double constant = -total(logs);
    Mat zp = product(z, p);
    for (int i = 0; i < n; ++i) {
      long double acc = 0;
      for (int j = 0; j < m; ++j) {
        double value = zp(i, j) * z(i, j);
        acc += value;
      }
      out(i, h) = constant - 0.5 * double(acc);
    }
  }
  check(out.is_finite(), "nonfinite emissions");
  return out;
}
struct Evaluation {
  double value;
  Mat logpi;
};
Evaluation evaluate(const Vec &alpha, const Mat &eta, const Mat &em,
                    bnpmccr_psbp_tails::Cache* cache=nullptr) {
  Evaluation ans;
  ans.logpi = log_weights(alpha, eta,cache);
  check(em.n_rows == eta.n_rows && em.n_cols == eta.n_cols, "emission/weight dimensions");
  Vec values(eta.n_rows);
  for (size_t i = 0; i < eta.n_rows; ++i) {
    Vec joint(eta.n_cols);
    for (size_t h = 0; h < eta.n_cols; ++h)
      joint[h] = ans.logpi(i, h) + em(i, h);
    double mx = *std::max_element(joint.begin(), joint.end());
    for (double &x : joint)
      x = std::exp(x - mx);
    values[i] = mx + std::log(total(joint));
  }
  ans.value = total(values);
  check(R_FINITE(ans.value), "nonfinite collapsed log likelihood");
  return ans;
}
double jump(const Mat &a, const Mat &b) {
  Vec x(a.n_elem);
  for (size_t i = 0; i < x.size(); ++i) {
    double d = a[i] - b[i];
    x[i] = d * d;
  }
  return bnpmccr_native::mean(x);
}
std::string mask_key(const Vec &mask) {
  std::string key;
  for (double x : mask) {
    check(x == 0 || x == 1, "invalid mask");
    key.push_back(x == 1 ? '1' : '0');
  }
  check(!mask.empty() && mask[0] == 1, "mandatory linear basis absent");
  return key;
}
struct Factor {
  Idx idx, pivot;
  Mat Q, T;
  double logdet;
};
struct FactorCache {
  std::map<std::string, std::shared_ptr<Factor>> values;
  std::deque<std::string> order;
};
struct Owner {
  const Mat B;
  FactorCache first, second;
  RObject reached_history, knot_history;
  bool history_owned = false;
  int sweeps = 0, collapsed_cycles = 0, order_cycles = 0, membership_draws = 0, dp_updates = 0,
      records = 0;
  explicit Owner(const Mat &b) : B(b) {}
};
std::shared_ptr<Factor> factor(Owner &owner, FactorCache &cache, Environment e, const Vec &mask) {
  std::string key = mask_key(mask);
  auto it = cache.values.find(key);
  if (it != cache.values.end()) {
    e["factor_hits"] = as<int>(e["factor_hits"]) + 1;
    return it->second;
  }
  auto out = std::make_shared<Factor>();
  out->idx = selected(mask);
  Mat X = columns(owner.B, out->idx);
  QR f = qr_factor(X);
  out->pivot = f.pivot;
  out->Q = f.Q;
  out->T = f.U;
  double tol = 64 * DBL_EPSILON * std::max(X.n_rows, X.n_cols);
  Vec logs(out->idx.size());
  for (size_t j = 0; j < out->idx.size(); ++j) {
    check(R_FINITE(f.U(j, j)) && std::abs(f.U(j, j)) > tol,
          "selected design rank deficient; no repair");
    for (size_t i = 0; i < out->T.n_rows; ++i)
      out->T(i, j) = f.U(i, j) * f.scales[f.pivot[j]];
    logs[j] = std::log(std::abs(out->T(j, j)));
  }
  out->logdet = total(logs);
  List control = e["control"];
  if (cache.order.size() >= size_t(integer(control, "factor_cache"))) {
    cache.values.erase(cache.order.front());
    cache.order.pop_front();
  }
  cache.values[key] = out;
  cache.order.push_back(key);
  e["factor_misses"] = as<int>(e["factor_misses"]) + 1;
  return out;
}
Vec to_z(const Factor &f, const Vec &beta) { return multiply(f.T, subset(beta, f.pivot)); }
Vec from_z(const Factor &f, const Vec &z) {
  Vec solved = backsolve(f.T, z), out(z.size());
  for (size_t j = 0; j < z.size(); ++j)
    out[f.pivot[j]] = solved[j];
  finite(out);
  return out;
}
double normal_sum(const Vec &x, const Vec &center, double sd) {
  Vec out(x.size());
  check(x.size() == center.size(), "normal mean dimensions");
  for (size_t i = 0; i < x.size(); ++i)
    out[i] = R::dnorm(x[i], center[i], sd, true);
  return total(out);
}
double normal_sum(const Vec &x, double sd = 1) { return normal_sum(x, Vec(x.size(), 0), sd); }
double beta_prior(const Factor &f, const Vec &beta, double g) {
  return normal_sum(to_z(f, beta), std::sqrt(g)) + f.logdet;
}
double logadd(double a, double b) {
  double mx = std::max(a, b);
  if (mx == R_NegInf)
    return mx;
  return mx + std::log(std::exp(a - mx) + std::exp(b - mx));
}
double logmask(const Vec &mask, double omega) {
  mask_key(mask);
  double L = mask.size() - 1, J = total(mask) - 1;
  return std::log(omega) + J * std::log1p(-omega) -
         std::log(-std::expm1((L + 1) * std::log1p(-omega))) - R::lchoose(L, J);
}
double model_q(const Vec &to, const Vec &from, double omega, double mix) {
  int L = to.size() - 1;
  if (!L)
    return 0;
  int changed = 0;
  for (size_t i = 0; i < to.size(); ++i)
    changed += to[i] != from[i];
  double flip = changed == 1 ? std::log1p(-mix) - std::log(double(L)) : R_NegInf;
  return logadd(flip, std::log(mix) + logmask(to, omega));
}
Idx sample_without_replacement(int n, int k) {
  check(k >= 0 && k <= n, "invalid subset size");
  Idx pool(n), out;
  std::iota(pool.begin(), pool.end(), 0);
  for (int i = 0; i < k; ++i) {
    int j = sample_index(n - i);
    out.push_back(pool[j]);
    pool[j] = pool[n - i - 1];
  }
  return out;
}
struct MaskDraw {
  Vec mask;
  std::string route;
};
MaskDraw draw_mask(const Vec &current, double omega, double mix) {
  int L = current.size() - 1;
  MaskDraw out{current, "no_optional_knots"};
  if (!L)
    return out;
  if (R::runif(0, 1) < mix) {
    Vec weights(L + 1);
    double sum = 0;
    Idx order(L + 1);
    for (int j = 0; j <= L; ++j) {
      weights[j] = std::exp(j * std::log1p(-omega));
      sum += weights[j];
      order[j] = j + 1;
    }
    for (double &x : weights)
      x /= sum;
    revsort(weights.data(), order.data(), L + 1);
    double u = unif_rand(), cumulative = 0;
    int at = 0;
    while (at < L) {
      cumulative += weights[at];
      if (u <= cumulative)
        break;
      ++at;
    }
    int J = order[at] - 1;
    out.mask = Vec(L + 1, 0);
    out.mask[0] = 1;
    if (J)
      for (int j : sample_without_replacement(L, J))
        out.mask[j + 1] = 1;
    out.route = "prior_mask";
  } else {
    int j = 1 + sample_index(L);
    out.mask[j] = 1 - out.mask[j];
    out.route = "one_flip";
  }
  return out;
}
double beta_q(const Factor &f, const Vec &beta, const Vec &other_eta, double g, double scale,
              double mix) {
  Vec z = to_z(f, beta), center = multiply(f.Q, other_eta, true);
  double variance = (scale * scale) / (1 / g + 1);
  double local = normal_sum(z, center, std::sqrt(variance)), broad = normal_sum(z, std::sqrt(g));
  return f.logdet + logadd(std::log1p(-mix) + local, std::log(mix) + broad);
}
struct Row {
  std::vector<RObject> fields;
  std::vector<std::string> names;
  template <class T> Row &add(const char *name, const T &x) {
    fields.emplace_back(wrap(x));
    names.emplace_back(name);
    return *this;
  }
  List values() const {
    List out(fields.size());
    for (size_t i = 0; i < fields.size(); ++i)
      out[i] = fields[i];
    out.attr("names") = wrap(names);
    return out;
  }
  template <class T> Row &add(const std::string &name, const T &x) { return add(name.c_str(), x); }
};
std::string phase(Environment e, int s) {
  return s <= as<int>(e["burnin"]) ? "burnin" : "sampling";
}
void push(Environment e, const char *slot, List row, int at = -1) {
  check(as<bool>(e["speed1_records"]), "native diagnostics require SPEED1 buffers");
  Environment tables = e["speed1_tables"], counts = e["speed1_counts"];
  if (!tables.exists(slot)) {
    tables[slot] = speed1TableCreate();
    counts[slot] = 0;
  }
  int next = as<int>(counts[slot]) + 1;
  check(at < 0 || next == at, "trace append order differs");
  speed1TableAppend(tables[slot], row);
  counts[slot] = next;
}
bool due(Environment e, int s) {
  List c = e["control"];
  return as<bool>(e["enabled"]) && (s - 1) % integer(c, "every") == 0;
}
double elapsed(std::chrono::steady_clock::time_point start) {
  return std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
}
struct Parameters {
  Vec alpha, g;
  Mat beta, gamma, eta;
  Parameters(Environment frame)
      : alpha(vec(frame["alpha_h"])), g(vec(frame["gh"])),
        beta(as<NumericVector>(frame["psbp_beta_current"]).begin(), as<int>(frame["p2"]),
             as<int>(frame["H"])),
        gamma(as<NumericVector>(frame["psbp_gamma_current"]).begin(), as<int>(frame["p2"]),
              as<int>(frame["H"])),
        eta(as<Mat>(frame["psbp_linear_predictor"])) {}
  Parameters(const Vec &a, const Vec &b, const Vec &mask, const Mat &et, const Vec &gg, int p,
             int H)
      : alpha(a), g(gg), beta(b.data(), p, H), gamma(mask.data(), p, H), eta(et) {}
};
void refresh_eta(Parameters &p, const Mat &B) {
  int H = p.eta.n_cols;
  if (H <= 1)
    return;
  Mat coefficients = p.beta.cols(0, H - 2);
  Mat x = product(B, coefficients);
  p.eta.cols(0, H - 2) = x;
}
struct Adapt {
  double after, gain;
};
Adapt adapt_first(Environment e, int s, double probability) {
  double gain = 0;
  List c = e["control"];
  if (s <= as<int>(e["burnin"])) {
    int count = as<int>(e["adapt_count"]) + 1;
    e["adapt_count"] = count;
    gain = number(c, "gain") /
           R_pow(1 + (count - 1.0) / number(c, "gain_offset"), number(c, "gain_power"));
    double next = as<double>(e["logrho"]) + gain * (probability - number(c, "target"));
    e["logrho"] =
        std::min(std::log(number(c, "rho_max")), std::max(std::log(number(c, "rho_min")), next));
  }
  return {std::exp(as<double>(e["logrho"])), gain};
}
void first_trace(Environment e, int s, const std::string &kernel, const Idx &sticks,
                 const std::string &route, bool accepted, double ap, double ratio, double ll0,
                 double ll1, double prior, double kp, double q, double jumpsq, const Mat &gamma0,
                 const Mat &gamma1, double rho, double gain, double after) {
  if (!as<bool>(e["record"]))
    return;
  int count = as<int>(e["trace_count"]) + 1;
  e["trace_count"] = count;
  std::string names;
  for (int h : sticks) {
    if (!names.empty())
      names += ":";
    names += std::to_string(h + 1);
  }
  int changed = 0;
  bool linear = true;
  for (size_t i = 0; i < gamma0.n_elem; ++i)
    changed += gamma0[i] != gamma1[i];
  for (size_t h = 0; h < gamma1.n_cols; ++h)
    linear = linear && total(column(gamma1, h)) == 1;
  Row row;
  row.add("iteration", s)
      .add("phase", phase(e, s))
      .add("kernel", kernel)
      .add("sticks", names)
      .add("route", route)
      .add("accepted", accepted)
      .add("acceptance_probability", ap)
      .add("log_ratio", ratio)
      .add("log_likelihood", ll1 - ll0)
      .add("log_coefficient_prior", prior)
      .add("log_model_prior", kp)
      .add("log_proposal", q)
      .add("loglik_current", ll0)
      .add("loglik_proposed", ll1)
      .add("proposed_weight_jump_sq_mean", jumpsq)
      .add("accepted_weight_jump_sq_mean", accepted ? jumpsq : 0.0)
      .add("changed_indicators", changed)
      .add("old_optional", total(all(gamma0)) - gamma0.n_cols)
      .add("proposed_optional", total(all(gamma1)) - gamma1.n_cols)
      .add("proposed_linear", linear)
      .add("rho_before", rho)
      .add("rho_after", after)
      .add("adaptation_gain", gain);
  push(e, "attempts", row.values(), count);
}
void collapsed(Owner &owner, Environment e, int s, Parameters &p, const Mat &em,
               bnpmccr_psbp_tails::Cache* tails=nullptr) {
  if (!due(e, s))
    return;
  if (s > as<int>(e["burnin"]) && Rf_isNull(e["frozen"]))
    e["frozen"] = as<double>(e["logrho"]);
  if (!Rf_isNull(e["frozen"]))
    check(as<double>(e["logrho"]) == as<double>(e["frozen"]), "rho changed after burn-in");
  auto start = std::chrono::steady_clock::now();
  List c = e["control"];
  const int H = p.eta.n_cols, pp = p.beta.n_rows;
  double omega = as<double>(e["omega"]);
  Evaluation cur = evaluate(p.alpha, p.eta, em,tails);
  double start_ll = cur.value;
  for (int rep = 0; rep < integer(c, "steps"); ++rep) {
    Idx sticks = sample_without_replacement(H - 1, std::min(H - 1, integer(c, "block_size")));
    std::sort(sticks.begin(), sticks.end());
    double rho = std::exp(as<double>(e["logrho"])), keep = std::sqrt(1 - rho * rho);
    Parameters proposed = p;
    double prior0 = 0, prior1 = 0, qf = 0, qr = 0;
    for (int h : sticks) {
      auto f = factor(owner, owner.first, e, column(p.gamma, h));
      Vec z0 = to_z(*f, subset(column(p.beta, h), f->idx)), z1(z0.size());
      double sqrtg = std::sqrt(p.g[h]);
      for (double &x : z0)
        x /= sqrtg;
      for (size_t j = 0; j < z1.size(); ++j)
        z1[j] = keep * z0[j] + rho * R::rnorm(0, 1);
      proposed.alpha[h] = keep * p.alpha[h] + rho * R::rnorm(0, 1);
      Vec scaled = z1;
      for (double &x : scaled)
        x = sqrtg * x;
      Vec b = from_z(*f, scaled);
      for (size_t j = 0; j < f->idx.size(); ++j)
        proposed.beta(f->idx[j], h) = b[j];
      Vec old = z0, newer = z1;
      old.insert(old.begin(), p.alpha[h]);
      newer.insert(newer.begin(), proposed.alpha[h]);
      prior0 = prior0 + normal_sum(old);
      prior1 = prior1 + normal_sum(newer);
      Vec oldcenter = old, newcenter = newer;
      for (double &x : oldcenter)
        x = keep * x;
      for (double &x : newcenter)
        x = keep * x;
      qf = qf + normal_sum(newer, oldcenter, rho);
      qr = qr + normal_sum(old, newcenter, rho);
    }
    refresh_eta(proposed, owner.B);
    Evaluation value = evaluate(proposed.alpha, proposed.eta, em,tails);
    double ratio = value.value - cur.value;
    check(R_FINITE(ratio), "nonfinite pCN MH ratio");
    double ap = std::exp(std::min(0.0, ratio));
    bool accept = std::log(R::runif(0, 1)) < std::min(0.0, ratio);
    double jumpsq = jump(exp_matrix(value.logpi), exp_matrix(cur.logpi));
    Adapt ad = adapt_first(e, s, ap);
    first_trace(e, s, "pcn_block", sticks, "prior_reversible", accept, ap, ratio, cur.value,
                value.value, prior1 - prior0, 0, qr - qf, jumpsq, columns(p.gamma, sticks),
                columns(p.gamma, sticks), rho, ad.gain, ad.after);
    if (accept) {
      p = std::move(proposed);
      cur = std::move(value);
    }
  }
  if (pp > 1)
    for (int rep = 0; rep < integer(c, "model_steps"); ++rep) {
      int h = sample_index(H - 1);
      Vec mask0 = column(p.gamma, h);
      MaskDraw candidate = draw_mask(mask0, omega, number(c, "model_prior_probability"));
      auto f0 = factor(owner, owner.first, e, mask0),
           f1 = factor(owner, owner.first, e, candidate.mask);
      Vec z(f1->idx.size());
      std::string route;
      if (R::runif(0, 1) < number(c, "model_prior_mix")) {
        for (double &x : z)
          x = R::rnorm(0, std::sqrt(p.g[h]));
        route = "prior_coefficient";
      } else {
        double sd = number(c, "model_scale") / std::sqrt(1 / p.g[h] + 1);
        z = multiply(f1->Q, column(p.eta, h), true);
        for (double &x : z)
          x = x + sd * R::rnorm(0, 1);
        route = "projected_coefficient";
      }
      Vec b1 = from_z(*f1, z);
      Parameters proposed = p;
      proposed.beta.col(h).zeros();
      for (size_t j = 0; j < f1->idx.size(); ++j)
        proposed.beta(f1->idx[j], h) = b1[j];
      refresh_eta(proposed, owner.B);
      Evaluation value = evaluate(p.alpha, proposed.eta, em,tails);
      double prior =
          beta_prior(*f1, b1, p.g[h]) - beta_prior(*f0, subset(column(p.beta, h), f0->idx), p.g[h]);
      double kp = logmask(candidate.mask, omega) - logmask(mask0, omega);
      double qf = model_q(candidate.mask, mask0, omega, number(c, "model_prior_probability")) +
                  beta_q(*f1, b1, column(p.eta, h), p.g[h], number(c, "model_scale"),
                         number(c, "model_prior_mix"));
      double qr = model_q(mask0, candidate.mask, omega, number(c, "model_prior_probability")) +
                  beta_q(*f0, subset(column(p.beta, h), f0->idx), column(proposed.eta, h), p.g[h],
                         number(c, "model_scale"), number(c, "model_prior_mix"));
      double ratio = value.value - cur.value + prior + kp + qr - qf;
      check(R_FINITE(ratio), "nonfinite model MH ratio");
      double ap = std::exp(std::min(0.0, ratio));
      bool accept = std::log(R::runif(0, 1)) < std::min(0.0, ratio);
      double jumpsq = jump(exp_matrix(value.logpi), exp_matrix(cur.logpi));
      first_trace(e, s, "model_block", Idx{h}, candidate.route + ":" + route, accept, ap, ratio,
                  cur.value, value.value, prior, kp, qr - qf, jumpsq, Mat(mask0.data(), pp, 1),
                  Mat(candidate.mask.data(), pp, 1), NA_REAL, 0, NA_REAL);
      if (accept) {
        put_column(proposed.gamma, h, candidate.mask);
        p = std::move(proposed);
        cur = std::move(value);
      }
    }
  if (s <= as<int>(e["burnin"]))
    e["frozen"] = R_NilValue;
  if (as<bool>(e["record"])) {
    Row row;
    row.add("iteration", s)
        .add("phase", phase(e, s))
        .add("seconds", elapsed(start))
        .add("loglik_before", start_ll)
        .add("loglik_after", cur.value)
        .add("rho", std::exp(as<double>(e["logrho"])))
        .add("factor_hits", as<int>(e["factor_hits"]))
        .add("factor_misses", as<int>(e["factor_misses"]));
    push(e, "cycles", row.values());
  }
  ++owner.collapsed_cycles;
}
std::pair<Vec, Vec> targets(const Vec &a, const Vec &b) {
  check(!a.empty() && a.size() == b.size(), "transport target dimensions");
  Vec first(a.size()), second(a.size());
  for (size_t i = 0; i < a.size(); ++i) {
    check(R_FINITE(a[i]) && R_FINITE(b[i]), "nonfinite transport probit");
    double la, sa, lb, sb;
    bnpmccr_opt9::normal_log_pair(a[i], la, sa);
    bnpmccr_opt9::normal_log_pair(b[i], lb, sb);
    double ln = sa + lb, remainder = logadd(la, sa + sb);
    auto quantile = [](double lo, double hi) {
      return lo <= hi ? R::qnorm(lo, 0, 1, true, true) : R::qnorm(hi, 0, 1, false, true);
    };
    first[i] = quantile(ln, remainder);
    second[i] = quantile(la - remainder, sa + sb - remainder);
  }
  finite(first);
  finite(second);
  return {first, second};
}
Vec probit(const Parameters &p, int h) {
  Vec a = column(p.eta, h);
  for (double &x : a)
    x = p.alpha[h] + x;
  return a;
}
struct Center {
  std::shared_ptr<Factor> f;
  double alpha, rms, maximum;
  Vec z;
};
Center center(Owner &owner, Environment e, const Vec &mask, const Vec &target) {
  Center out;
  out.f = factor(owner, owner.second, e, mask);
  const Factor &f = *out.f;
  int n = owner.B.n_rows, d = f.idx.size();
  Vec u(d), qy = multiply(f.Q, target, true);
  for (int j = 0; j < d; ++j)
    u[j] = total(column(f.Q, j));
  double den = n - dot_sum(u, u);
  check(R_FINITE(den) && den > 64 * DBL_EPSILON * n,
        "intercept/design not independently represented");
  out.alpha = (total(target) - dot_sum(u, qy)) / den;
  out.z = qy;
  for (int j = 0; j < d; ++j)
    out.z[j] = qy[j] - u[j] * out.alpha;
  Vec fitted = multiply(f.Q, out.z), residual(n);
  for (int i = 0; i < n; ++i) {
    fitted[i] = out.alpha + fitted[i];
    residual[i] = target[i] - fitted[i];
  }
  out.rms = std::sqrt(mean_square(residual));
  out.maximum = maxabs(residual);
  return out;
}
struct Draw {
  double alpha;
  Vec beta;
  std::string route;
};
Draw draw_center(const Center &c, double g, double scale, double mix, int n) {
  bool broad = mix > 0 && R::runif(0, 1) < mix;
  Draw out;
  Vec z(c.f->idx.size());
  if (broad) {
    out.alpha = R::rnorm(0, 1);
    for (double &x : z)
      x = R::rnorm(0, std::sqrt(g));
  } else {
    out.alpha = R::rnorm(c.alpha, scale / std::sqrt(n + 1.0));
    for (size_t j = 0; j < z.size(); ++j)
      z[j] = R::rnorm(c.z[j], scale / std::sqrt(1 + 1 / g));
  }
  out.beta = from_z(*c.f, z);
  out.route = broad ? "prior" : "projected";
  return out;
}
double center_q(const Center &c, double alpha, const Vec &beta, double g, double scale, double mix,
                int n) {
  Vec z = to_z(*c.f, beta);
  double a = R::dnorm(alpha, c.alpha, scale / std::sqrt(n + 1.0), true) +
             normal_sum(z, c.z, scale / std::sqrt(1 + 1 / g));
  double b = R::dnorm(alpha, 0, 1, true) + normal_sum(z, std::sqrt(g));
  double ans = mix == 0 ? a : logadd(std::log1p(-mix) + a, std::log(mix) + b);
  return c.f->logdet + ans;
}
double pair_prior(Owner &owner, Environment e, const Parameters &p, int left) {
  Vec out(2);
  for (int j = 0; j < 2; ++j) {
    int h = left + j;
    auto f = factor(owner, owner.second, e, column(p.gamma, h));
    out[j] = R::dnorm(p.alpha[h], 0, 1, true) +
             beta_prior(*f, subset(column(p.beta, h), f->idx), p.g[h]);
  }
  return total(out);
}
struct Candidate {
  Parameters p;
  double prior = 0, qf = 0, qr = 0, rms = NA_REAL, reverse_rms = NA_REAL;
  std::string route;
  bool coefficient_route_missing = true;
  explicit Candidate(const Parameters &x) : p(x) {}
};
Candidate candidate(Owner &owner, Environment e, const Parameters &p, int left, bool transport) {
  Candidate out(p);
  Parameters &next = out.p;
  int right = left + 1, H = p.eta.n_cols, n = p.eta.n_rows;
  check(left >= 0 && right < H - 1, "only adjacent real sticks can move");
  std::swap(next.alpha[left], next.alpha[right]);
  std::swap(next.g[left], next.g[right]);
  next.beta.swap_cols(left, right);
  next.gamma.swap_cols(left, right);
  next.eta.swap_cols(left, right);
  if (!transport)
    return out;
  List control = e["control"];
  double scale = number(control, "proposal_scale"), mix = number(control, "prior_mix");
  auto t = targets(probit(p, left), probit(p, right));
  // Construct both centers before drawing, exactly as in the R coordinator.
  Center ca = center(owner, e, column(next.gamma, left), t.first);
  Center cb = center(owner, e, column(next.gamma, right), t.second);
  Center centers[] = {ca, cb};
  std::string routes;
  for (int j = 0; j < 2; ++j) {
    int h = left + j;
    const Center &ce = centers[j];
    Draw d = draw_center(ce, next.g[h], scale, mix, n);
    next.alpha[h] = d.alpha;
    next.beta.col(h).zeros();
    for (size_t k = 0; k < ce.f->idx.size(); ++k)
      next.beta(ce.f->idx[k], h) = d.beta[k];
    put_column(next.eta, h, multiply(owner.B, column(next.beta, h)));
    out.qf = out.qf + center_q(ce, next.alpha[h], subset(column(next.beta, h), ce.f->idx),
                               next.g[h], scale, mix, n);
    if (j)
      routes += ":";
    routes += d.route;
  }
  refresh_eta(next, owner.B);
  auto back = targets(probit(next, left), probit(next, right));
  Center ba = center(owner, e, column(p.gamma, left), back.first);
  Center bb = center(owner, e, column(p.gamma, right), back.second);
  Center backwards[] = {ba, bb};
  for (int j = 0; j < 2; ++j) {
    int h = left + j;
    const Center &ce = backwards[j];
    out.qr = out.qr +
             center_q(ce, p.alpha[h], subset(column(p.beta, h), ce.f->idx), p.g[h], scale, mix, n);
  }
  double new_prior = pair_prior(owner, e, next, left);
  double old_prior = pair_prior(owner, e, p, left);
  out.prior = new_prior - old_prior;
  out.rms = std::sqrt(bnpmccr_native::mean(Vec{ca.rms * ca.rms, cb.rms * cb.rms}));
  out.reverse_rms = std::sqrt(bnpmccr_native::mean(Vec{ba.rms * ba.rms, bb.rms * bb.rms}));
  out.route = routes;
  out.coefficient_route_missing = false;
  return out;
}
Mat component_entries(const List &r) {
  Mat first = as<Mat>(r[0]);
  int m = first.n_rows, H = r.size(), pairs = m * (m - 1) / 2;
  Mat out(pairs, H);
  for (int h = 0; h < H; ++h) {
    Mat a = as<Mat>(r[h]);
    int k = 0;
    for (int j = 0; j < m; ++j)
      for (int i = j + 1; i < m; ++i)
        out(k++, h) = a(i, j);
  }
  return out;
}
void swap_list(List &a, int left) {
  RObject value = a[left];
  a[left] = a[left + 1];
  a[left + 1] = value;
}
void order_step(Owner &owner, Environment e, int s, Parameters &p, Mat em, List &r, List &inv,
                List &d, List &sigma, List &invsigma,bnpmccr_psbp_tails::Cache* tails=nullptr) {
  if (!due(e, s))
    return;
  check(s > as<int>(e["last_iteration"]) && s <= as<int>(e["S"]), "order iteration mismatch");
  e["last_iteration"] = s;
  auto start = std::chrono::steady_clock::now();
  List c = e["control"];
  Evaluation cur = evaluate(p.alpha, p.eta, em,tails);
  double start_ll = cur.value;
  int H = p.eta.n_cols;
  Idx probes = indices(e["probe_rows"]);
  IntegerVector ids = clone(as<IntegerVector>(e["ids"]));
  for (int rep = 0; rep < integer(c, "steps"); ++rep) {
    int left = sample_index(H - 2), right = left + 1;
    bool transport = R::runif(0, 1) < number(c, "transport_probability");
    Candidate cand = candidate(owner, e, p, left, transport);
    Mat ep = permute(em, left, right);
    Evaluation prop = evaluate(cand.p.alpha, cand.p.eta, ep,tails);
    double dll = prop.value - cur.value, ratio = dll + cand.prior + cand.qr - cand.qf;
    check(R_FINITE(ratio), "nonfinite order MH ratio");
    double ap = std::exp(std::min(0.0, ratio)), logu = std::log(R::runif(0, 1));
    bool accepted = logu < std::min(0.0, ratio);
    Mat oldw = exp_matrix(cur.logpi), neww = exp_matrix(prop.logpi),
        idealw = permute(oldw, left, right);
    double weight_error = std::sqrt(jump(neww, idealw)), mix_error = 0, mixture_jump = 0;
    for (int h = 0; h < H; ++h)
      for (size_t i = 0; i < em.n_rows; ++i) {
        int oldh = h == left ? right : h == right ? left : h;
        double diff = (prop.logpi(i, h) + ep(i, h)) - (cur.logpi(i, oldh) + em(i, oldh));
        mix_error = std::max(mix_error, std::abs(diff));
      }
    Mat comp = component_entries(r);
    if (comp.n_rows) {
      Mat c0 = product(take_rows(oldw, probes), Mat(comp.t()));
      Mat moved = permute(comp, left, right);
      Mat c1 = product(take_rows(neww, probes), Mat(moved.t()));
      mixture_jump = jump(c1, c0);
    }
    if (as<bool>(e["record"])) {
      Row row;
      row.add("iteration", s)
          .add("phase", phase(e, s))
          .add("attempt", rep + 1)
          .add("route", transport ? "transport" : "carry")
          .add("left", left + 1)
          .add("right", right + 1)
          .add("accepted", accepted)
          .add("acceptance_probability", ap)
          .add("log_uniform", logu)
          .add("log_ratio", ratio)
          .add("log_likelihood", dll)
          .add("log_coefficient_prior", cand.prior)
          .add("log_model_prior", 0.0)
          .add("log_g_prior", 0.0)
          .add("log_atom_prior", 0.0)
          .add("log_jacobian", 0.0)
          .add("log_proposal", cand.qr - cand.qf)
          .add("log_q_forward", cand.qf)
          .add("log_q_reverse", cand.qr)
          .add("projection_rms", cand.rms)
          .add("reverse_projection_rms", cand.reverse_rms)
          .add("full_weight_swap_rms", weight_error)
          .add("permuted_log_joint_max_error", mix_error)
          .add("latent_covariance_probe_jump_sq_mean", mixture_jump)
          .add("accepted_latent_covariance_probe_jump_sq_mean", accepted ? mixture_jump : 0.0)
          .add("weight_jump_sq_mean", jump(neww, oldw))
          .add("accepted_weight_jump_sq_mean", accepted ? jump(neww, oldw) : 0.0)
          .add("left_optional_before", total(column(p.gamma, left)) - 1)
          .add("left_optional_proposed", total(column(cand.p.gamma, left)) - 1)
          .add("right_optional_before", total(column(p.gamma, right)) - 1)
          .add("right_optional_proposed", total(column(cand.p.gamma, right)) - 1)
          .add("left_g_before", p.g[left])
          .add("right_g_before", p.g[right])
          .add("left_lineage_before", int(ids[left]))
          .add("right_lineage_before", int(ids[right]));
      if (cand.coefficient_route_missing)
        row.add("coefficient_route", CharacterVector::create(NA_STRING));
      else
        row.add("coefficient_route", cand.route);
      push(e, "attempts", row.values());
    }
    if (accepted) {
      swap_list(r, left);
      swap_list(inv, left);
      swap_list(d, left);
      swap_list(sigma, left);
      swap_list(invsigma, left);
      p = std::move(cand.p);
      em = std::move(ep);
      cur = std::move(prop);
      int temp = ids[left];
      ids[left] = ids[right];
      ids[right] = temp;
    }
  }
  e["ids"] = ids;
  if (as<bool>(e["record"])) {
    Row row;
    row.add("iteration", s)
        .add("phase", phase(e, s))
        .add("seconds", elapsed(start))
        .add("loglik_before", start_ll)
        .add("loglik_after", cur.value)
        .add("factor_hits", as<int>(e["factor_hits"]))
        .add("factor_misses", as<int>(e["factor_misses"]));
    push(e, "cycles", row.values());
  }
  ++owner.order_cycles;
}
void record_first(Environment e, int s, const Parameters &p, const List &r,
                  const NumericVector &counts) {
  List control = e["control"];
  if (!as<bool>(e["record"]) || (s - 1) % integer(control, "record_every") != 0)
    return;
  int idx = as<int>(e["record_idx"]) + 1;
  e["record_idx"] = idx;
  Idx probes = indices(e["probe_rows"]);
  Mat w = exp_matrix(log_weights(p.alpha, take_rows(p.eta, probes)));
  for (size_t i = 0; i < w.n_rows; ++i) {
    Vec row(w.n_cols);
    for (size_t h = 0; h < w.n_cols; ++h)
      row[h] = w(i, h);
    check(std::abs(total(row) - 1) <= 1e-10, "recorded weights do not sum to one");
  }
  Mat comp = component_entries(r);
  Mat mix = product(w, Mat(comp.t()));
  Mat first = as<Mat>(r[0]);
  int m = first.n_rows;
  Row weights, mixtures, states;
  for (Row *row : {&weights, &mixtures, &states})
    row->add("iteration", s).add("phase", phase(e, s));
  for (size_t h = 0; h < w.n_cols; ++h)
    for (size_t j = 0; j < w.n_rows; ++j)
      weights.add("pi" + std::to_string(h + 1) + "_probe" + std::to_string(j + 1), w(j, h));
  int k = 0;
  for (int col = 0; col < m; ++col)
    for (int row = col + 1; row < m; ++row) {
      for (size_t j = 0; j < w.n_rows; ++j)
        mixtures.add("C" + std::to_string(row + 1) + "_" + std::to_string(col + 1) + "_probe" +
                         std::to_string(j + 1),
                     mix(j, k));
      ++k;
    }
  for (size_t h = 0; h < w.n_cols; ++h) {
    states.add("count_h" + std::to_string(h + 1), double(counts[h]));
    if (h + 1 < w.n_cols)
      states.add("alpha_h" + std::to_string(h + 1), p.alpha[h])
          .add("knots_h" + std::to_string(h + 1), total(column(p.gamma, h)) - 1)
          .add("mask_h" + std::to_string(h + 1), mask_key(column(p.gamma, h)));
  }
  push(e, "weights", weights.values(), idx);
  push(e, "mixture", mixtures.values(), idx);
  push(e, "states", states.values(), idx);
}
void record_second(Environment e, int s, const Parameters &p, const List &r,
                   const NumericVector &counts) {
  List control = e["control"];
  if (!as<bool>(e["record"]) || (s - 1) % integer(control, "record_every") != 0)
    return;
  IntegerVector ids = e["ids"];
  Row states, probits;
  states.add("iteration", s).add("phase", phase(e, s));
  probits.add("iteration", s).add("phase", phase(e, s));
  for (size_t h = 0; h < p.eta.n_cols; ++h) {
    std::string key = std::to_string(h + 1);
    states.add("lineage_h" + key, int(ids[h])).add("count_h" + key, double(counts[h]));
    if (h + 1 < p.eta.n_cols)
      states.add("mask_h" + key, mask_key(column(p.gamma, h)))
          .add("knots_h" + key, total(column(p.gamma, h)) - 1)
          .add("g_h" + key, p.g[h]);
    Mat a = as<Mat>(r[h]);
    for (size_t col = 0; col < a.n_cols; ++col)
      for (size_t row = col + 1; row < a.n_rows; ++row)
        states.add("R_h" + key + "_" + std::to_string(row + 1) + "_" + std::to_string(col + 1),
                   a(row, col));
  }
  Idx probes = indices(e["probe_rows"]);
  for (size_t h = 0; h + 1 < p.eta.n_cols; ++h)
    for (size_t j = 0; j < probes.size(); ++j)
      probits.add("eta_h" + std::to_string(h + 1) + "_probe" + std::to_string(j + 1),
                  p.alpha[h] + p.eta(probes[j], h));
  push(e, "states", states.values());
  push(e, "probits", probits.values());
}
Owner &owned(SEXP handle) {
  check(TYPEOF(handle) == EXTPTRSXP &&
            R_ExternalPtrTag(handle) == Rf_install("bnpmccr_native_psbp_v1") &&
            R_ExternalPtrAddr(handle),
        "invalid owner");
  return *static_cast<Owner *>(R_ExternalPtrAddr(handle));
}
struct Timer {
  bool enabled;
  explicit Timer(bool on) : enabled(on) {}
  void enter(const char *name) {
    if (enabled)
      bnpmccr_timing::state().enter(name);
  }
  void exit() {
    if (enabled)
      bnpmccr_timing::state().leave();
  }
};
void add_counter(Environment frame, const char *key, const IntegerVector &amount) {
  NumericVector value = clone(as<NumericVector>(frame[key]));
  for (int j = 0; j < amount.size(); ++j)
    value[j] += amount[j];
  frame[key] = value;
}
void write_parameters(Environment frame, const Parameters &p) {
  frame["alpha_h"] = rv(p.alpha);
  frame["psbp_beta_current"] = rv(all(p.beta));
  frame["psbp_gamma_current"] = rv(all(p.gamma));
  frame["psbp_linear_predictor"] = p.eta;
}
} // namespace

std::string nativePsbpVersion() { return "native_psbp_membership_transitions_v1"; }
// [[Rcpp::export(rng = false)]]
SEXP nativePsbpCreate(Environment frame) {
  check_arithmetic();
  Mat B = as<Mat>(frame["psbp_basis_matrix"]);
  check(B.n_rows > 0 && B.n_cols > 0 && B.is_finite(), "invalid design");
  XPtr<Owner> ptr(new Owner(B), true);
  R_SetExternalPtrTag(ptr, Rf_install("bnpmccr_native_psbp_v1"));
  return ptr;
}
// Internal bridge for the complete native loop. These histories are private to
// one fitting activation; retain one owned copy instead of cloning S x (H-1)
// entries on every iteration. Standalone nativePsbpStep keeps its old behavior.
void nativePsbpOwnHistory(SEXP handle, Environment frame) {
  Owner &owner = owned(handle);
  check(!owner.history_owned && owner.sweeps == 0, "history ownership must precede iteration 1");
  owner.reached_history = clone(as<IntegerMatrix>(frame["psbp_reached_history"]));
  owner.knot_history = clone(as<IntegerMatrix>(frame["psbp_knot_history"]));
  frame["psbp_reached_history"] = owner.reached_history;
  frame["psbp_knot_history"] = owner.knot_history;
  owner.history_owned = true;
}
void nativePsbpStep(SEXP handle, Environment frame, int iteration) {
  Owner &owner = owned(handle);
  Parameters p(frame);
  Environment e1 = frame["psbprop1"], e2 = frame["psbprop2"];
  const int H = as<int>(frame["H"]), n = as<int>(frame["n"]), pp = as<int>(frame["p2"]),
            burnin = as<int>(frame["burnin"]);
  Timer timer(as<bool>(frame["profile_on"]));
  bool first = due(e1, iteration), second = due(e2, iteration);
  bnpmccr_psbp_tails::Cache tails(n,(first||second)?H:1);
  List r = as<List>(frame["RCurr"]), inv = as<List>(frame["invRCurr"]), d = as<List>(frame["D"]);
  List sigma = as<List>(frame["Sigma"]), invsigma = as<List>(frame["invSigma"]);
  if (second) {r=clone(r);inv=clone(inv);d=clone(d);sigma=clone(sigma);invsigma=clone(invsigma);}
  NumericMatrix latent=frame["latent_z"];
  const Mat z(latent.begin(),latent.nrow(),latent.ncol(),false,true);
  Mat em;
  bool shared = first && second;
  if (shared) {
    timer.enter("shared_psbp_emissions");
    em = emissions(z, r, inv);
    frame["speed1_emission_builds"] = as<int>(frame["speed1_emission_builds"]) + 1;
    timer.exit();
  }
  if (first) {
    timer.enter("psbp_collapsed_block");
    if (!shared)
      em = emissions(z, r, inv);
    collapsed(owner, e1, iteration, p, em,&tails);
    timer.exit();
  }
  if (second) {
    timer.enter("psbp_adjacent_order_block");
    if (!shared)
      em = emissions(z, r, inv);
    order_step(owner, e2, iteration, p, em, r, inv, d, sigma, invsigma,&tails);
    timer.exit();
  }
  frame["speed1_emissions"] = R_NilValue;
  timer.enter("membership");
  List member;
  {
    // The exported outer step already owns the live R RNG state. The existing
    // row sampler has an explicit RNGScope: suppress only its nested reload /
    // writeback, which would otherwise rewind the preceding PSBP draws.
    Rcpp::SuspendRNGSynchronizationScope nested;
    member = membershipOpt8WithTails(av(p.alpha),p.eta,z,r,inv,frame["opt2_cache"],true,false,&tails);
  }
  IntegerVector labels = member["labels"], counts = member["counts"];
  NumericVector num = clone(as<NumericVector>(frame["num_pi"]));
  for (int h = 0; h < H; ++h)
    num[h] = counts[h];
  frame["component_membership"] = labels;
  frame["num_pi"] = num;
  frame["membership_rows"] = member["rows"];
  double minimum = as<double>(member["min_log_weight"]),
         below = as<double>(member["below_old_floor"]);
  frame["psbp_min_log_weight"] = std::min(as<double>(frame["psbp_min_log_weight"]), minimum);
  frame["psbp_below_old_floor"] = as<double>(frame["psbp_below_old_floor"]) + below;
  if (iteration > burnin) {
    frame["psbp_min_log_weight_post"] =
        std::min(as<double>(frame["psbp_min_log_weight_post"]), minimum);
    frame["psbp_below_old_floor_post"] = as<double>(frame["psbp_below_old_floor_post"]) + below;
  }
  timer.exit();
  timer.enter("psbp_latent");
  NumericMatrix zstar(n, H - 1);
  std::fill(zstar.begin(), zstar.end(), NA_REAL);
  bnpmccr_fill_psbp_latent(labels,p.eta.memptr(),n,p.eta.n_cols,p.alpha.data(),
                          p.alpha.size(),zstar,H);
  frame["z_star"] = zstar;
  timer.exit();
  timer.enter("psbp_parameters");
  // Direct calls reuse the already-compiled, unchanged OPT8 and PSBP kernels.
  // Their option access uses R's C API; neither evaluates an R function.
  const Mat latent_sticks(zstar.begin(),n,H-1,false,true);
  const arma::vec gamma_view(p.gamma.memptr(),p.gamma.n_elem,false,true);
  const arma::vec beta_view(p.beta.memptr(),p.beta.n_elem,false,true);
  bnpmccr_psbp::State result=updateDPParametersNative(H,pp,as<arma::ivec>(labels),
      gamma_view,owner.B,latent_sticks,av(p.g),as<double>(frame["omegaC"]),
      as<arma::ivec>(frame["num_pi2"]),av(p.alpha),beta_view,p.eta,frame["opt2_cache"]);
  p.gamma = Mat(result.gamma.memptr(),pp,H);
  p.beta = Mat(result.beta.memptr(),pp,H);
  p.alpha = Vec(result.alpha.begin(),result.alpha.end());
  p.eta = std::move(result.eta);
  p.g = Vec(result.g.begin(),result.g.end());
  write_parameters(frame, p);
  frame["gh"] = wrap(result.g);
  frame["RCurr"] = r;
  frame["invRCurr"] = inv;
  frame["D"] = d;
  frame["Sigma"] = sigma;
  frame["invSigma"] = invsigma;
  // c() drops the column-matrix attributes returned by Armadillo ivec.
  IntegerVector reached = as<IntegerVector>(wrap(result.reached));
  reached = clone(reached);
  reached.attr("dim") = R_NilValue;
  IntegerVector knots = as<IntegerVector>(wrap(result.knots));
  frame["num_pi2"] = reached;
  IntegerMatrix rh = owner.history_owned ? as<IntegerMatrix>(owner.reached_history)
                                         : clone(as<IntegerMatrix>(frame["psbp_reached_history"]));
  IntegerMatrix kh = owner.history_owned ? as<IntegerMatrix>(owner.knot_history)
                                         : clone(as<IntegerMatrix>(frame["psbp_knot_history"]));
  IntegerVector empty_count(H - 1), single(H - 1), multiple(H - 1);
  for (int h = 0; h < H - 1; ++h) {
    rh(iteration - 1, h) = reached[h];
    kh(iteration - 1, h) = knots[h];
    empty_count[h] = reached[h] == 0;
    single[h] = reached[h] == 1;
    multiple[h] = reached[h] > 1;
  }
  frame["psbp_reached_history"] = rh;
  frame["psbp_knot_history"] = kh;
  add_counter(frame, "psbp_empty_count", empty_count);
  add_counter(frame, "psbp_single_count", single);
  add_counter(frame, "psbp_multiple_count", multiple);
  if (iteration > burnin) {
    add_counter(frame, "psbp_empty_count_post", empty_count);
    add_counter(frame, "psbp_single_count_post", single);
    add_counter(frame, "psbp_multiple_count_post", multiple);
  }
  if (as<bool>(frame["psbp_check_state"])) {
    double error = 0, maximum = 1;
    if (H > 1) {
      Mat expected = product(owner.B, Mat(p.beta.cols(0, H - 2)));
      for (int h = 0; h < H - 1; ++h)
        for (int i = 0; i < n; ++i) {
          check(R_FINITE(p.eta(i, h)), "nonfinite predictor audit");
          error = std::max(error, std::abs(expected(i, h) - p.eta(i, h)));
          maximum = std::max(maximum, std::abs(p.eta(i, h)));
        }
    }
    check(error <= 128 * DBL_EPSILON * maximum, "PSBP predictor cache mismatch");
    frame["psbp_check_count"] = as<int>(frame["psbp_check_count"]) + 1;
    double previous = as<double>(frame["psbp_max_predictor_error"]);
    frame["psbp_max_predictor_error"] = std::max(R_FINITE(previous) ? previous : 0.0, error);
    if (iteration > burnin) {
      frame["psbp_check_count_post"] = as<int>(frame["psbp_check_count_post"]) + 1;
      double old = as<double>(frame["psbp_max_predictor_error_post"]);
      frame["psbp_max_predictor_error_post"] = std::max(R_FINITE(old) ? old : 0.0, error);
    }
  }
  ++owner.sweeps;
  owner.membership_draws += n;
  ++owner.dp_updates;
  bnpmccr_timing::count("psbp_tail_column_hits",tails.hits);
  bnpmccr_timing::count("psbp_tail_column_misses",tails.misses);
  // As in the R path, psbp_parameters remains entered until the driver starts C1.
}
void nativePsbpRecord(SEXP handle, Environment frame, int iteration) {
  Owner &owner = owned(handle);
  Parameters p(frame);
  List r = frame["RCurr"];
  Environment e1 = frame["psbprop1"], e2 = frame["psbprop2"];
  NumericVector counts = frame["num_pi"];
  Timer timer(as<bool>(frame["profile_on"]));
  timer.enter("psbp_collapsed_diagnostics");
  record_first(e1, iteration, p, r, counts);
  timer.exit();
  if (as<bool>(e2["record"]))
    timer.enter("psbp_adjacent_order_diagnostics");
  record_second(e2, iteration, p, r, counts);
  if (as<bool>(e2["record"]))
    timer.exit();
  ++owner.records;
}
// [[Rcpp::export(rng = false)]]
List nativePsbpInfo(SEXP handle) {
  Owner &c = owned(handle);
  return List::create(_["version"] = nativePsbpVersion(), _["sweeps"] = c.sweeps,
                      _["collapsed_cycles"] = c.collapsed_cycles,
                      _["order_cycles"] = c.order_cycles,
                      _["membership_draws"] = c.membership_draws,
                      _["parameter_updates"] = c.dp_updates, _["end_iteration_records"] = c.records,
                      _["uses_R_callbacks"] = false, _["outer_loop_in_R"] = true);
}
// Internal deterministic checks exercise the same production numerical paths.

