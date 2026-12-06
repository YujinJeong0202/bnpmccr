// [[Rcpp::depends(RcppArmadillo)]]
#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC optimize("fp-contract=off")
#endif
#ifdef __clang__
#pragma clang fp contract(off)
#endif
#include "bnpmccr_sampler_state.h"
#include "bnpmccr_binomial_mala.h"
#include "bnpmccr_opt4_moments.h"
#include "bnpmccr_opt2_cache.h"
#include "bnpmccr_joint_esjd.h"
#include "bnpmccr_tempered_path.h"
using namespace Rcpp;

// Complete margin transitions, called directly from native_sampler.cpp.
// Initialization/output assembly are in R; the entire MCMC loop and all
// proposals run in C++, without R function callbacks.
Rcpp::List speed5UpdateCoefficientMH(SEXP speed5_design, int k, std::string responseType,
                                     const arma::mat &ZCurr, const arma::mat &WB,
                                     const Rcpp::List &invRCurr, const arma::ivec &membership,
                                     const Rcpp::List &RCurr, const arma::vec &gamma_current,
                                     const arma::vec &gamma_proposed, const arma::vec &beta_current,
                                     int p, int num_basis, const arma::vec &sub_g,
                                     const arma::mat &blockPriorInv, const arma::vec &Rh,
                                     const arma::mat &Y, const arma::vec &proposal_scale,
                                     const arma::vec &dcorrection, double parameter,
                                     double logpriorgamma, SEXP opt2_cache, SEXP opt3d_cache,
                                     SEXP opt4_margin, bool verify, SEXP opt9_design);
NumericVector compute_Rh(List invRCurr, IntegerVector Z_ind, int k, SEXP opt3d_cache);
NumericVector compute_zeta(NumericMatrix, List, IntegerVector, int, SEXP);
List speed6ConjugateUpdate(IntegerVector, const arma::mat &, const arma::mat &, const arma::mat &,
                           const arma::mat &, const arma::vec &, const arma::mat &,
                           const arma::mat &, CharacterVector, const arma::vec &, int, int, int,
                           int, int, double, const arma::vec &, const arma::vec &,
                           const arma::mat &, const arma::mat &, const List &, const arma::ivec &,
                           SEXP, SEXP, SEXP, bool, bnpmccr_swap::State*, int);
List updateLogDiffLike(const List &, const IntegerVector &, const arma::mat &, int,
                       const arma::vec &, const arma::vec &, const arma::mat &, const arma::mat &,
                       SEXP, SEXP, SEXP);
arma::mat updateZCurr(const List &, const IntegerVector &, arma::mat, int, const arma::mat &,
                      const arma::mat &, SEXP, SEXP);
List speed1GammaColumn(const NumericVector &y, const NumericVector &eta, const NumericMatrix &Z,
                       int k, double shape, const IntegerVector &labels, const List &invR,
                       SEXP opt2_cache, SEXP opt3d_cache);
List countNormalBounds(const arma::vec &, const arma::vec &, const std::string &, double, SEXP);
List speed1CountPair(const List &, const IntegerVector &, const arma::mat &, int, const arma::vec &,
                     const arma::vec &, const arma::vec &, const arma::vec &, SEXP, SEXP, SEXP,
                     SEXP);
NumericVector speed1CountRefresh(const List &, const IntegerVector &, const arma::mat &, int,
                                 const arma::vec &, const arma::vec &, SEXP, SEXP);
SEXP prepareMarginMoments(const List &, const IntegerVector &, const arma::mat &, int, SEXP);
void releaseMarginMoments(SEXP);
SEXP speed1TableCreate();
void speed1TableAppend(SEXP handle, List row);
namespace {
using namespace bnpmccr_native;
struct Value {
  double ll;
  Vec z, lower, upper, rows;
};
struct Entry {
  Vec eta;
  std::shared_ptr<Value> value;
};
struct Pair {
  std::shared_ptr<Value> current, proposed;
};
struct Likelihood {
  NumericVector y;
  NumericMatrix &Z;
  int k;
  double shape;
  const IntegerVector &labels;
  const List &invR;
  SEXP cache, conditionals;
  std::vector<Entry> entries;
  int hits = 0, misses = 0, refreshes = 0;
  std::string type = "gamma";
  List correlations;
  SEXP moments = R_NilValue;
  bool gamma_prepared = false;
  Vec gamma_diagonal, gamma_cross_buffer;
  std::vector<Vec> gamma_precision;
  Likelihood(const Vec &yy, NumericMatrix &zz, int kk, double sh, const IntegerVector &lab,
             const List &ir, SEXP ca, SEXP co)
      : y(rv(yy)), Z(zz), k(kk), shape(sh), labels(lab), invR(ir), cache(ca), conditionals(co) {}
  std::shared_ptr<Value> evaluate(const Vec &eta) {
    // Same Rmath calls and row arithmetic as speed1GammaColumn, directly in
    // owned C++ buffers. A Likelihood never spans a change of labels, invR or
    // another latent column; its own column is deliberately not used below.
    const int n=y.size(),m=Z.ncol(),col=k-1;
    require(k>=1&&k<=m&&Z.nrow()==n&&eta.size()==size_t(n)&&labels.size()==n,
            "Gamma likelihood dimensions differ");
    auto* workspace=bnpmccr_opt2::workspace(cache);
    const arma::mat paired=bnpmccr_opt2::gamma_pair(workspace,y.begin(),eta.data(),n,shape);
    return reduce_gamma(paired);
  }
  std::pair<std::shared_ptr<Value>,std::shared_ptr<Value>> evaluate_two(const Vec& a,const Vec& b) {
    require(k>=1&&k<=Z.ncol()&&Z.nrow()==y.size()&&a.size()==size_t(y.size())&&
            b.size()==a.size()&&labels.size()==y.size(),"Gamma likelihood dimensions differ");
    auto paired=bnpmccr_opt2::gamma_pair_two(bnpmccr_opt2::workspace(cache),y.begin(),
                                           a.data(),b.data(),a.size(),shape);
    auto first=reduce_gamma(paired.first);
    auto second=reduce_gamma(paired.second);
    return {first,second};
  }
  std::shared_ptr<Value> reduce_gamma(const arma::mat& paired) {
    const int n=y.size(),m=Z.ncol(),col=k-1;
    const double* zz=paired.colptr(0);
    const double* dd=paired.colptr(1);
    if(!gamma_prepared) {
      gamma_diagonal.resize(n);gamma_cross_buffer.resize(n);
      gamma_precision.resize(m);
      for(int j=0;j<m;++j)if(j!=col)gamma_precision[j].resize(n);
      for(int i=0;i<n;++i) {
        const int h=bnpmccr_c4::component_index(labels[i],invR.size());
        NumericMatrix P=invR[h];
        require(P.nrow()>=m&&P.ncol()>=m,"Gamma precision dimensions differ");
        gamma_diagonal[i]=1.0-P(col,col);
        for(int j=0;j<m;++j)if(j!=col)gamma_precision[j][i]=P(col,j);
      }
      gamma_prepared=true;
    }
    long double density_sum=0,diagonal_sum=0;
    for(int i=0;i<n;++i) {
      double diagonal=0.0;
      diagonal+=std::pow(zz[i],2.0)*gamma_diagonal[i];
      require(R_FINITE(dd[i])&&R_FINITE(diagonal),"nonfinite Gamma likelihood row");
      density_sum+=dd[i];diagonal_sum+=diagonal;
    }
    std::fill(gamma_cross_buffer.begin(),gamma_cross_buffer.end(),0.0);
    for(int j=0;j<m;++j)if(j!=col)
      for(int i=0;i<n;++i)
        gamma_cross_buffer[i]+=zz[i]*Z(i,j)*gamma_precision[j][i];
    finite(gamma_cross_buffer);
    const double d=static_cast<double>(density_sum),s=static_cast<double>(diagonal_sum),
                 c=sum(gamma_cross_buffer);
    require(R_FINITE(d) && R_FINITE(s) && R_FINITE(c), "Gamma likelihood sum overflow");
    volatile double half = 0.5 * s;
    volatile double added = d + half;
    auto out = std::make_shared<Value>();
    out->ll = added - c;
    out->z.assign(zz,zz+n);
    return out;
  }
  std::shared_ptr<Value> get(const Vec &eta) {
    for (const auto &e : entries)
      if (exact(e.eta, eta)) {
        ++hits;
        return e.value;
      }
    ++misses;
    return nullptr;
  }
  // Count pairs retain SPEED8's two-entry lookup policy and its paired
  // interval calculation, including reuse of the current row log masses.
  Pair pair(const Vec &a, const Vec &b) {
    auto ca = get(a), cb = get(b);
    if (type == "gamma") {
      if (!ca)
        ca = evaluate(a);
      if (!cb)
        cb = evaluate(b);
    } else {
      auto bounds = [&](const Vec &eta) {
        List z = countNormalBounds(as<arma::vec>(y), av(eta), type, shape, cache);
        auto value = std::make_shared<Value>();
        value->lower = vec(z["lower"]);
        value->upper = vec(z["upper"]);
        return value;
      };
      bool have_current = bool(ca);
      if (!ca)
        ca = bounds(a);
      if (!cb)
        cb = bounds(b);
      NumericVector saved;
      if (have_current)
        saved = rv(ca->rows);
      Mat latent(Z.begin(), Z.nrow(), Z.ncol(), false, true);
      List rows = speed1CountPair(correlations, labels, latent, k - 1, av(cb->upper), av(cb->lower),
                                  av(ca->upper), av(ca->lower), cache, conditionals, moments,
                                  have_current ? SEXP(saved) : R_NilValue);
      if (!have_current) {
        ca->rows = vec(rows["log_prob_current"]);
        finite(ca->rows);
        ca->ll = sum(ca->rows);
        require(R_FINITE(ca->ll), "current count sum overflow");
      }
      // The proposed interval array is recomputed even on a cache hit, just
      // as speed5MarginalPair does; do not mutate an aliased cached state.
      cb = std::make_shared<Value>(*cb);
      cb->rows = vec(rows["log_prob_proposed"]);
      finite(cb->rows);
      cb->ll = sum(cb->rows);
      require(R_FINITE(cb->ll), "proposed count sum overflow");
    }
    entries = {{b, cb}, {a, ca}};
    return Pair{ca, cb};
  }
  void synchronize(MarginState &st, const Pair &pair, bool accepted) {
    auto chosen = accepted ? pair.proposed : pair.current;
    if (type == "gamma")
      st.z = chosen->z;
    else {
      st.lower = chosen->lower;
      st.upper = chosen->upper;
      Mat latent(Z.begin(), Z.nrow(), Z.ncol(), false, true);
      st.z = vec(speed1CountRefresh(correlations, labels, latent, k - 1, av(st.lower), av(st.upper),
                                    conditionals, moments));
      ++refreshes;
    }
    for (int i = 0; i < Z.nrow(); ++i)
      Z(i, k - 1) = st.z[i];
  }
};
void increment(Environment e, const char *name, int k, double amount = 1) {
  SEXP old = e[name];
  if (TYPEOF(old) == INTSXP) {
    IntegerVector z = clone(IntegerVector(old));
    z[k] += int(amount);
    e[name] = z;
  } else {
    NumericVector z = clone(NumericVector(old));
    z[k] += amount;
    e[name] = z;
  }
}
void set_number(Environment e, const char *name, int k, double value) {
  NumericVector z = clone(as<NumericVector>(e[name]));
  z[k] = value;
  e[name] = z;
}
double number(const List &x, const char *key) { return as<double>(x[key]); }
double component(Environment e, const char *key, int k) { return as<NumericVector>(e[key])[k]; }
bool enabled(Environment e, int k) { return as<LogicalVector>(e["enabled"])[k]; }
void record(Environment e, const char *slot, const char *at, List row) {
  if (!as<bool>(e["record"]))
    return;
  require(as<bool>(e["speed1_records"]), "native diagnostics require SPEED1 buffers");
  int n = as<int>(e[at]) + 1;
  e[at] = n;
  Environment tables = e["speed1_tables"], counts = e["speed1_counts"];
  if (!tables.exists(slot)) {
    tables[slot] = speed1TableCreate();
    counts[slot] = 0;
  }
  require(as<int>(counts[slot]) + 1 == n, "trace append order differs");
  speed1TableAppend(tables[slot], row);
  counts[slot] = n;
}
List basic_row(int iteration, int burnin, int k, const char *type = "gamma") {
  return List::create(_["iteration"] = iteration,
                      _["phase"] = iteration <= burnin ? "burnin" : "sampling", _["margin"] = k,
                      _["response_type"] = type);
}
template <typename T> void put(List &row, const char *name, const T &value) {
  row.push_back(wrap(value), name);
}
int batch_size(int iter, int burnin, int batch, int start) {
  if (iter < start || iter > burnin)
    return 0;
  int a = iter - start + 1;
  if (a % batch == 0)
    return batch;
  if (iter == burnin)
    return a % batch;
  return 0;
}
double adapt(double x, double rate, double target, double lower, double upper, double step,
             double minimum, double maximum) {
  double y = std::log(x);
  if (rate < target - lower)
    y -= step;
  else if (rate > target + upper)
    y += step;
  return std::max(std::min(std::exp(y), maximum), minimum);
}
// Correct exact discrete acceptance boundaries for legacy working-scale adaptation.
// Other tuning kernels retain their existing adaptation rule.
double adapt_legacy_coefficient(double x, double rate, double target, double lower, double upper,
                                double step, double minimum, double maximum) {
  const double tolerance = 1e-12;
  double y = std::log(x);
  if (rate < target - lower - tolerance) y -= step;
  else if (rate > target + upper + tolerance) y += step;
  return std::max(std::min(std::exp(y), maximum), minimum);
}
struct Scale {
  double sd, prior_sd, mix, mean = 0, score = NA_REAL, likelihood_precision = NA_REAL,
                            precision = NA_REAL, probe = NA_REAL;
  bool floor = false;
};
double logq(double z, const Scale &s) {
  if (s.mix == 0)
    return R::dnorm(z, s.mean, s.sd, true);
  if (s.mix == 1)
    return R::dnorm(z, 0, s.prior_sd, true);
  Vec v = {std::log1p(-s.mix) + R::dnorm(z, s.mean, s.sd, true),
           std::log(s.mix) + R::dnorm(z, 0, s.prior_sd, true)};
  double top = std::max(v[0], v[1]);
  if (!R_FINITE(top) && top < 0)
    return top;
  for (double &x : v)
    x = std::exp(x - top);
  return top + std::log(sum(v));
}
double birth_probability(int J, int L) {
  require(L > 0 && J >= 0 && J <= L, "birth selection size");
  return J == 0 ? 1 : J == L ? 0 : 0.5;
}
double selection_ratio(int J, int L, bool birth) {
  double pb = birth_probability(J, L);
  if (birth)
    return std::log1p(-birth_probability(J + 1, L)) - std::log(double(J + 1)) - std::log(pb) +
           std::log(double(L - J));
  return std::log(birth_probability(J - 1, L)) - std::log(double(L - J + 1)) - std::log1p(-pb) +
         std::log(double(J));
}
void commit(MarginState &st, const Mapped &mapped, const Vec &eta, const Pair &pair, bool accept,
            NumericMatrix &Z, int col, Likelihood &likelihood) {
  if (accept) {
    st.beta = mapped.beta;
    st.indicator = mapped.indicator;
    st.eta = eta;
  }
  likelihood.synchronize(st, pair, accept);
}
void birth_death(SamplerState &owner, MarginState &st, const Vec &Rh, Likelihood &likelihood,
                 Environment e, int k, int iteration, int burnin, NumericMatrix &Z, bool intercept_extra = false,
                 int step_override = -1, bool initial_separated = false) {
  if (!enabled(e, k - 1) || owner.optional().empty())
    return;
  List ctrl = e["control"], bd = e["birth_death"];
  std::string method = as<std::string>(bd["method"]);
  double guided_probability = number(bd, "guided_probability");
  CharacterVector families = bd["types"];
  if (std::find(families.begin(), families.end(), String(st.type)) == families.end())
    method = "legacy";
  int steps =
      method == "legacy" || Rf_isNull(bd["steps"]) ? as<int>(ctrl["steps"]) : as<int>(bd["steps"]);
  // Reuse the same exact common-smaller-model guided RJ kernel. Only the
  // per-response selector and repeat count differ; Gamma is unchanged.
  const bool is_count = st.type == "binomial" || st.type == "negative binomial";
  if (is_count && owner.count_guided_steps[k - 1] > 0) {
    method = "guided";
    steps = owner.count_guided_steps[k - 1];
    guided_probability = 1.0;
  }
  if (intercept_extra) {
    require(st.type == "gamma", "Gamma intercept additions cannot target other responses");
    method = "guided"; guided_probability = 1.0;
    steps = owner.gamma_intercept_guided_steps;
  }
  if(step_override>=0) steps=step_override;
  const auto count_t0 = std::chrono::steady_clock::now();
  double birth_scale = number(ctrl, "birth_scale"), mix = number(ctrl, "prior_mix");
  const std::string base_method = method;
  const bool slope_guided = st.type == "negative binomial" &&
      e.exists("negbin_slope_guided") && as<bool>(e["negbin_slope_guided"]);
  require(!slope_guided || owner.p >= 2, "Negbin slope block is unavailable");
  for (int step = 1; step <= steps; ++step) {
    Rcpp::checkUserInterrupt();
    method = base_method;
    int q = intercept_extra ? 0 : -1, j;
    if (slope_guided) {
      // Equal optional-grid sizes in all blocks: uniform block followed by
      // uniform column is the original intercept proposal distribution.
      // The block probability is state-independent and cancels in the MH ratio.
      q = sample_index(owner.p);
      method = q == 1 ? "guided" : base_method;
    }
    std::string component_method = method;
    if (method == "mixed")
      component_method = guided_probability == 1               ? "guided"
                         : guided_probability == 0             ? "balanced"
                         : R::runif(0, 1) < guided_probability ? "guided"
                                                               : "balanced";
    double select_ratio = 0;
    if (method == "legacy") {
      Idx pool = q < 0 ? owner.optional() : owner.optional(q);
      j = pool[sample_index(pool.size())];
      q = (j - owner.p) / (owner.nb - 1);
    } else {
      if (q < 0) q = sample_index(owner.p);
      Idx act, inact, pool = owner.optional(q);
      for (int at : pool)
        (st.indicator[at] == 1 ? act : inact).push_back(at);
      int J = act.size(), L = pool.size();
      double pb = birth_probability(J, L);
      bool birth = pb == 1 ? true : pb == 0 ? false : R::runif(0, 1) < pb;
      Idx &choose = birth ? inact : act;
      j = choose[sample_index(choose.size())];
      select_ratio = selection_ratio(J, L, birth);
    }
    auto geo = owner.geometry(st.indicator, j);
    q = geo->block;
    Vec curvature(Rh.size());
    for (size_t i = 0; i < Rh.size(); ++i) {
      double sq = geo->unit[i] * geo->unit[i];
      curvature[i] = (Rh[i] * st.reference_weight()) * sq;
    }
    Scale scale;
    scale.sd = birth_scale / std::sqrt(sum(curvature) + 1 / st.g[q]);
    scale.prior_sd = std::sqrt(st.g[q]);
    scale.mix = mix;
    if (component_method == "guided") {
      Mapped common = st.indicator[j] == 1 ? owner.map(*geo, st.beta, st.indicator)
                                           : Mapped{st.beta, st.indicator, NA_REAL, 0, true};
      Vec eta0 = owner.predictor(common.beta, common.indicator), plus(eta0.size()),
          minus(eta0.size());
      double h = scale.sd;
      for (size_t i = 0; i < eta0.size(); ++i) {
        plus[i] = eta0[i] + h * geo->unit[i];
        minus[i] = eta0[i] + (-h) * geo->unit[i];
      }
      Pair a = likelihood.pair(eta0, plus), b = likelihood.pair(eta0, minus);
      require(R_FINITE(a.current->ll) && R_FINITE(a.proposed->ll) && R_FINITE(b.current->ll) &&
                  R_FINITE(b.proposed->ll),
              "nonfinite guided likelihood");
      scale.score = (a.proposed->ll - b.proposed->ll) / (2 * h);
      scale.likelihood_precision = (2 * a.current->ll - a.proposed->ll - b.proposed->ll) / (h * h);
      double reference = birth_scale / scale.sd;
      reference = reference * reference;
      double floor = 0.1 * reference;
      scale.precision = std::max(scale.likelihood_precision + 1 / st.g[q], floor);
      scale.mean = scale.score / scale.precision;
      scale.sd = birth_scale / std::sqrt(scale.precision);
      scale.floor = scale.likelihood_precision + 1 / st.g[q] < floor;
      scale.probe = h;
      require(R_FINITE(scale.mean) && R_FINITE(scale.sd) && scale.sd > 0,
              "invalid guided normal proposal");
    }
    double aux = NA_REAL;
    std::string draw = "reverse_density_only";
    if (st.indicator[j] == 0) {
      bool prior = mix == 0 ? false : mix == 1 ? true : R::runif(0, 1) < mix;
      aux = R::rnorm(prior ? 0 : scale.mean, prior ? scale.prior_sd : scale.sd);
      draw = prior ? "prior_scale" : "local_scale";
    }
    Mapped mapped = owner.map(*geo, st.beta, st.indicator, aux);
    Vec ep = owner.predictor(mapped.beta, mapped.indicator);
    Pair pair = likelihood.pair(st.eta, ep);
    double lp = owner.prior_ratio(*geo, st.beta, mapped.beta, st.g[q], mapped.birth),
           lk = owner.knot_ratio(mapped.indicator, st.indicator),
           lq = logq(mapped.auxiliary, scale);
    if (mapped.birth)
      lq = -lq;
    double ll = pair.proposed->ll - pair.current->ll;
    double ratio = ll + lp + lk + lq + mapped.jacobian;
    if (method != "legacy")
      ratio = ratio + select_ratio;
    require(!ISNAN(ratio), "undefined birth/death MH ratio");
    double alpha = std::exp(std::min(0.0, ratio));
    bool accept = std::log(R::runif(0, 1)) < ratio;
    double current_dimension = sum(st.indicator), proposed_dimension = sum(mapped.indicator);
    Idx oldcount = owner.counts(st.indicator), newcount = owner.counts(mapped.indicator);
    Vec delta = add(ep, st.eta, -1);
    double jump = mean_square(delta), maximum = maxabs(delta);
    commit(st, mapped, ep, pair, accept, Z, k - 1, likelihood);
    increment(e, "proposed", k - 1);
    increment(e, "accepted", k - 1, accept);
    increment(e, "births", k - 1, accept && mapped.birth);
    increment(e, "deaths", k - 1, accept && !mapped.birth);
    if (as<bool>(e["record"])) {
      if (method != "legacy") {
        if (!e.exists("bd_at"))
          e["bd_at"] = 0;
        List row = basic_row(iteration, burnin, k, st.type.c_str());
        put(row, "schedule", initial_separated ? "initial_separated" : (intercept_extra ? "gamma_intercept_extra" : "regular"));
        put(row, "method", method);
        put(row, "component_method", component_method);
        put(row, "guided_probability", guided_probability);
        put(row, "substep", step);
        put(row, "predictor_block", q + 1);
        put(row, "column", j + 1);
        put(row, "move", mapped.birth ? "birth" : "death");
        put(row, "current_block_knots", oldcount[q]);
        put(row, "proposed_block_knots", newcount[q]);
        put(row, "accepted", accept);
        put(row, "acceptance_probability", alpha);
        put(row, "log_ratio", ratio);
        put(row, "log_likelihood", ll);
        put(row, "log_coefficient_prior", lp);
        put(row, "log_knot_prior", lk);
        put(row, "log_proposal", lq);
        put(row, "log_jacobian", mapped.jacobian);
        put(row, "log_selection_ratio", select_ratio);
        put(row, "auxiliary", mapped.auxiliary);
        put(row, "proposal_mean", scale.mean);
        put(row, "proposal_sd", scale.sd);
        put(row, "prior_sd", scale.prior_sd);
        put(row, "prior_mix", mix);
        put(row, "draw_component", draw);
        put(row, "likelihood_score", scale.score);
        put(row, "likelihood_precision", scale.likelihood_precision);
        put(row, "proposal_precision", scale.precision);
        put(row, "precision_floor_used", scale.floor);
        put(row, "probe", scale.probe);
        record(e, "bd", "bd_at", row);
      }
      List row = basic_row(iteration, burnin, k, st.type.c_str());
      put(row, "schedule", initial_separated ? "initial_separated" : (intercept_extra ? "gamma_intercept_extra" : "regular"));
      put(row, "kernel",
          method == "legacy" ? std::string("single_knot_rj")
                             : component_method + "_single_knot_rj");
      put(row, "substep", step);
      put(row, "move", mapped.birth ? "birth" : "death");
      put(row, "predictor_block", q + 1);
      put(row, "column", j + 1);
      put(row, "current_dimension", current_dimension);
      put(row, "proposed_dimension", proposed_dimension);
      put(row, "current_block_knots", oldcount[q]);
      put(row, "proposed_block_knots", newcount[q]);
      put(row, "accepted", accept);
      put(row, "acceptance_probability", alpha);
      put(row, "log_ratio", ratio);
      put(row, "log_likelihood", ll);
      put(row, "log_coefficient_prior", lp);
      put(row, "log_knot_prior", lk);
      put(row, "log_proposal", lq);
      put(row, "log_jacobian", mapped.jacobian);
      put(row, "log_selection_ratio", select_ratio);
      put(row, "auxiliary", mapped.auxiliary);
      put(row, "auxiliary_sd", scale.sd);
      put(row, "auxiliary_prior_sd", scale.prior_sd);
      put(row, "prior_mix", mix);
      put(row, "draw_component", draw);
      put(row, "birth_scale", birth_scale);
      put(row, "residual_norm", geo->norm);
      put(row, "residual_log_volume_gap", geo->gap);
      put(row, "proposal_eta_jump_sq_mean", jump);
      put(row, "accepted_eta_jump_sq_mean", accept ? jump : 0);
      put(row, "max_abs_eta_change_proposed", maximum);
      record(e, "attempts", "attempt_at", row);
    }
  }
  if (is_count)
    owner.count_knot_seconds[k - 1] += std::chrono::duration<double>(
      std::chrono::steady_clock::now() - count_t0).count();
}
void swaps(SamplerState &owner, MarginState &st, Likelihood &likelihood, Environment e, int k,
           int iteration, int burnin, NumericMatrix &Z, bool intercept_extra = false) {
  if (!enabled(e, k - 1))
    return;
  int steps = e.exists("steps_by_margin")
      ? int(component(e, "steps_by_margin", k - 1)) : as<int>(e["steps"]);
  int selected_block = e.exists("block_by_margin")
      ? int(component(e, "block_by_margin", k - 1)) : 0;
  if (intercept_extra) {
    require(st.type == "gamma", "Gamma intercept swaps cannot target other responses");
    steps = owner.gamma_intercept_swap_steps; selected_block = 1;
  }
  require(selected_block >= 0 && selected_block <= owner.p, "Invalid swap block");
  for (int step = 1; step <= steps; ++step) {
    int q = selected_block == 0 ? sample_index(owner.p) : selected_block - 1;
    Idx act, inact;
    for (int j : owner.optional(q))
      (st.indicator[j] == 1 ? act : inact).push_back(j);
    increment(e, "scheduled", k - 1);
    if (act.empty() || inact.empty()) {
      increment(e, "skipped", k - 1);
      continue;
    }
    int a = act[sample_index(act.size())], b = inact[sample_index(inact.size())];
    auto old = owner.geometry(st.indicator, a);
    Mapped common = owner.map(*old, st.beta, st.indicator);
    auto next = owner.geometry(common.indicator, b);
    require(old->small == next->small && old->block == next->block, "swap block mismatch");
    double orientation = dot_sum(old->unit, next->unit) < 0 ? -1 : 1;
    Mapped mapped = owner.map(*next, common.beta, common.indicator, orientation * common.auxiliary);
    double jacobian = common.jacobian + mapped.jacobian;
    Vec ep = owner.predictor(mapped.beta, mapped.indicator);
    Pair pair = likelihood.pair(st.eta, ep);
    double lp = owner.prior_ratio(*old, st.beta, common.beta, st.g[q], false) +
                owner.prior_ratio(*next, common.beta, mapped.beta, st.g[q], true);
    double lk = owner.knot_ratio(mapped.indicator, st.indicator),
           ll = pair.proposed->ll - pair.current->ll;
    double ratio = ll + lp + lk + jacobian;
    require(!ISNAN(ratio), "undefined swap MH ratio");
    double alpha = std::exp(std::min(0.0, ratio));
    bool accept = std::log(R::runif(0, 1)) < ratio;
    double jump = mean_square(add(ep, st.eta, -1));
    commit(st, mapped, ep, pair, accept, Z, k - 1, likelihood);
    increment(e, "proposed", k - 1);
    increment(e, "accepted", k - 1, accept);
    if (as<bool>(e["record"])) {
      List row = basic_row(iteration, burnin, k, st.type.c_str());
      put(row, "schedule", intercept_extra ? "gamma_intercept_extra" : "regular");
      put(row, "kernel", "count_preserving_swap");
      put(row, "substep", step);
      put(row, "predictor_block", q + 1);
      put(row, "removed_column", a + 1);
      put(row, "added_column", b + 1);
      put(row, "block_knots", int(act.size()));
      put(row, "accepted", accept);
      put(row, "acceptance_probability", alpha);
      put(row, "log_ratio", ratio);
      put(row, "log_likelihood", ll);
      put(row, "log_coefficient_prior", lp);
      put(row, "log_knot_prior", lk);
      put(row, "log_proposal", 0.0);
      put(row, "log_jacobian", jacobian);
      put(row, "orientation", orientation);
      put(row, "proposal_eta_jump_sq_mean", jump);
      put(row, "accepted_eta_jump_sq_mean", accept ? jump : 0);
      row.attr("class") = "data.frame";
      row.attr("row.names") = IntegerVector::create(NA_INTEGER, -1);
      int at = as<int>(e["at"]) + 1;
      List trace = e["trace"];
      require(at <= trace.size(), "swap trace capacity");
      trace[at - 1] = row;
      e["at"] = at;
    }
  }
}
// Same projection relocation as the existing Gamma/count swap, now scheduled
// per predictor block. Geometry and current count likelihood are shared with
// birth/death; only the proposed model is evaluated. No guided proposals.
void marginal_count_swaps(SamplerState &owner, MarginState &st, Likelihood &likelihood,
                          int k, int iteration, NumericMatrix &Z) {
  auto& ss=owner.marginal_swaps;
  if(!ss.enabled(k-1)) return;
  std::shared_ptr<Value> selected_value;
  int last_block=0;
  for(int q=0;q<owner.p;++q) {
    bnpmccr_swap::Timer timer(ss,k-1,q);
    Idx active,inactive;
    active.reserve(owner.nb-2); inactive.reserve(owner.nb-2);
    for(int j:owner.optional(q))
      (st.indicator[j]==1?active:inactive).push_back(j);
    for(int step=0;step<ss.steps[k-1];++step) {
      if(active.empty() || inactive.empty()) {
        ss.add(k-1,q,iteration,false,false); continue;
      }
      const int ai=sample_index(active.size()), bi=sample_index(inactive.size());
      const int a=active[ai], b=inactive[bi];
      auto old=owner.geometry(st.indicator,a);
      Mapped common=owner.map(*old,st.beta,st.indicator);
      auto next=owner.geometry(common.indicator,b);
      require(old->small==next->small && old->block==next->block,"swap block mismatch");
      const double orientation=dot_sum(old->unit,next->unit)<0?-1:1;
      Mapped mapped=owner.map(*next,common.beta,common.indicator,orientation*common.auxiliary);
      const double jacobian=common.jacobian+mapped.jacobian;
      Vec ep=owner.predictor(mapped.beta,mapped.indicator);
      Pair pair=likelihood.pair(st.eta,ep);
      const double lp=owner.prior_ratio(*old,st.beta,common.beta,st.g[q],false)+
                      owner.prior_ratio(*next,common.beta,mapped.beta,st.g[q],true);
      // Count/subset prior and uniform active/inactive selection both cancel.
      // The coefficient map is NOT volume preserving: retain this Jacobian.
      const double ratio=pair.proposed->ll-pair.current->ll+lp+jacobian;
      require(!ISNAN(ratio),"undefined native count swap MH ratio");
      double error=0;
      if(ss.verify) {
        require(owner.counts(mapped.indicator)==owner.counts(st.indicator),"swap changed count");
        require(owner.knot_ratio(mapped.indicator,st.indicator)==0,"swap changed knot prior");
        const Mapped back_common=owner.map(*next,mapped.beta,mapped.indicator);
        const Mapped back=owner.map(*old,back_common.beta,back_common.indicator,
                                    orientation*back_common.auxiliary);
        require(exact(back.indicator,st.indicator),"swap reverse indicator mismatch");
        const double beta_error=maxabs(add(back.beta,st.beta,-1))/(1+maxabs(st.beta));
        const double reverse_prior=owner.prior_ratio(*next,mapped.beta,back_common.beta,st.g[q],false)+
          owner.prior_ratio(*old,back_common.beta,back.beta,st.g[q],true);
        const double ratio_error=std::abs(lp+reverse_prior+jacobian+back_common.jacobian+back.jacobian)/
          (1+std::abs(lp)+std::abs(jacobian));
        error=std::max(beta_error,ratio_error);
        require(R_FINITE(error) && error<1e-7,"native count swap reverse-map verification failed");
      }
      const bool accept=std::log(R::runif(0,1))<std::min(0.0,ratio);
      // This whole block uses the likelihood integrated over Z[,k].
      // Neither selection nor coefficient transport depends on that column.
      // Delay its conditional draw until ALL swaps finish, before local MH.
      if(accept) {
        st.beta=std::move(mapped.beta); st.indicator=std::move(mapped.indicator);
        st.eta=std::move(ep); active[ai]=b; inactive[bi]=a;
      }
      selected_value=accept?pair.proposed:pair.current;
      last_block=q;
      ss.add(k-1,q,iteration,true,accept,ss.verify,error);
    }
  }
  if(selected_value) {
    bnpmccr_swap::Timer timer(ss,k-1,last_block);
    likelihood.synchronize(st,Pair{selected_value,selected_value},true);
    ++ss.count_refreshes[k-1];
    if(iteration>ss.burnin) ++ss.post_count_refreshes[k-1];
    if(ss.verify) {
      // Recompute without either likelihood or conditional-moment cache,
      // using the newly drawn latent column. It must agree with the score
      // computed before refreshing that column.
      Likelihood check(vec(likelihood.y),Z,k,st.shape,likelihood.labels,
                       likelihood.invR,likelihood.cache,likelihood.conditionals);
      check.type=st.type; check.correlations=likelihood.correlations;
      check.moments=R_NilValue;
      Pair reference=check.pair(st.eta,st.eta);
      const double error=maxabs(add(reference.current->rows,selected_value->rows,-1));
      require(R_FINITE(error) && error<1e-10,
              "count swap likelihood depends on its own latent column");
      require(st.z.size()==size_t(owner.n),"missing final count latent refresh");
      for(int i=0;i<owner.n;++i)
        require(st.z[i]>=st.lower[i] && st.z[i]<=st.upper[i],"count latent outside final interval");
      ++ss.count_refresh_checks[k-1];
    }
  }
}

double binomial_mala_move(SamplerState& owner, MarginState& st, const Vec& Rh,
                        Likelihood& likelihood, Environment frame, int k,
                        int iteration, int burnin, NumericMatrix& Z, bool marginal=false) {
  const auto began=std::chrono::steady_clock::now();
  Environment e=frame[marginal ? "marginal_mala_state" : "binomial_mala_state"];
  List ctrl=e["control"];
  const int col=k-1;
  LocalMetric metric=owner.metric(st.indicator,st.g,Rh,st.reference_weight());
  const int d=metric.selected.size();
  Mat latent(Z.begin(),Z.nrow(),Z.ncol(),false,true);
  const auto* cm=bnpmccr_opt4::checked_moments(likelihood.moments,likelihood.correlations,
    likelihood.labels,latent,col,likelihood.conditionals);
  Vec means(owner.n),sds(owner.n);
  if(cm) {
    means=Vec(cm->means.begin(),cm->means.end());sds=Vec(cm->sds.begin(),cm->sds.end());
  } else {
    auto cond=bnpmccr_c4::make_conditionals(likelihood.correlations,Z.ncol(),col,likelihood.conditionals);
    for(int i=0;i<owner.n;++i) {
      int h=bnpmccr_c4::component_index(likelihood.labels[i],cond.size());
      means[i]=bnpmccr_c4::conditional_mean(latent,i,cond[h]);sds[i]=cond[h].sd;
    }
  }
  auto gradient=[&](const Vec& beta,const Vec& eta,const std::shared_ptr<Value>& val) {
    Vec rows(owner.n);
    for(int i=0;i<owner.n;++i) {
      if(st.type=="gamma") rows[i]=bnpmccr_mala::gamma_eta_score(
        likelihood.y[i],st.shape,eta[i],val->z[i],means[i],sds[i]);
      else if(st.type=="negative binomial") rows[i]=bnpmccr_mala::nb_eta_score(
        likelihood.y[i],st.shape,eta[i],val->lower[i],val->upper[i],means[i],sds[i],val->rows[i]);
      else rows[i]=bnpmccr_mala::eta_score(likelihood.y[i],st.shape,eta[i],
        val->lower[i],val->upper[i],means[i],sds[i],val->rows[i]);
    }
    finite(rows);
    Vec ans=add(multiply(metric.X,rows,true),bnpmccr_mala::prior_gradient(owner,metric,beta));
    finite(ans);return ans;
  };
  Vec current=subset(st.beta,metric.selected);
  auto cv=likelihood.pair(st.eta,st.eta).current;
  const double before=component(e,"log_step",col);
  const double epsilon=std::exp(before)/std::pow(double(d),1.0/6.0);
  Vec g=gradient(current,st.eta,cv),drift=bnpmccr_mala::drift(metric,g,epsilon);
  Vec noise=owner.noise(metric),proposed(d);
  for(int j=0;j<d;++j) proposed[j]=current[j]+drift[j]+epsilon*noise[j];
  finite(proposed);
  Vec ep=multiply(metric.X,proposed);
  Pair pair=likelihood.pair(st.eta,ep);
  Vec gp=gradient(proposed,ep,pair.proposed),reverse_drift=bnpmccr_mala::drift(metric,gp,epsilon);
  const double lp=owner.local_prior(metric,proposed,current);
  const double ll=pair.proposed->ll-pair.current->ll;
  const double lq=bnpmccr_mala::log_q_ratio(metric,current,proposed,drift,reverse_drift,epsilon);
  const double ratio=ll+lp+lq;
  require(R_FINITE(ratio),"nonfinite marginal MALA MH ratio");
  const double alpha=std::exp(std::min(0.0,ratio));
  const bool accept=std::log(R::runif(0,1))<ratio;
  const double jump=mean_square(add(ep,st.eta,-1));
  if(accept) {
    for(int j=0;j<d;++j) st.beta[metric.selected[j]]=proposed[j];
    st.eta=ep;
  }
  auto chosen=accept?pair.proposed:pair.current;
  if(st.type=="gamma") {
    st.z=chosen->z;
    for(int i=0;i<owner.n;++i) Z(i,col)=st.z[i];
  } else { st.lower=chosen->lower;st.upper=chosen->upper; }
  // Integrate own latent column, then retain the common conditional refresh.
  increment(e,"count",col);increment(e,"accepted",col,accept);
  increment(frame,"coefficient_proposal_total",col);
  if(accept) {
    increment(frame,"acceptratio",col);increment(frame,"coefficient_accept_total",col);
  }
  double after=before;
  if(iteration<=burnin) {
    increment(e,"adapt_count",col);
    const double gain=number(ctrl,"gain")/std::pow(1+(component(e,"adapt_count",col)-1)/
                                                   number(ctrl,"gain_offset"),number(ctrl,"gain_power"));
    after=std::max(std::log(number(ctrl,"step_min")),std::min(std::log(number(ctrl,"step_max")),
                    before+gain*(alpha-number(ctrl,"target"))));
    set_number(e,"log_step",col,after);
    if(iteration==burnin) set_number(e,"frozen",col,after);
  } else require(before==component(e,"frozen",col),"Marginal MALA scale changed after burn-in");
  const int at=as<int>(e["at"]);
  NumericMatrix trace=e["trace"];
  require(at<trace.nrow(),"Marginal MALA trace capacity");
  const double seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-began).count();
  double row[]={double(iteration),double(k),double(iteration>burnin),double(d),double(accept),
    alpha,ratio,ll,lp,lq,std::exp(before),std::exp(after),epsilon,jump,accept?jump:0.0,seconds};
  for(int j=0;j<16;++j)trace(at,j)=row[j];
  e["at"]=at+1;
  return chosen->ll;
}


void local_moves(SamplerState &owner, MarginState &st, const Vec &Rh, Likelihood &likelihood,
                 Environment e, int k, int iteration, int burnin, NumericMatrix &Z) {
  if (!enabled(e, k - 1))
    return;
  List ctrl = e["control"];
  LocalMetric metric = owner.metric(st.indicator, st.g, Rh, st.reference_weight());
  int d = metric.selected.size(), steps = as<int>(ctrl["steps"]);
  for (int step = 1; step <= steps; ++step) {
    Vec current = subset(st.beta, metric.selected), noise = owner.noise(metric);
    double before = component(e, "log_step", k - 1);
    double effective = std::exp(before) * number(ctrl, "dimension_constant") / std::sqrt(double(d));
    Vec proposed(d);
    for (int j = 0; j < d; ++j)
      proposed[j] = current[j] + effective * noise[j];
    Vec ep = multiply(metric.X, proposed);
    finite(ep);
    finite(proposed);
    Pair pair = likelihood.pair(st.eta, ep);
    double lp = owner.local_prior(metric, proposed, current),
           ll = pair.proposed->ll - pair.current->ll, ratio = lp + ll;
    require(R_FINITE(ratio), "nonfinite local log ratio");
    double alpha = std::exp(std::min(0.0, ratio));
    bool accept = std::log(R::runif(0, 1)) < ratio;
    Vec delta = add(ep, st.eta, -1);
    double jump = mean_square(delta), maximum = maxabs(delta);
    if (accept) {
      for (int j = 0; j < d; ++j)
        st.beta[metric.selected[j]] = proposed[j];
      st.eta = ep;
    }
    likelihood.synchronize(st, pair, accept);
    double after = before, gain = 0;
    bool limited = false;
    if (iteration <= burnin) {
      increment(e, "adapt_count", k - 1);
      double count = component(e, "adapt_count", k - 1);
      gain = number(ctrl, "gain") /
             R_pow(1 + (count - 1) / number(ctrl, "gain_offset"), number(ctrl, "gain_power"));
      double wanted = before + gain * (alpha - number(ctrl, "target"));
      after = std::min(std::log(number(ctrl, "step_max")),
                       std::max(std::log(number(ctrl, "step_min")), wanted));
      limited = after != wanted;
      set_number(e, "log_step", k - 1, after);
      if (iteration == burnin)
        set_number(e, "frozen", k - 1, after);
    } else
      require(before == component(e, "frozen", k - 1), "local tuning changed after burn-in");
    increment(e, "local_count", k - 1);
    increment(e, "local_accept", k - 1, accept);
    if (as<bool>(e["record"])) {
      List row = basic_row(iteration, burnin, k, st.type.c_str());
      put(row, "kernel", "local_fixed_knot");
      put(row, "substep", step);
      put(row, "dimension", d);
      put(row, "accepted", accept);
      put(row, "acceptance_probability", alpha);
      put(row, "log_ratio", ratio);
      put(row, "log_likelihood", ll);
      put(row, "log_prior", lp);
      put(row, "log_proposal", 0.0);
      put(row, "log_knot_prior", 0.0);
      put(row, "step_before", std::exp(before));
      put(row, "step_after", std::exp(after));
      put(row, "effective_step", effective);
      put(row, "adapt_gain", gain);
      put(row, "at_limit", limited);
      put(row, "proposal_eta_jump_sq_mean", jump);
      put(row, "accepted_eta_jump_sq_mean", accept ? jump : 0);
      put(row, "max_abs_eta_change_proposed", maximum);
      put(row, "metric_reference_weight", st.reference_weight());
      put(row, "factor_method", metric.factor);
      put(row, "minimum_factor_diagonal", metric.minimum);
      record(e, "local", "local_at", row);
    }
  }
}
#include "bnpmccr_gamma_tempered_impl.h"
void final_records(SamplerState &owner, const MarginState &st, Environment m1, Environment m2,
                   int k, int iteration, int burnin) {
  IntegerVector selected1 = m1["selected"], selected2 = m2["selected"];
  if (as<bool>(m1["record"]) &&
      std::find(selected1.begin(), selected1.end(), k) != selected1.end()) {
    List row = basic_row(iteration, burnin, k, st.type.c_str());
    put(row, "active_dimension", int(selected(st.indicator).size()));
    put(row, "eta_mean", mean(st.eta));
    put(row, "eta_rms", std::sqrt(mean_square(st.eta)));
    put(row, "parameter", st.shape);
    IntegerVector probes = m1["probe_rows"];
    for (int j = 0; j < probes.size(); ++j)
      put(row, ("eta_probe_" + std::to_string(j + 1)).c_str(), st.eta[probes[j] - 1]);
    record(m1, "predictor", "predictor_at", row);
  }
  if (as<bool>(m2["record"]) &&
      std::find(selected2.begin(), selected2.end(), k) != selected2.end()) {
    Idx counts = owner.counts(st.indicator);
    List row = basic_row(iteration, burnin, k, st.type.c_str());
    put(row, "active_dimension", sum(st.indicator));
    int total = std::accumulate(counts.begin(), counts.end(), 0);
    put(row, "optional_knots", total);
    std::string bits;
    for (int j : owner.optional())
      bits += st.indicator[j] == 1 ? '1' : '0';
    put(row, "optional_bits", bits);
    for (int q = 0; q < owner.p; ++q)
      put(row, ("knots_block_" + std::to_string(q + 1)).c_str(), counts[q]);
    record(m2, "states", "state_at", row);
  }
}
void update_g(SamplerState &owner, MarginState &st) {
  // Original full varying block, including zero coefficients, in q order.
  for (int q = 0; q < owner.p; ++q) {
    Idx cols(owner.nb - 1);
    std::iota(cols.begin(), cols.end(), q * (owner.nb - 1));
    Vec beta(owner.nb - 1);
    double count = 0;
    for (int j = 0; j < owner.nb - 1; ++j) {
      int at = owner.p + q * (owner.nb - 1) + j;
      beta[j] = st.beta[at];
      count += st.indicator[at];
    }
    Vec fitted = multiply(columns(owner.W, cols), beta);
    double square = cross_square(fitted);
    double shape = count / 2 + 0.5, rate = square / 2 + owner.n / 2.0;
    st.g[q] = 1 / R::rgamma(shape, 1 / rate);
  }
}
} // anonymous namespace
std::string nativeGammaVersion() { return "sampler_state_gamma_transition_v1"; }
// [[Rcpp::export(rng = false)]]
std::string nativeMarginalSwapVersion() { return bnpmccr_swap::version(); }
// [[Rcpp::export(rng = false)]]
List nativeMarginalSwapInfo(SEXP token) {
  using namespace bnpmccr_native;
  require(TYPEOF(token)==EXTPTRSXP &&
          R_ExternalPtrTag(token)==Rf_install("bnpmccr_native_sampler_state_v1") &&
          R_ExternalPtrAddr(token),"invalid marginal swap handle");
  const auto& s=static_cast<SamplerState*>(R_ExternalPtrAddr(token))->marginal_swaps;
  return List::create(_["version"]=bnpmccr_swap::version(),_["summary"]=s.summary(false),
    _["post_burnin"]=s.summary(true),_["elapsed_seconds"]=wrap(s.seconds),
    _["count_latent_refreshes"]=wrap(s.count_refreshes),
    _["post_count_latent_refreshes"]=wrap(s.post_count_refreshes),
    _["count_latent_refresh_checks"]=wrap(s.count_refresh_checks));
}
// [[Rcpp::export(rng = false)]]
std::string nativeGaussianBridgeVersion() { return bnpmccr_bridge::version(); }
// [[Rcpp::export(rng = false)]]
List nativeGaussianBridgeInfo(SEXP token) {
  using namespace bnpmccr_native;
  require(TYPEOF(token)==EXTPTRSXP && R_ExternalPtrTag(token)==Rf_install("bnpmccr_native_sampler_state_v1") &&
          R_ExternalPtrAddr(token),"invalid Gaussian bridge handle");
  return static_cast<SamplerState*>(R_ExternalPtrAddr(token))->marginal_swaps.gaussian_bridge.info();
}
// [[Rcpp::export(rng = false)]]
std::string nativeGaussianTemperedVersion() { return bnpmccr_tempered::version(); }
// [[Rcpp::export(rng = false)]]
List nativeGaussianTemperedInfo(SEXP token) {
  using namespace bnpmccr_native;
  require(TYPEOF(token)==EXTPTRSXP && R_ExternalPtrTag(token)==Rf_install("bnpmccr_native_sampler_state_v1") &&
          R_ExternalPtrAddr(token),"invalid Gaussian tempered handle");
  return static_cast<SamplerState*>(R_ExternalPtrAddr(token))->marginal_swaps.gaussian_tempered.info();
}
// [[Rcpp::export(rng = false)]]
std::string nativeGaussianMixtureVersion() { return bnpmccr_knot_mix::version(); }
// [[Rcpp::export(rng = false)]]
List nativeGaussianMixtureInfo(SEXP token) {
  using namespace bnpmccr_native;
  require(TYPEOF(token)==EXTPTRSXP && R_ExternalPtrTag(token)==Rf_install("bnpmccr_native_sampler_state_v1") &&
          R_ExternalPtrAddr(token),"invalid Gaussian knot-mixture handle");
  return static_cast<SamplerState*>(R_ExternalPtrAddr(token))->marginal_swaps.gaussian_mixture.info();
}
// [[Rcpp::export(rng = false)]]
SEXP nativeGammaCreate(Environment frame) {
  using namespace bnpmccr_native;
  Environment m1 = frame["mprop1"], m2 = frame["mprop2"];
  List ctrl = m2["control"];
  require(as<bool>(frame["opt7_on"]) && as<bool>(frame["opt4_on"]) && as<bool>(frame["speed8_on"]),
          "requires the current SPEED8/OPT7/OPT4 kernels");
  require(!as<bool>(frame["opt7_verify"]) && !as<bool>(frame["opt4_verify"]),
          "use native regression checks, not mixed legacy verify modes");
  require(!as<bool>(frame["c2_check_state"]),
          "C2 audit uses the reference branch; disable native_gamma for that audit");
  require(as<bool>(m1["speed1_records"]) && as<bool>(m2["speed1_records"]),
          "requires SPEED1 trace buffers");
  require(!Rf_isNull(frame["speed5_design"]), "requires SPEED5 selected-design owner");
  auto *state = new SamplerState(as<arma::mat>(frame["totalW"]), as<arma::mat>(frame["W"]),
                                 as<arma::mat>(frame["blockPriorInv"]), as<int>(frame["p"]),
                                 as<int>(frame["num_basis"]), as<double>(frame["omegaM"]),
                                 as<int>(ctrl["cache_entries"]));
  XPtr<SamplerState> out(state, true);
  const int margins = as<CharacterVector>(frame["responseType"]).size();
  state->count_guided_steps.assign(margins, 0);
  state->count_knot_seconds.assign(margins, 0.0);
  state->gamma_intercept_extra_seconds.assign(margins, 0.0);
  if (frame.exists("gamma_intercept_control")) {
    List gi = frame["gamma_intercept_control"];
    state->gamma_intercept_guided_steps = as<int>(gi["guided_steps"]);
    state->gamma_intercept_swap_steps = as<int>(gi["swap_steps"]);
  }
  if (frame.exists("count_guided_control")) {
    List cg = frame["count_guided_control"];
    state->count_guided_steps = as<Idx>(cg["steps_by_margin"]);
    require(int(state->count_guided_steps.size()) == margins, "Count guided margin dimensions");
  }
  if(frame.exists("marginal_swap_control"))
    state->marginal_swaps.initialize(as<List>(frame["marginal_swap_control"]),
                                    state->p, as<int>(frame["burnin"]));
  if(frame.exists("gaussian_bridge_control"))
    state->marginal_swaps.gaussian_bridge.initialize(as<List>(frame["gaussian_bridge_control"]),
      state->p, as<CharacterVector>(frame["responseType"]).size(), as<int>(frame["burnin"]));
  if(frame.exists("gaussian_tempered_control"))
    state->marginal_swaps.gaussian_tempered.initialize(as<List>(frame["gaussian_tempered_control"]),
      state->p, as<CharacterVector>(frame["responseType"]).size(), as<int>(frame["burnin"]));
  if(frame.exists("gaussian_mixture_control"))
    state->marginal_swaps.gaussian_mixture.initialize(as<List>(frame["gaussian_mixture_control"]),
      state->p, as<CharacterVector>(frame["responseType"]).size(), as<int>(frame["burnin"]));
  if(state->marginal_swaps.gaussian_mixture.enabled) {
    const auto& b=state->marginal_swaps.gaussian_bridge;
    const auto& t=state->marginal_swaps.gaussian_tempered;
    auto bb=b.blocks,tt=t.blocks;std::sort(bb.begin(),bb.end());std::sort(tt.begin(),tt.end());
    require(b.steps==1 && t.steps==1 && b.every==t.every && bb==tt,
      "Gaussian knot mixture requires matching single-step schedules.");
  }
  R_SetExternalPtrTag(out, Rf_install("bnpmccr_native_sampler_state_v1"));
  return out;
}
// [[Rcpp::export(rng = false)]]
List nativeGammaInfo(SEXP token) {
  using namespace bnpmccr_native;
  require(TYPEOF(token) == EXTPTRSXP &&
              R_ExternalPtrTag(token) == Rf_install("bnpmccr_native_sampler_state_v1") &&
              R_ExternalPtrAddr(token),
          "invalid state handle");
  auto &s = *static_cast<SamplerState *>(R_ExternalPtrAddr(token));
  return List::create(_["version"] = nativeGammaVersion(), _["gamma_transitions"] = double(s.calls),
                      _["intercept_guided_steps"] = s.gamma_intercept_guided_steps,
                      _["intercept_swap_steps"] = s.gamma_intercept_swap_steps,
                      _["intercept_extra_elapsed_seconds"] = wrap(s.gamma_intercept_extra_seconds),
                      _["geometry_hits"] = double(s.geometry_hits),
                      _["geometry_misses"] = double(s.geometry_misses),
                      _["qr_cache_bytes"] = double(s.qr_bytes), _["uses_R_callbacks"] = false);
}
void nativeGammaStep(SEXP token, Environment frame, int k, int iteration) {
  using namespace bnpmccr_native;
  require(TYPEOF(token) == EXTPTRSXP &&
              R_ExternalPtrTag(token) == Rf_install("bnpmccr_native_sampler_state_v1") &&
              R_ExternalPtrAddr(token),
          "invalid state handle");
  auto &owner = *static_cast<SamplerState *>(R_ExternalPtrAddr(token));
  ++owner.calls;
  int start = (k - 1) * owner.p * owner.nb, end = k * owner.p * owner.nb,
      burnin = as<int>(frame["burnin"]), col = k - 1;
  int cg = as<int>(frame["countgamma"]);
  Vec allbeta = vec(frame["beta_current"]), allind = vec(frame["gamma_current"]),
      allg = vec(frame["g"]), shapes = vec(frame["gammaAlpha"]);
  Mat Y = as<Mat>(frame["Y"]), etaAll = as<Mat>(frame["linear_predictor_current"]);
  NumericMatrix Z = clone(as<NumericMatrix>(frame["latent_z"]));
  IntegerVector labels = frame["component_membership"];
  List correlations = frame["RCurr"], invR = frame["invRCurr"];
  SEXP cache = frame["opt2_cache"], conditional = frame["opt3d_cache"],
       selected_cache = frame["speed5_design"], opt9 = frame["opt9_design"];
  Environment m1 = frame["mprop1"], m2 = frame["mprop2"], swap = frame["knot_swap"];
  MarginState st;
  st.beta = Vec(allbeta.begin() + start, allbeta.begin() + end);
  st.indicator = Vec(allind.begin() + start, allind.begin() + end);
  st.g = Vec(allg.begin() + col * owner.p, allg.begin() + k * owner.p);
  st.eta = column(etaAll, col);
  st.shape = shapes.at(cg);
  owner.counts(st.indicator);
  Environment mala=frame["marginal_mala_state"];
  const bool use_marginal_mala=enabled(mala,col);
  Vec Rh = vec(compute_Rh(invR, labels, k, conditional));
  double coefficient_scale = component(frame, "coefficient_proposal_var", col);
  NumericMatrix dcor = clone(as<NumericMatrix>(frame["dpropormat"]));
  NumericMatrix dpropor = frame["dpropor"];
  CharacterVector types = frame["responseType"];
  for (int j = 0; j < types.size(); ++j)
    if (as<std::string>(types[j]) == "gamma")
      for (int i = 0; i < owner.n; ++i) dcor(i,j)=dpropor(i,j);
  List joint;
  double selected_loglike=NA_REAL;
  int delay=as<int>(frame["coefficient_adapt_delay"]),bs=0;
  if(use_marginal_mala) {
    Likelihood likelihood(column(Y,col),Z,k,st.shape,labels,invR,cache,conditional);
    likelihood.correlations=correlations;
    birth_death(owner,st,Rh,likelihood,m2,k,iteration,burnin,Z,false,1,true);
    if(as<std::string>(mala["kernel"])=="rj") {
      // Gamma's scalar step needs the likelihood at the post-RJ state.
      auto value=likelihood.pair(st.eta,st.eta).current;
      selected_loglike=value->ll;st.z=value->z;
      for(int i=0;i<owner.n;++i) Z(i,col)=st.z[i];
    } else selected_loglike=binomial_mala_move(owner,st,Rh,likelihood,frame,k,iteration,burnin,Z,true);
  } else {
  Vec proposed_indicator = st.indicator;
  Idx optional = owner.optional();
  if (!optional.empty()) {
    int j = optional[sample_index(optional.size())];
    proposed_indicator[j] = sample_index(2);
  }
  double knot_prior = owner.knot_ratio(proposed_indicator, st.indicator);
  Idx selected_columns = selected(st.indicator);
  Vec current_selected = subset(st.beta, selected_columns);
  // Synchronize the current Gamma transform before the unchanged joint proposal.
  arma::vec current_z = bnpmccr_opt2::gamma(bnpmccr_opt2::workspace(cache), Y.colptr(col),
                                            st.eta.data(), owner.n, st.shape, false);
  for (int i = 0; i < owner.n; ++i)
    Z(i, col) = current_z[i];
  Vec correction(owner.n), scales(owner.n, coefficient_scale);
  for (int i = 0; i < owner.n; ++i)
    correction[i] = dcor(i, col);
  Mat Zmatrix(Z.begin(), Z.nrow(), Z.ncol(), false, true);
  arma::ivec memberships = as<arma::ivec>(labels);
  bnpmccr_joint_esjd::probe(frame,k,iteration,burnin,st.eta,selected_columns.size(),selected(proposed_indicator).size(),
    [&](double candidate_scale) {
      arma::vec probe_scale(owner.n);probe_scale.fill(candidate_scale);
      return speed5UpdateCoefficientMH(selected_cache,col,"gamma",Zmatrix,etaAll,invR,memberships,correlations,
        av(st.indicator),av(proposed_indicator),av(current_selected),owner.p,owner.nb,av(st.g),owner.fixed,
        av(Rh),Y,probe_scale,av(correction),st.shape,knot_prior,cache,conditional,R_NilValue,false,opt9);
    });
  joint = speed5UpdateCoefficientMH(
      selected_cache, col, "gamma", Zmatrix, etaAll, invR, memberships, correlations,
      av(st.indicator), av(proposed_indicator), av(current_selected), owner.p, owner.nb, av(st.g),
      owner.fixed, av(Rh), Y, av(scales), av(correction), st.shape, knot_prior, cache, conditional,
      R_NilValue, false, opt9);
  Vec ep = vec(joint["eta_prop"]);
  bool accept = as<bool>(joint["accepted"]);
  double ratio = as<double>(joint["logAccRatio"]), llcurrent = as<double>(joint["logLike"]),
         llproposed = as<double>(joint["logLikeProp"]);
  if (as<bool>(m1["record"])) {
    List row = basic_row(iteration, burnin, k, st.type.c_str());
    bool same = exact(st.indicator, proposed_indicator);
    NumericVector terms = joint["gaussian_terms"];
    double jump = mean_square(add(ep, st.eta, -1));
    put(row, "kernel", same ? "legacy_joint_same_knot" : "legacy_joint_changed_knot");
    put(row, "current_dimension", int(selected_columns.size()));
    put(row, "proposed_dimension", int(selected(proposed_indicator).size()));
    put(row, "accepted", accept);
    put(row, "acceptance_probability", std::exp(std::min(0.0, ratio)));
    put(row, "log_ratio", ratio);
    put(row, "log_likelihood", llproposed - llcurrent);
    put(row, "log_prior", double(terms["prior_proposed"]) - double(terms["prior_current"]));
    put(row, "log_proposal", double(terms["reverse"]) - double(terms["forward"]));
    put(row, "log_knot_prior", knot_prior);
    put(row, "proposal_eta_jump_sq_mean", jump);
    put(row, "accepted_eta_jump_sq_mean", accept ? jump : 0);
    put(row, "legacy_working_scale", coefficient_scale);
    record(m1, "joint", "joint_at", row);
  }
  increment(frame, "coefficient_proposal_total", col);
  selected_loglike = llcurrent;
  if (accept) {
    Vec bprop = vec(joint["Bprop"]);
    Idx at = selected(proposed_indicator);
    st.beta = Vec(st.beta.size(), 0);
    for (size_t j = 0; j < at.size(); ++j)
      st.beta[at[j]] = bprop[j];
    st.indicator = proposed_indicator;
    st.eta = ep;
    st.z = vec(joint["z_prop"]);
    for (int i = 0; i < owner.n; ++i)
      Z(i, col) = st.z[i];
    selected_loglike = llproposed;
    increment(frame, "acceptratio", col);
    increment(frame, "coefficient_accept_batch", col);
    increment(frame, "coefficient_accept_total", col);
  }
  bool adapt_coef = as<bool>(frame["adapt_coefficient_proposals"]);
  delay = as<int>(frame["coefficient_adapt_delay"]);
  if (adapt_coef && delay > 0 && iteration == delay)
    set_number(frame, "coefficient_accept_batch", col, 0);
  bs = adapt_coef
               ? batch_size(iteration, burnin, as<int>(frame["coefficient_adapt_batch"]), delay + 1)
               : 0;
  if (bs) {
    double rate = component(frame, "coefficient_accept_batch", col) / bs;
    coefficient_scale =
        adapt_legacy_coefficient(coefficient_scale, rate, component(frame, "coefficient_target_accept", col),
              component(frame, "coefficient_accept_tol_lower", col),
              component(frame, "coefficient_accept_tol_upper", col),
              as<double>(frame["coefficient_adapt_log_step"]),
              as<double>(frame["coefficient_proposal_var_min"]),
              as<double>(frame["coefficient_proposal_var_max"]));
    set_number(frame, "coefficient_proposal_var", col, coefficient_scale);
    set_number(frame, "coefficient_accept_batch", col, 0);
  }
  } // unchanged legacy Gamma joint step
  NumericMatrix varz = clone(as<NumericMatrix>(frame["var_z"]));
  for (int i = 0; i < owner.n; ++i)
    varz(i, col) = coefficient_scale;
  update_g(owner, st);
  increment(frame, "additional_param_proposal_total", col);
  double logshape = std::log(st.shape);
  double proposal = R::rnorm(logshape, component(frame, "additional_param_proposal_sd", col)),
         shapeprop = std::exp(proposal);
  Vec y = column(Y, col);
  Likelihood shape_likelihood(y, Z, k, shapeprop, labels, invR, cache, conditional);
  auto shape_value = shape_likelihood.evaluate(st.eta);
  double prior_sd = as<double>(frame["log_additional_param_prior_sd"]);
  double prior = R::dnorm(proposal, 0, prior_sd, true) - proposal -
                 R::dnorm(logshape, 0, prior_sd, true) + logshape;
  double proposal_ratio = proposal - logshape;
  double shape_ratio = prior + shape_value->ll - selected_loglike + proposal_ratio;
  bool accepted_shape = std::log(R::runif(0, 1)) < shape_ratio;
  if (accepted_shape) {
    st.shape = shapeprop;
    st.z = shape_value->z;
    for (int i = 0; i < owner.n; ++i)
      Z(i, col) = st.z[i];
    increment(frame, "additional_param_accept_count", col);
    increment(frame, "additional_param_accept_total", col);
  }
  bool adapt_shape = as<bool>(frame["adapt_additional_params"]);
  delay = as<int>(frame["additional_param_adapt_delay"]);
  if (adapt_shape && delay > 0 && iteration == delay)
    set_number(frame, "additional_param_accept_count", col, 0);
  bs = adapt_shape ? batch_size(iteration, burnin, as<int>(frame["additional_param_adapt_batch"]),
                                delay + 1)
                   : 0;
  if (bs) {
    double rate = component(frame, "additional_param_accept_count", col) / bs,
           tol = as<double>(frame["additional_param_accept_tol"]);
    double sd = adapt(component(frame, "additional_param_proposal_sd", col), rate,
                      component(frame, "additional_param_target_accept", col), tol, tol,
                      as<double>(frame["additional_param_adapt_log_step"]),
                      as<double>(frame["additional_param_min_proposal_sd"]),
                      as<double>(frame["additional_param_max_proposal_sd"]));
    set_number(frame, "additional_param_proposal_sd", col, sd);
    set_number(frame, "additional_param_accept_count", col, 0);
  }
  Likelihood likelihood(y, Z, k, st.shape, labels, invR, cache, conditional);
  birth_death(owner, st, Rh, likelihood, m2, k, iteration, burnin, Z);
  swaps(owner, st, likelihood, swap, k, iteration, burnin, Z);
  // Fixed composition of existing exact kernels; the chosen block is the
  // intercept in both directions, so its selection probability cancels.
  if (owner.gamma_intercept_guided_steps > 0 || owner.gamma_intercept_swap_steps > 0) {
    const auto extra_t0 = std::chrono::steady_clock::now();
    if (owner.gamma_intercept_guided_steps > 0)
      birth_death(owner, st, Rh, likelihood, m2, k, iteration, burnin, Z, true);
    if (owner.gamma_intercept_swap_steps > 0)
      swaps(owner, st, likelihood, swap, k, iteration, burnin, Z, true);
    owner.gamma_intercept_extra_seconds[k-1] += std::chrono::duration<double>(
      std::chrono::steady_clock::now()-extra_t0).count();
  }
  local_moves(owner, st, Rh, likelihood, m1, k, iteration, burnin, Z);
  if(frame.exists("gamma_tempered_state"))
    gamma_tempered_moves(owner,st,Rh,likelihood,as<Environment>(frame["gamma_tempered_state"]),
                         m2,k,iteration,burnin,Z);
  final_records(owner, st, m1, m2, k, iteration, burnin);
  // One commit of the owned Gamma state. Other response columns stay unchanged.
  NumericVector beta = clone(as<NumericVector>(frame["beta_current"])),
                indicator = clone(as<NumericVector>(frame["gamma_current"])),
                g = clone(as<NumericVector>(frame["g"])),
                alpha = clone(as<NumericVector>(frame["gammaAlpha"]));
  for (int j = start; j < end; ++j) {
    beta[j] = st.beta[j - start];
    indicator[j] = st.indicator[j - start];
  }
  for (int q = 0; q < owner.p; ++q)
    g[col * owner.p + q] = st.g[q];
  alpha[cg] = st.shape;
  NumericMatrix eta = clone(as<NumericMatrix>(frame["linear_predictor_current"])),
                latent_eta = clone(as<NumericMatrix>(frame["latent_linear_predictor"]));
  Vec working(owner.n);
  if(use_marginal_mala) {
    for(int i=0;i<owner.n;++i) working[i]=st.eta[i]+coefficient_scale*st.z[i];
  } else working=vec(joint["ZTilde"]);
  for (int i = 0; i < owner.n; ++i) {
    eta(i, col) = st.eta[i];
    latent_eta(i, col) = working[i];
  }
  frame["beta_current"] = beta;
  frame["gamma_current"] = indicator;
  frame["g"] = g;
  frame["gammaAlpha"] = alpha;
  frame["linear_predictor_current"] = eta;
  frame["latent_linear_predictor"] = latent_eta;
  frame["latent_z"] = Z;
  frame["var_z"] = varz;
  frame["dpropormat"] = dcor;
  frame["countgamma"] = double(cg + 1);
  frame["speed1_likelihood_hits"] = as<int>(frame["speed1_likelihood_hits"]) + likelihood.hits;
  frame["speed1_likelihood_misses"] =
      as<int>(frame["speed1_likelihood_misses"]) + likelihood.misses;
}

// [[Rcpp::export(rng = false)]]
std::string nativeGammaInterceptExtraVersion() { return "native_gamma_intercept_extra_v1_20261029"; }

std::string nativeCountsVersion() { return "sampler_state_count_transitions_v1"; }
// [[Rcpp::export(rng = false)]]
std::string nativeCountGuidedVersion() { return "native_count_guided_by_family_v1_20261029"; }

// [[Rcpp::export(rng = false)]]
SEXP nativeCountsCreate(Environment frame) {
  // A separate owner keeps the previously delivered Gamma path selectable on
  // its own. The design/QR implementation is shared, with no model change.
  return nativeGammaCreate(frame);
}

// [[Rcpp::export(rng = false)]]
List nativeCountsInfo(SEXP token) {
  using namespace bnpmccr_native;
  require(TYPEOF(token) == EXTPTRSXP &&
              R_ExternalPtrTag(token) == Rf_install("bnpmccr_native_sampler_state_v1") &&
              R_ExternalPtrAddr(token),
          "invalid count state handle");
  auto &s = *static_cast<SamplerState *>(R_ExternalPtrAddr(token));
  return List::create(_["version"] = nativeCountsVersion(),
                      _["negbin_slope_experiment_version"] = "negbin_slope_moves_v1_20261027",
                      _["count_guided_version"] = nativeCountGuidedVersion(),
                      _["count_guided_steps"] = wrap(s.count_guided_steps),
                      _["count_knot_elapsed_seconds"] = wrap(s.count_knot_seconds),
                      _["binomial_transitions"] = double(s.binomial_calls),
                      _["negbin_transitions"] = double(s.negbin_calls),
                      _["latent_column_refreshes"] = double(s.count_refreshes),
                      _["geometry_hits"] = double(s.geometry_hits),
                      _["geometry_misses"] = double(s.geometry_misses),
                      _["qr_cache_bytes"] = double(s.qr_bytes), _["uses_R_callbacks"] = false);
}

void nativeCountsStep(SEXP token, Environment frame, int k, int iteration) {
  using namespace bnpmccr_native;
  require(TYPEOF(token) == EXTPTRSXP &&
              R_ExternalPtrTag(token) == Rf_install("bnpmccr_native_sampler_state_v1") &&
              R_ExternalPtrAddr(token),
          "invalid count state handle");
  auto &owner = *static_cast<SamplerState *>(R_ExternalPtrAddr(token));
  CharacterVector types = frame["responseType"];
  std::string type = as<std::string>(types[k - 1]);
  require(type == "binomial" || type == "negative binomial", "count response required");
  bool nb = type == "negative binomial";
  if (nb)
    ++owner.negbin_calls;
  else
    ++owner.binomial_calls;
  const int col = k - 1, start = col * owner.p * owner.nb, end = k * owner.p * owner.nb;
  const int burnin = as<int>(frame["burnin"]);
  const char *counter = nb ? "countnegbinom" : "countbinom";
  const char *parameter = nb ? "negBinomPar" : "nTrial";
  int index = as<int>(frame[counter]);
  Vec allbeta = vec(frame["beta_current"]), allind = vec(frame["gamma_current"]),
      allg = vec(frame["g"]), parameters = vec(frame[parameter]);
  Mat Y = as<Mat>(frame["Y"]), etaAll = as<Mat>(frame["linear_predictor_current"]);
  NumericMatrix Z = clone(as<NumericMatrix>(frame["latent_z"]));
  IntegerVector labels = frame["component_membership"];
  List correlations = frame["RCurr"], invR = frame["invRCurr"];
  SEXP cache = frame["opt2_cache"], conditional = frame["opt3d_cache"],
       selected_cache = frame["speed5_design"], opt9 = frame["opt9_design"];
  Environment m1 = frame["mprop1"], m2 = frame["mprop2"], swap = frame["knot_swap"];
  MarginState st;
  st.type = type;
  st.shape = parameters.at(index);
  st.beta = Vec(allbeta.begin() + start, allbeta.begin() + end);
  st.indicator = Vec(allind.begin() + start, allind.begin() + end);
  st.g = Vec(allg.begin() + col * owner.p, allg.begin() + k * owner.p);
  st.eta = column(etaAll, col);
  owner.counts(st.indicator);

  Vec Rh = vec(compute_Rh(invR, labels, k, conditional));
  Mat latent(Z.begin(), Z.nrow(), Z.ncol(), false, true);
  RObject moments(prepareMarginMoments(correlations, labels, latent, col, conditional));
  struct ReleaseMoments {
    SEXP token;
    ~ReleaseMoments() { releaseMarginMoments(token); }
  } release{moments};
  bool adapt_coef = as<bool>(frame["adapt_coefficient_proposals"]);
  int delay = as<int>(frame["coefficient_adapt_delay"]);
  int bs = 0;
  double coefficient_scale = component(frame, "coefficient_proposal_var", col);
  NumericMatrix dcor = clone(as<NumericMatrix>(frame["dpropormat"]));
  NumericMatrix dpropor = frame["dpropor"];
  for (int j = 0; j < types.size(); ++j)
    if (as<std::string>(types[j]) == "gamma")
      for (int i = 0; i < owner.n; ++i)
        dcor(i, j) = dpropor(i, j);
  List joint;
  Environment mala=frame["binomial_mala_state"];
  Environment marginal_mala=frame["marginal_mala_state"];
  const bool use_marginal_mala=enabled(marginal_mala,col);
  const bool use_mala=use_marginal_mala || (!nb && enabled(mala,col));
  if(use_mala) {
    Likelihood likelihood(column(Y,col),Z,k,st.shape,labels,invR,cache,conditional);
    likelihood.type=type;likelihood.correlations=correlations;likelihood.moments=moments;
    if(use_marginal_mala)
      birth_death(owner,st,Rh,likelihood,m2,k,iteration,burnin,Z,false,1,true);
    if(use_marginal_mala && as<std::string>(marginal_mala["kernel"])=="rj") {
      // Counts retain the ordinary final latent refresh below.
      auto value=likelihood.pair(st.eta,st.eta).current;
      st.lower=value->lower;st.upper=value->upper;
    } else binomial_mala_move(owner,st,Rh,likelihood,frame,k,iteration,burnin,Z,use_marginal_mala);
  } else {
  // The original symmetric optional-knot refresh, including self proposals.
  Vec proposed_indicator = st.indicator;
  Idx optional = owner.optional();
  if (!optional.empty()) {
    int j = optional[sample_index(optional.size())];
    proposed_indicator[j] = sample_index(2);
  }
  double knot_prior = owner.knot_ratio(proposed_indicator, st.indicator);
  Idx selected_columns = selected(st.indicator);
  Vec current_selected = subset(st.beta, selected_columns);


  Vec correction(owner.n), scales(owner.n, coefficient_scale);
  for (int i = 0; i < owner.n; ++i)
    correction[i] = dcor(i, col);
  arma::ivec memberships = as<arma::ivec>(labels);
  bnpmccr_joint_esjd::probe(frame,k,iteration,burnin,st.eta,selected_columns.size(),selected(proposed_indicator).size(),
    [&](double candidate_scale) {
      arma::vec probe_scale(owner.n);probe_scale.fill(candidate_scale);
      return speed5UpdateCoefficientMH(selected_cache,col,type,latent,etaAll,invR,memberships,correlations,
        av(st.indicator),av(proposed_indicator),av(current_selected),owner.p,owner.nb,av(st.g),owner.fixed,
        av(Rh),Y,probe_scale,av(correction),st.shape,knot_prior,cache,conditional,moments,false,opt9);
    });
  joint = speed5UpdateCoefficientMH(
      selected_cache, col, type, latent, etaAll, invR, memberships, correlations, av(st.indicator),
      av(proposed_indicator), av(current_selected), owner.p, owner.nb, av(st.g), owner.fixed,
      av(Rh), Y, av(scales), av(correction), st.shape, knot_prior, cache, conditional, moments,
      false, opt9);
  Vec ep = vec(joint["eta_prop"]);
  bool accept = as<bool>(joint["accepted"]);
  double ratio = as<double>(joint["logAccRatio"]), llcurrent = as<double>(joint["logLike"]),
         llproposed = as<double>(joint["logLikeProp"]);
  if (as<bool>(m1["record"])) {
    List row = basic_row(iteration, burnin, k, type.c_str());
    bool same = exact(st.indicator, proposed_indicator);
    NumericVector terms = joint["gaussian_terms"];
    double jump = mean_square(add(ep, st.eta, -1));
    put(row, "kernel", same ? "legacy_joint_same_knot" : "legacy_joint_changed_knot");
    put(row, "current_dimension", int(selected_columns.size()));
    put(row, "proposed_dimension", int(selected(proposed_indicator).size()));
    put(row, "accepted", accept);
    put(row, "acceptance_probability", std::exp(std::min(0.0, ratio)));
    put(row, "log_ratio", ratio);
    put(row, "log_likelihood", llproposed - llcurrent);
    put(row, "log_prior", double(terms["prior_proposed"]) - double(terms["prior_current"]));
    put(row, "log_proposal", double(terms["reverse"]) - double(terms["forward"]));
    put(row, "log_knot_prior", knot_prior);
    put(row, "proposal_eta_jump_sq_mean", jump);
    put(row, "accepted_eta_jump_sq_mean", accept ? jump : 0);
    put(row, "legacy_working_scale", coefficient_scale);
    record(m1, "joint", "joint_at", row);
  }
  st.lower = vec(joint["TL"]);
  st.upper = vec(joint["TU"]);
  increment(frame, "coefficient_proposal_total", col);
  if (accept) {
    Vec proposed = vec(joint["Bprop"]);
    Idx at = selected(proposed_indicator);
    st.beta = Vec(st.beta.size(), 0);
    for (size_t j = 0; j < at.size(); ++j)
      st.beta[at[j]] = proposed[j];
    st.indicator = proposed_indicator;
    st.eta = ep;
    st.lower = vec(joint["TLProp"]);
    st.upper = vec(joint["TUProp"]);
    increment(frame, "acceptratio", col);
    increment(frame, "coefficient_accept_batch", col);
    increment(frame, "coefficient_accept_total", col);
  }
  if (adapt_coef && delay > 0 && iteration == delay) {
    set_number(frame, "coefficient_accept_batch", col, 0);
    if (nb && !Rf_isNull(frame["negbin_coefficient_proposal_var_reset"])) {
      coefficient_scale = as<double>(frame["negbin_coefficient_proposal_var_reset"]);
      set_number(frame, "coefficient_proposal_var", col, coefficient_scale);
    }
  }
  bs = adapt_coef
               ? batch_size(iteration, burnin, as<int>(frame["coefficient_adapt_batch"]), delay + 1)
               : 0;
  if (bs) {
    double rate = component(frame, "coefficient_accept_batch", col) / bs;
    coefficient_scale =
        adapt_legacy_coefficient(coefficient_scale, rate, component(frame, "coefficient_target_accept", col),
              component(frame, "coefficient_accept_tol_lower", col),
              component(frame, "coefficient_accept_tol_upper", col),
              as<double>(frame["coefficient_adapt_log_step"]),
              (!nb && frame.exists("binomial_coefficient_proposal_var_min") &&
               !Rf_isNull(frame["binomial_coefficient_proposal_var_min"]))
                ? as<double>(frame["binomial_coefficient_proposal_var_min"])
                : as<double>(frame["coefficient_proposal_var_min"]),
              as<double>(frame["coefficient_proposal_var_max"]));
    set_number(frame, "coefficient_proposal_var", col, coefficient_scale);
    set_number(frame, "coefficient_accept_batch", col, 0);
  }
  } // legacy joint proposal
  update_g(owner, st);

  // NB size is updated BEFORE the first final-latent draw, exactly as in R.
  // Recompute this predictor from the original selected design; do not replace
  // it by an incrementally cached predictor in the scalar proposal.
  if (nb) {
    Vec predictor = owner.predictor(st.beta, st.indicator);
    increment(frame, "additional_param_proposal_total", col);
    double current_log = std::log(st.shape);
    double proposed_log =
        R::rnorm(current_log, component(frame, "additional_param_proposal_sd", col));
    double proposed_size = std::exp(proposed_log);
    List bounds = countNormalBounds(av(column(Y, col)), av(predictor), type, proposed_size, cache);
    Vec lower = vec(bounds["lower"]), upper = vec(bounds["upper"]);
    List rows =
        speed1CountPair(correlations, labels, latent, col, av(upper), av(lower), av(st.upper),
                        av(st.lower), cache, conditional, moments, R_NilValue);
    Vec cr = vec(rows["log_prob_current"]), pr = vec(rows["log_prob_proposed"]);
    finite(cr);
    finite(pr);
    double lc = sum(cr), lp = sum(pr);
    require(R_FINITE(lc) && R_FINITE(lp), "NB size interval sum overflow");
    double sd = as<double>(frame["log_additional_param_prior_sd"]);
    double prior = R::dnorm(proposed_log, 0, sd, true) - proposed_log -
                   R::dnorm(current_log, 0, sd, true) + current_log;
    double proposal_ratio = proposed_log - current_log;
    double log_ratio = prior + lp - lc + proposal_ratio;
    bool accepted = std::log(R::runif(0, 1)) < log_ratio;
    if (accepted) {
      st.shape = proposed_size;
      st.lower = lower;
      st.upper = upper;
      increment(frame, "additional_param_accept_count", col);
      increment(frame, "additional_param_accept_total", col);
    }
    bool adapt_size = as<bool>(frame["adapt_additional_params"]);
    delay = as<int>(frame["additional_param_adapt_delay"]);
    if (adapt_size && delay > 0 && iteration == delay) {
      // Retain the original NB-specific reporting-counter reset as well.
      set_number(frame, "additional_param_accept_count", col, 0);
      set_number(frame, "additional_param_accept_total", col, 0);
      set_number(frame, "additional_param_proposal_total", col, 0);
    }
    bs = adapt_size ? batch_size(iteration, burnin, as<int>(frame["additional_param_adapt_batch"]),
                                 delay + 1)
                    : 0;
    if (bs) {
      double rate = component(frame, "additional_param_accept_count", col) / bs,
             tol = as<double>(frame["additional_param_accept_tol"]);
      double proposal_sd = adapt(component(frame, "additional_param_proposal_sd", col), rate,
                                 component(frame, "additional_param_target_accept", col), tol, tol,
                                 as<double>(frame["additional_param_adapt_log_step"]),
                                 as<double>(frame["additional_param_min_proposal_sd"]),
                                 as<double>(frame["additional_param_max_proposal_sd"]));
      set_number(frame, "additional_param_proposal_sd", col, proposal_sd);
      set_number(frame, "additional_param_accept_count", col, 0);
    }
  }
  st.z = vec(speed1CountRefresh(correlations, labels, latent, col, av(st.lower), av(st.upper),
                                conditional, moments));
  for (int i = 0; i < owner.n; ++i)
    Z(i, col) = st.z[i];
  ++owner.count_refreshes;

  Likelihood likelihood(column(Y, col), Z, k, st.shape, labels, invR, cache, conditional);
  likelihood.type = type;
  likelihood.correlations = correlations;
  likelihood.moments = moments;
  birth_death(owner, st, Rh, likelihood, m2, k, iteration, burnin, Z);
  swaps(owner, st, likelihood, swap, k, iteration, burnin, Z);
  marginal_count_swaps(owner, st, likelihood, k, iteration, Z);
  owner.count_refreshes += likelihood.refreshes;
  local_moves(owner, st, Rh, likelihood, m1, k, iteration, burnin, Z);
  final_records(owner, st, m1, m2, k, iteration, burnin);

  NumericVector beta = clone(as<NumericVector>(frame["beta_current"])),
                indicator = clone(as<NumericVector>(frame["gamma_current"])),
                g = clone(as<NumericVector>(frame["g"]));
  for (int j = start; j < end; ++j) {
    beta[j] = st.beta[j - start];
    indicator[j] = st.indicator[j - start];
  }
  for (int q = 0; q < owner.p; ++q)
    g[col * owner.p + q] = st.g[q];
  if (nb) {
    NumericVector sizes = clone(as<NumericVector>(frame["negBinomPar"]));
    sizes[index] = st.shape;
    frame["negBinomPar"] = sizes;
  }
  NumericMatrix eta = clone(as<NumericMatrix>(frame["linear_predictor_current"])),
                latent_eta = clone(as<NumericMatrix>(frame["latent_linear_predictor"])),
                lower = clone(as<NumericMatrix>(frame["TL"])),
                upper = clone(as<NumericMatrix>(frame["TU"])),
                varz = clone(as<NumericMatrix>(frame["var_z"]));
  Vec working(owner.n);
  if(use_mala) {
    for(int i=0;i<owner.n;++i) working[i]=st.eta[i]+coefficient_scale*st.z[i];
  } else working=vec(joint["ZTilde"]);
  for (int i = 0; i < owner.n; ++i) {
    eta(i, col) = st.eta[i];
    latent_eta(i, col) = working[i];
    lower(i, col) = st.lower[i];
    upper(i, col) = st.upper[i];
    varz(i, col) = coefficient_scale;
  }
  frame["beta_current"] = beta;
  frame["gamma_current"] = indicator;
  frame["g"] = g;
  frame["linear_predictor_current"] = eta;
  frame["latent_linear_predictor"] = latent_eta;
  frame["latent_z"] = Z;
  frame["TL"] = lower;
  frame["TU"] = upper;
  frame["var_z"] = varz;
  frame["dpropormat"] = dcor;
  frame[counter] = double(index + 1);
  frame["speed1_likelihood_hits"] = as<int>(frame["speed1_likelihood_hits"]) + likelihood.hits;
  frame["speed1_likelihood_misses"] =
      as<int>(frame["speed1_likelihood_misses"]) + likelihood.misses;
}

// The same exact rejection sampler as gaussian_variance_exact.R. Keep every
// scalar operation and normal/uniform draw in the original order.
NumericVector nativeGaussianVarianceExact(double n, double A, double C, double eps,
                                          int max_attempts = 100000) {
  using namespace bnpmccr_native;
  require(R_FINITE(n) && R_FINITE(A) && R_FINITE(C) && R_FINITE(eps) && n >= 1 &&
              n == std::floor(n) && A >= 0 && eps > 0,
          "invalid Gaussian full-conditional inputs");
  double power = n + 2 * eps - 1, rate = A / 2 + eps;
  double disc = std::sqrt(C * C + 8 * rate * power);
  double mode = C >= 0 ? 2 * power / (disc + C) : (disc - C) / (4 * rate);
  double sd = 1 / std::sqrt(2 * rate);
  require(R_FINITE(mode) && mode > 0 && R_FINITE(sd) && sd > 0,
          "Gaussian full conditional cannot be represented numerically");
  for (int attempt = 1; attempt <= max_attempts; ++attempt) {
    double q = R::rnorm(mode, sd);
    if (q <= 0 || !R_FINITE(q))
      continue;
    double relative = (q - mode) / mode;
    double log_accept = power * (std::log1p(relative) - relative);
    if (std::log(R::runif(0, 1)) <= log_accept) {
      double variance = 1 / (q * q);
      require(R_FINITE(variance) && variance > 0, "invalid Gaussian variance draw");
      return NumericVector::create(_["variance"] = variance, _["attempts"] = double(attempt),
                                   _["precision_mode"] = mode);
    }
  }
  stop("Gaussian rejection envelope exhausted; no fallback or ridge was used.");
}

std::string nativeConjugateVersion() { return "sampler_state_conjugate_transitions_v1"; }

// [[Rcpp::export(rng = false)]]
SEXP nativeConjugateCreate(Environment frame) { return nativeGammaCreate(frame); }

// [[Rcpp::export(rng = false)]]
List nativeConjugateInfo(SEXP token) {
  using namespace bnpmccr_native;
  require(TYPEOF(token) == EXTPTRSXP &&
              R_ExternalPtrTag(token) == Rf_install("bnpmccr_native_sampler_state_v1") &&
              R_ExternalPtrAddr(token),
          "invalid conjugate state handle");
  auto &s = *static_cast<SamplerState *>(R_ExternalPtrAddr(token));
  return List::create(
      _["version"] = nativeConjugateVersion(), _["gaussian_transitions"] = double(s.gaussian_calls),
      _["binary_transitions"] = double(s.binary_calls),
      _["ordinal_transitions"] = double(s.ordinal_calls),
      _["latent_refreshes"] = double(s.conjugate_refreshes), _["uses_R_callbacks"] = false);
}

void nativeConjugateStep(SEXP token, Environment frame, int k, int iteration) {
  using namespace bnpmccr_native;
  require(TYPEOF(token) == EXTPTRSXP &&
              R_ExternalPtrTag(token) == Rf_install("bnpmccr_native_sampler_state_v1") &&
              R_ExternalPtrAddr(token),
          "invalid conjugate state handle");
  auto &owner = *static_cast<SamplerState *>(R_ExternalPtrAddr(token));
  CharacterVector types = frame["responseType"];
  require(k >= 1 && k <= types.size(), "invalid conjugate margin index");
  const int col = k - 1, start = col * owner.p * owner.nb, end = k * owner.p * owner.nb;
  const int burnin = as<int>(frame["burnin"]);
  const std::string type = as<std::string>(types[col]);
  const bool gaussian = type == "Gaussian", ordinal = type == "ordinal";
  require(gaussian || ordinal || type == "binary", "conjugate response required");
  if (gaussian)
    ++owner.gaussian_calls;
  else if (ordinal)
    ++owner.ordinal_calls;
  else
    ++owner.binary_calls;

  // SPEED6's IntegerVector coercion/return is preserved, including when a
  // preceding native count/Gamma transition committed a numeric indicator.
  IntegerVector indicator = clone(as<IntegerVector>(frame["gamma_current"]));
  NumericVector beta = clone(as<NumericVector>(frame["beta_current"])),
                g = clone(as<NumericVector>(frame["g"])), d = clone(as<NumericVector>(frame["d"]));
  Mat Y = as<Mat>(frame["Y"]), eta_before = as<Mat>(frame["linear_predictor_current"]),
      Xmat = as<Mat>(frame["Xmat"]);
  NumericMatrix Z = clone(as<NumericMatrix>(frame["latent_z"])),
                working = clone(as<NumericMatrix>(frame["latent_linear_predictor"]));
  IntegerVector labels = frame["component_membership"];
  List correlations = frame["RCurr"], invR = frame["invRCurr"];
  SEXP cache = frame["opt2_cache"], conditional = frame["opt3d_cache"], opt9 = frame["opt9_design"],
       spline = frame["opt11_spline"];
  Vec Rh = vec(compute_Rh(invR, labels, k, conditional));
  Vec zeta = vec(compute_zeta(Z, invR, labels, k, conditional));
  Vec working_before(owner.n);
  if (!gaussian) {
    for (int i = 0; i < owner.n; ++i) {
      working_before[i] = Z(i, col) + eta_before(i, col);
      working(i, col) = working_before[i];
    }
    increment(frame, "c3_refresh_count", col);
    if (iteration > burnin)
      increment(frame, "c3_refresh_count_post", col);
  }

  Mat latent(Z.begin(), Z.nrow(), Z.ncol(), false, true);
  RObject moments(ordinal ? prepareMarginMoments(correlations, labels, latent, col, conditional)
                          : R_NilValue);
  struct ReleaseMoments {
    SEXP token;
    ~ReleaseMoments() {
      if (!Rf_isNull(token))
        releaseMarginMoments(token);
    }
  } release{moments};
  NumericMatrix dcor = clone(as<NumericMatrix>(frame["dpropormat"]));
  NumericMatrix dpropor = frame["dpropor"];
  for (int j = 0; j < types.size(); ++j)
    if (as<std::string>(types[j]) == "gamma")
      for (int i = 0; i < owner.n; ++i)
        dcor(i, j) = dpropor(i, j);

  Mat working_matrix(working.begin(), working.nrow(), working.ncol(), false, true);
  List coefficient = speed6ConjugateUpdate(
      indicator, owner.design, Xmat, owner.W, owner.fixed, as<arma::vec>(d), Y, working_matrix,
      types, as<arma::vec>(g), owner.nb, owner.p, k, start, end - 1, owner.omega, av(Rh), av(zeta),
      latent, eta_before, invR, as<arma::ivec>(labels), cache, opt9, spline, false,
      &owner.marginal_swaps, iteration);
  indicator = coefficient["Gamma"];
  Vec proposed_beta = vec(coefficient["Bprop"]), returned_working = vec(coefficient["ZTilde"]);
  if (!gaussian && as<bool>(frame["c3_check_state"])) {
    // Owned working_before replaces R serialization as an alias-free snapshot.
    require(returned_working.size() == size_t(owner.n), "C3 working-response size");
    finite(working_before);
    finite(returned_working);
    double difference = maxabs(add(returned_working, working_before, -1));
    double limit = as<double>(frame["c3_tolerance"]) * std::max(1.0, maxabs(working_before));
    if (difference > limit)
      stop("C3 knot/coefficient working-response mismatch at iteration %d, margin %d", iteration,
           k);
    increment(frame, "c3_check_count", col);
    double old = component(frame, "c3_max_abs_difference", col);
    set_number(frame, "c3_max_abs_difference", col,
               ISNAN(old) ? difference : std::max(old, difference));
    if (iteration > burnin) {
      increment(frame, "c3_check_count_post", col);
      old = component(frame, "c3_max_abs_difference_post", col);
      set_number(frame, "c3_max_abs_difference_post", col,
                 ISNAN(old) ? difference : std::max(old, difference));
    }
  }

  MarginState st;
  st.type = type;
  st.indicator = Vec(indicator.begin() + start, indicator.begin() + end);
  st.beta = Vec(end - start, 0);
  st.g = Vec(g.begin() + col * owner.p, g.begin() + k * owner.p);
  Idx selected_columns = selected(st.indicator);
  require(selected_columns.size() == proposed_beta.size(), "conjugate coefficient size");
  for (size_t j = 0; j < selected_columns.size(); ++j)
    st.beta[selected_columns[j]] = proposed_beta[j];
  // This uses the same R BLAS matrix-vector path, not an Armadillo expression.
  st.eta = multiply(columns(owner.design, selected_columns), proposed_beta);
  for (int j = start; j < end; ++j)
    beta[j] = st.beta[j - start];
  for (int i = 0; i < owner.n; ++i)
    working(i, col) = returned_working[i];

  NumericMatrix eta = clone(as<NumericMatrix>(frame["linear_predictor_current"]));
  for (int i = 0; i < owner.n; ++i)
    eta(i, col) = st.eta[i];
  if (gaussian)
    for (int i = 0; i < owner.n; ++i)
      Z(i, col) = (Y(i, col) - st.eta[i]) / d[col];
  update_g(owner, st);
  for (int q = 0; q < owner.p; ++q)
    g[col * owner.p + q] = st.g[q];

  if (gaussian) {
    Vec squares(owner.n), cross(owner.n);
    for (int i = 0; i < owner.n; ++i) {
      double residual = Y(i, col) - st.eta[i];
      double square = residual * residual;
      squares[i] = Rh[i] * square;
      cross[i] = residual * zeta[i];
    }
    NumericVector draw =
        nativeGaussianVarianceExact(owner.n, sum(squares), sum(cross),
                                    as<double>(frame["gaussian_variance_prior_eps"]), 100000);
    NumericVector d2 = clone(as<NumericVector>(frame["d2"]));
    d2[col] = draw["variance"];
    d[col] = std::sqrt(d2[col]);
    Environment diagnostics = frame["scalarfix_diag"];
    double attempts = draw["attempts"];
    increment(diagnostics, "updates", col);
    increment(diagnostics, "attempts", col, attempts);
    set_number(diagnostics, "max_attempts", col,
               std::max(component(diagnostics, "max_attempts", col), attempts));
    if (iteration > burnin) {
      increment(diagnostics, "post_updates", col);
      increment(diagnostics, "post_attempts", col, attempts);
    }
    for (int i = 0; i < owner.n; ++i)
      Z(i, col) = (Y(i, col) - st.eta[i]) / d[col];
    frame["d"] = d;
    frame["d2"] = d2;
  } else {
    NumericMatrix lower = clone(as<NumericMatrix>(frame["TL"])),
                  upper = clone(as<NumericMatrix>(frame["TU"])),
                  varz = clone(as<NumericMatrix>(frame["var_z"]));
    List cuts = clone(as<List>(frame["cutPoint"]));
    NumericVector cut = cuts[col];
    for (int i = 0; i < owner.n; ++i) {
      int y = int(Y(i, col));
      require(y >= 0 && y + 1 < cut.size(), "categorical response outside cutpoints");
      Z(i, col) = returned_working[i] - st.eta[i];
      lower(i, col) = cut[y] - st.eta[i];
      upper(i, col) = cut[y + 1] - st.eta[i];
      varz(i, col) = 1;
    }
    if (ordinal) {
      // Keep the original repeated predictor calculation before cutpoint MH.
      Vec cut_eta = owner.predictor(st.beta, st.indicator);
      int categories = int(component(frame, "nCat", col));
      require(categories >= 3 && cut.size() == categories + 1, "ordinal cutpoint dimensions");
      Vec spacing(categories - 2), proposed_spacing(categories - 2), prior_current(categories - 2),
          prior_proposed(categories - 2), exp_spacing(categories - 2);
      double sd = component(frame, "ordinal_cutpoint_proposal_sd", col);
      increment(frame, "ordinal_cutpoint_proposal_total", col);
      for (int j = 0; j < categories - 2; ++j)
        spacing[j] = std::log(cut[j + 2] - cut[j + 1]);
      for (int j = 0; j < categories - 2; ++j)
        proposed_spacing[j] = spacing[j] + R::rnorm(0, sd);
      for (int j = 0; j < categories - 2; ++j)
        exp_spacing[j] = std::exp(proposed_spacing[j]);
      NumericVector proposed_cut = clone(cut);
      proposed_cut[2] = exp_spacing[0];
      for (int j = 3; j < categories; ++j)
        proposed_cut[j] = sum(Vec(exp_spacing.begin(), exp_spacing.begin() + j - 1));
      for (int j = 1; j < categories; ++j)
        require(R_FINITE(proposed_cut[j]) && (j == 1 || proposed_cut[j] > proposed_cut[j - 1]),
                "ordinal proposal spacings cannot be represented");
      Vec lp(owner.n), up(owner.n);
      for (int i = 0; i < owner.n; ++i) {
        int y = int(Y(i, col));
        lp[i] = proposed_cut[y] - cut_eta[i];
        up[i] = proposed_cut[y + 1] - cut_eta[i];
        lower(i, col) = cut[y] - cut_eta[i];
        upper(i, col) = cut[y + 1] - cut_eta[i];
      }
      double prior_sd = as<double>(frame["ordinal_threshold_prior_sd"]);
      for (int j = 0; j < categories - 2; ++j) {
        prior_current[j] = R::dnorm(spacing[j], 0, prior_sd, true);
        prior_proposed[j] = R::dnorm(proposed_spacing[j], 0, prior_sd, true);
      }
      double prior_ratio = sum(prior_proposed) - sum(prior_current);
      Mat lm(lower.begin(), lower.nrow(), lower.ncol(), false, true),
          um(upper.begin(), upper.nrow(), upper.ncol(), false, true);
      List interval = updateLogDiffLike(correlations, labels, latent, col, av(up), av(lp), um, lm,
                                        cache, conditional, moments);
      Vec llp = vec(interval["log_prob_proposed"]), llc = vec(interval["log_prob_current"]);
      finite(llp);
      finite(llc);
      double proposed_log = sum(llp), current_log = sum(llc);
      require(R_FINITE(proposed_log) && R_FINITE(current_log), "ordinal likelihood sum overflow");
      double ratio = prior_ratio + proposed_log - current_log;
      if (std::log(R::runif(0, 1)) < ratio) {
        for (int j = 2; j < categories; ++j)
          cut[j] = proposed_cut[j];
        for (int i = 0; i < owner.n; ++i) {
          lower(i, col) = lp[i];
          upper(i, col) = up[i];
        }
        increment(frame, "ordinal_cutpoint_accept_batch", col);
        increment(frame, "ordinal_cutpoint_accept_total", col);
      }
      cuts[col] = cut;
      bool adapt_cut = as<bool>(frame["adapt_ordinal_cutpoint_proposals"]);
      int delay = as<int>(frame["ordinal_cutpoint_adapt_delay"]);
      if (adapt_cut && delay > 0 && iteration == delay)
        set_number(frame, "ordinal_cutpoint_accept_batch", col, 0);
      int bs = adapt_cut ? batch_size(iteration, burnin,
                                      as<int>(frame["ordinal_cutpoint_adapt_batch"]), delay + 1)
                         : 0;
      if (bs) {
        double rate = component(frame, "ordinal_cutpoint_accept_batch", col) / bs;
        double tol = as<double>(frame["ordinal_cutpoint_accept_tol"]);
        sd = adapt(sd, rate, as<double>(frame["ordinal_cutpoint_target_accept"]), tol, tol,
                   as<double>(frame["ordinal_cutpoint_adapt_log_step"]),
                   as<double>(frame["ordinal_cutpoint_min_proposal_sd"]),
                   as<double>(frame["ordinal_cutpoint_max_proposal_sd"]));
        set_number(frame, "ordinal_cutpoint_proposal_sd", col, sd);
        set_number(frame, "ordinal_cutpoint_accept_batch", col, 0);
      }
      frame["cutPoint"] = cuts;
    }
    Mat lm(lower.begin(), lower.nrow(), lower.ncol(), false, true),
        um(upper.begin(), upper.nrow(), upper.ncol(), false, true);
    Mat refreshed = updateZCurr(correlations, labels, latent, col, lm, um, conditional, moments);
    for (int i = 0; i < owner.n; ++i)
      Z(i, col) = refreshed(i, col);
    ++owner.conjugate_refreshes;
    frame["TL"] = lower;
    frame["TU"] = upper;
    frame["var_z"] = varz;
  }
  // New conjugate swaps were performed on the collapsed score before the
  // coefficient draw above; no marginal likelihood/latent-state refresh here.
  frame["gamma_current"] = indicator;
  frame["beta_current"] = beta;
  frame["g"] = g;
  frame["linear_predictor_current"] = eta;
  frame["latent_linear_predictor"] = working;
  frame["latent_z"] = Z;
  frame["dpropormat"] = dcor;
}
