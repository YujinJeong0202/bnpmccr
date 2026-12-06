// [[Rcpp::plugins(cpp11)]]
#include <Rcpp.h>
#include <algorithm>
#include <string>
#include <vector>
#include "bnpmccr_block_timing.h"
#include "bnpmccr_joint_transport.h"
using namespace Rcpp;

// Direct entry points into the unchanged transition kernels. Their exported R
// wrappers are deliberately bypassed: this driver owns the single RNG scope.
void nativeGammaStep(SEXP, Environment, int, int);
void nativeCountsStep(SEXP, Environment, int, int);
void nativeConjugateStep(SEXP, Environment, int, int);
void nativePsbpStep(SEXP, Environment, int);
void nativePsbpRecord(SEXP, Environment, int);
void nativePsbpOwnHistory(SEXP, Environment);
void nativeCorrelationStep(SEXP, Environment, int);
void speed1SamplesAppend(SEXP, List);

namespace {
void require(bool ok, const char *what) {
  if (!ok)
    stop("Native sampler: %s", what);
}
bool is_true(SEXP value) {
  return TYPEOF(value) == LGLSXP && XLENGTH(value) == 1 && LOGICAL(value)[0] == TRUE;
}
struct Timer {
  bool enabled;
  explicit Timer(bool on) : enabled(on) {}
  void enter(const std::string &name) {
    if (enabled)
      bnpmccr_timing::state().enter(name);
  }
  void leave() {
    if (enabled)
      bnpmccr_timing::state().leave();
  }
};
enum class Family { gamma, count, conjugate };
struct Margin {
  Family family;
  std::string label;
};

// This owner is scoped to one complete call, never a globally shared pointer.
// Mutable numeric state retains its R storage and is accessed only through the
// R C API by the compiled kernels; no R evaluator is involved. This also keeps
// the existing result types and independent kernel caches intact.
struct ChainState {
  Environment frame;
  const int iterations, burnin, margins, components, progress_every;
  const bool verbose;
  Timer timer;
  RObject gamma, counts, conjugate, correlation, psbp, samples, joint_transport;
  std::vector<Margin> order;
  List correlations_saved, cuts_saved, neg_saved, gamma_saved;
  NumericMatrix correction;
  int completed = 0;
  double margin_updates = 0;

  explicit ChainState(Environment input)
      : frame(input), iterations(as<int>(input["S"])), burnin(as<int>(input["burnin"])),
        margins(as<int>(input["m"])), components(as<int>(input["H"])),
        progress_every(as<int>(input["progress_every"])), verbose(is_true(input["verbose"])),
        timer(as<bool>(input["profile_on"])), gamma(input["native_gamma_handle"]),
        counts(input["native_counts_handle"]), conjugate(input["native_conjugate_handle"]),
        correlation(input["native_correlation_handle"]), psbp(input["native_psbp_handle"]),
        samples(input["speed1_samples"]), correlations_saved(clone(as<List>(input["Rsave"]))),
        cuts_saved(clone(as<List>(input["cutpointsave"]))),
        neg_saved(clone(as<List>(input["negparsave"]))),
        gamma_saved(clone(as<List>(input["gammaparsave"]))),
        correction(clone(as<NumericMatrix>(input["dpropor"]))) {
    require(iterations > 0 && margins > 0 && components > 0 && (!verbose || progress_every > 0),
            "invalid run dimensions or progress frequency");
    require(!correlation.isNULL() && !psbp.isNULL() && !samples.isNULL(),
            "native correlation/PSBP and SPEED1 sample buffers are required");
    require(correlations_saved.size() == iterations && cuts_saved.size() == iterations &&
                neg_saved.size() == iterations && gamma_saved.size() == iterations,
            "sample lists must be preallocated for every iteration");
    CharacterVector types = input["responseType"];
    require(types.size() == margins, "response count differs from state");
    for (int k = 0; k < margins; ++k) {
      const std::string type = as<std::string>(types[k]);
      Family family;
      if (type == "gamma") {
        require(!gamma.isNULL(), "native Gamma owner is missing");
        family = Family::gamma;
      } else if (type == "binomial" || type == "negative binomial") {
        require(!counts.isNULL(), "native count owner is missing");
        family = Family::count;
      } else {
        require(type == "Gaussian" || type == "binary" || type == "ordinal",
                "unsupported response family");
        require(!conjugate.isNULL(), "native conjugate owner is missing");
        family = Family::conjugate;
      }
      std::string label = "margin" + std::to_string(k + 1) + "_" + type;
      std::replace(label.begin(), label.end(), ' ', '_');
      order.push_back(Margin{family, label});
    }
    // The fitting frame and this owner exclusively use these mutable buffers.
    // The old standalone native_psbp path retains its copy-on-write behavior.
    frame["dpropor"] = correction;
    nativePsbpOwnHistory(psbp, frame);
    joint_transport = nativeJointTransportCreate(frame);
  }

  void margin_sweep(int s) {
    frame["countbinom"] = 0.0;
    frame["countnegbinom"] = 0.0;
    frame["countgamma"] = 0.0;
    for (int k = 0; k < margins; ++k) {
      checkUserInterrupt();
      frame["k"] = k + 1;
      timer.enter(order[k].label);
      timer.enter("knot_and_setup");
      timer.leave();
      switch (order[k].family) {
      case Family::gamma:
        timer.enter("native_gamma_transition");
        nativeGammaStep(gamma, frame, k + 1, s);
        break;
      case Family::count:
        timer.enter("native_count_transition");
        nativeCountsStep(counts, frame, k + 1, s);
        break;
      case Family::conjugate:
        timer.enter("native_conjugate_transition");
        nativeConjugateStep(conjugate, frame, k + 1, s);
        break;
      }
      timer.leave();
      timer.leave();
      ++margin_updates;
    }
  }

  void save(int s) {
    List r = frame["RCurr"];
    require(r.size() == components, "correlation component count changed");
    NumericMatrix flat(margins * margins, components);
    for (int h = 0; h < components; ++h) {
      NumericMatrix a = r[h];
      require(a.nrow() == margins && a.ncol() == margins, "correlation dimensions changed");
      std::copy(a.begin(), a.end(), flat.begin() + h * margins * margins);
    }
    correlations_saved[s - 1] = flat;
    // Explicit snapshots prevent later kernel commits from changing old draws.
    cuts_saved[s - 1] = clone(as<List>(frame["cutPoint"]));
    neg_saved[s - 1] = clone(as<NumericVector>(frame["negBinomPar"]));
    gamma_saved[s - 1] = clone(as<NumericVector>(frame["gammaAlpha"]));
    speed1SamplesAppend(
        samples,
        List::create(_["beta"] = frame["beta_current"], _["beta_x"] = frame["psbp_beta_current"],
                     _["gamma"] = frame["gamma_current"], _["g"] = frame["g"],
                     _["g_h"] = frame["gh"], _["numPI"] = frame["num_pi"], _["d"] = frame["d"],
                     _["alpha_h"] = frame["alpha_h"], _["neg"] = frame["negBinomPar"]));
  }

  void run() {
    for (int s = 1; s <= iterations; ++s) {
      checkUserInterrupt();
      frame["s"] = s;
      timer.enter(s <= burnin ? "burnin" : "sampling");
      margin_sweep(s);
      timer.enter("gaussian_latent_joint_transport");
      nativeJointTransportStep(joint_transport, frame, s);
      timer.leave();
      // This partially collapsed move MUST precede allocation/z-star refresh.
      if (frame.exists("weight_block_callback") && !Rf_isNull(frame["weight_block_callback"]) &&
          s >= as<int>(frame["weight_block_start"]) && s % as<int>(frame["weight_block_every"]) == 0) {
        timer.enter("mixture_weight_order_block");
        PutRNGstate();
        try { Function callback = frame["weight_block_callback"]; callback(frame, s); }
        catch (...) { GetRNGstate(); throw; }
        GetRNGstate();
        timer.leave();
      }
      nativePsbpStep(psbp, frame, s);
      // nativePsbpStep leaves the parameter block open, just as the R driver.
      timer.leave();
      timer.enter("correlation_iw_mh");
      nativeCorrelationStep(correlation, frame, s);
      std::fill(correction.begin(), correction.end(), 1.0);
      NumericMatrix dcor = frame["dpropormat"];
      std::fill(dcor.begin(), dcor.end(), 1.0);
      timer.leave();
      timer.enter("save_and_progress");
      nativePsbpRecord(psbp, frame, s);
      save(s);
      if (verbose && s % progress_every == 0) {
        REprintf("fit_bnpmccr: iteration %d / %d completed.\n", s, iterations);
        nativeJointTransportProgress(joint_transport);
      }
      timer.leave();
      timer.leave();
      completed = s;
    }
    frame["Rsave"] = correlations_saved;
    frame["cutpointsave"] = cuts_saved;
    frame["negparsave"] = neg_saved;
    frame["gammaparsave"] = gamma_saved;
  }
};
} // namespace

// [[Rcpp::export(rng = false)]]
std::string nativeSamplerVersion() { return "native_esjd_weight_block_v1_20261106"; }

// The generated wrapper owns one RNGScope for the entire chain. The existing
// PSBP kernel suppresses its membership sampler's nested RNG synchronization.
// A scheduled weight block may call R, with explicit RNG synchronization.
// [[Rcpp::export]]
List nativeSamplerRun(Environment frame) {
  ChainState state(frame);
  state.run();
  return List::create(
      _["version"] = nativeSamplerVersion(), _["iterations"] = state.completed,
      _["margin_transitions"] = state.margin_updates, _["sample_rows"] = state.completed,
      _["mcmc_boundary_calls"] = 1L, _["uses_R_callbacks"] = !Rf_isNull(frame["weight_block_callback"]), _["outer_loop_in_R"] = false,
      _["state_storage"] = "R objects managed by the native driver", _["owns_psbp_history"] = true,
      _["initialization_in_R"] = true, _["output_assembly_in_R"] = true,
      _["gaussian_latent_transport"] = nativeJointTransportInfo(state.joint_transport));
}
