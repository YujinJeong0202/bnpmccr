// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
#include "bnpmccr_knot_prior.h"
#include "bnpmccr_opt2_cache.h"
#include "bnpmccr_sweep_weighted_gram.h"
#include <memory>
#include "bnpmccr_speed6_conjugate.h"
#include "bnpmccr_opt4_mode.h"
#include "bnpmccr_opt6_mode.h"
#include <numeric>
#include <vector>
#include <algorithm>
#include <map>
#include <tuple>
#include <limits>
#include <chrono>
#include <functional>
#include "bnpmccr_opt11_spline_handle.h"
#include "bnpmccr_speed5_workspace.h"
using namespace Rcpp;
using namespace arma;

// [[Rcpp::export]]
std::string marginalKnotVersion() { return "PSBP_knot_logweights_v1"; }








// Experimental Gaussian-only collapsed swaps. Disabled by default; the scoped
// R experiment wrapper configures this state before a fit and restores it after.
namespace bnpmccr_gswap {
struct Count { int scheduled=0,proposed=0,accepted=0,skipped=0,verified=0; double max_error=0; };
struct Row {
  int iteration,margin,block,step,r,K;
  bool proposed=false,accepted=false;
  double score_ratio=NA_REAL,prior_ratio=NA_REAL,q_ratio=NA_REAL,log_alpha=NA_REAL;
  std::string before,proposal,after;
};
struct State {
  int steps=0;
  double two_prob=.2;
  bool verify=false,record=false;
  std::map<int,int> iterations;
  std::map<std::tuple<int,int,int>,Count> counts;
  std::vector<Row> trace;
};
inline State& state() { static State value; return value; }
inline std::vector<int> subset(std::vector<int> pool,int r) {
  for(int j=0;j<r;++j) {
    const int at=j+int(std::floor(R::runif(0,1)*(pool.size()-j)));
    std::swap(pool[j],pool[at]);
  }
  pool.resize(r);return pool;
}
inline std::string mask(const Rcpp::IntegerVector& gamma,int start,int begin,int L) {
  std::string value;value.reserve(L);
  for(int j=0;j<L;++j)value.push_back(gamma[start+begin+j]?'1':'0');
  return value;
}
}

// [[Rcpp::export]]
Rcpp::List gaussianKnotSwapControl(int steps=0,double two_prob=.2,
                                  bool verify=false,bool record=false) {
  if(steps<0 || steps>50 || !std::isfinite(two_prob) || two_prob<0 || two_prob>1)
    Rcpp::stop("Invalid Gaussian swap steps or two-knot probability.");
  auto& s=bnpmccr_gswap::state();
  Rcpp::List old=Rcpp::List::create(_["steps"]=s.steps,_["two_prob"]=s.two_prob,
    _["verify"]=s.verify,_["record"]=s.record);
  s=bnpmccr_gswap::State();s.steps=steps;s.two_prob=two_prob;s.verify=verify;s.record=record;
  return old;
}

// [[Rcpp::export]]
Rcpp::List gaussianKnotSwapInfo() {
  const auto& s=bnpmccr_gswap::state();
  const int n=s.counts.size();
  IntegerVector margin(n),block(n),r(n),scheduled(n),proposed(n),accepted(n),skipped(n),verified(n);
  NumericVector max_error(n);
  int i=0;
  for(const auto& kv:s.counts) {
    margin[i]=std::get<0>(kv.first);block[i]=std::get<1>(kv.first);r[i]=std::get<2>(kv.first);
    scheduled[i]=kv.second.scheduled;proposed[i]=kv.second.proposed;accepted[i]=kv.second.accepted;
    skipped[i]=kv.second.skipped;verified[i]=kv.second.verified;max_error[i]=kv.second.max_error;++i;
  }
  const int nt=s.trace.size();
  IntegerVector ti(nt),tm(nt),tb(nt),ts(nt),tr(nt),tk(nt);
  LogicalVector tp(nt),ta(nt);
  NumericVector td(nt),tprior(nt),tq(nt),tl(nt);
  CharacterVector before(nt),proposal(nt),after(nt);
  for(int j=0;j<nt;++j) {
    const auto& a=s.trace[j];ti[j]=a.iteration;tm[j]=a.margin;tb[j]=a.block;ts[j]=a.step;
    tr[j]=a.r;tk[j]=a.K;tp[j]=a.proposed;ta[j]=a.accepted;td[j]=a.score_ratio;
    tprior[j]=a.prior_ratio;tq[j]=a.q_ratio;tl[j]=a.log_alpha;
    before[j]=a.before;proposal[j]=a.proposal;after[j]=a.after;
  }
  return List::create(_["version"]="gaussian_collapsed_swap12_v1_20261027",
    _["steps_per_gaussian_predictor_block"]=s.steps,_["two_knot_probability"]=s.two_prob,
    _["verify"]=s.verify,_["record_trace"]=s.record,
    _["target_changed"]=false,_["prior_changed"]=false,
    _["summary"]=DataFrame::create(_["margin"]=margin,_["predictor_block"]=block,
      _["swap_size"]=r,_["scheduled"]=scheduled,_["proposed"]=proposed,
      _["accepted"]=accepted,_["skipped"]=skipped,_["verified"]=verified,
      _["max_reference_log_ratio_error"]=max_error),
    _["trace"]=DataFrame::create(_["iteration"]=ti,_["margin"]=tm,_["predictor_block"]=tb,
      _["step"]=ts,_["swap_size"]=tr,_["K"]=tk,_["proposed"]=tp,_["accepted"]=ta,
      _["log_score_ratio"]=td,_["log_prior_ratio"]=tprior,_["log_q_ratio"]=tq,
      _["log_acceptance"]=tl,_["before_mask"]=before,_["proposal_mask"]=proposal,
      _["after_mask"]=after));
}

// Experimental exact Gaussian auxiliary-subset blocked Gibbs. OFF by default.
namespace bnpmccr_gblock {
struct Row {
  int iteration,margin,block,K,r,candidates,moved;
  int verified=0;
  double max_error=0,delta=0,logp_before=0,logp_after=0,entropy=0;
  double max_probability=0,expected_moved=0,seconds=0;
  std::string before,after,retained,mode;
};
struct State {
  int every=0,max_knots=3,predictor_block=1;
  bool verify=false,record=false;
  int updates=0,changed=0,verified=0;
  double candidates=0,max_error=0,seconds=0;
  std::map<int,int> iterations;
  std::vector<Row> trace;
};
inline State& state(){static State s;return s;}
inline std::vector<std::vector<int>> combinations(const std::vector<int>& pool,int r) {
  std::vector<std::vector<int>> out;std::vector<int> cur;
  std::function<void(int,int)> visit=[&](int begin,int left){
    if(left==0){out.push_back(cur);return;}
    for(int j=begin;j<=int(pool.size())-left;++j){cur.push_back(pool[j]);visit(j+1,left-1);cur.pop_back();}
  };
  visit(0,r);return out;
}
}

// [[Rcpp::export]]
Rcpp::List gaussianKnotBlockControl(int every=0,int max_knots=3,int predictor_block=1,
                                   bool verify=false,bool record=false) {
  if(every<0 || max_knots<1 || max_knots>3 || predictor_block<0)
    Rcpp::stop("Invalid Gaussian blocked Gibbs controls.");
  auto& s=bnpmccr_gblock::state();
  List old=List::create(_["every"]=s.every,_["max_knots"]=s.max_knots,
    _["predictor_block"]=s.predictor_block,_["verify"]=s.verify,_["record"]=s.record);
  s=bnpmccr_gblock::State();s.every=every;s.max_knots=max_knots;s.predictor_block=predictor_block;
  s.verify=verify;s.record=record;return old;
}

// [[Rcpp::export]]
Rcpp::List gaussianKnotBlockInfo() {
  const auto& s=bnpmccr_gblock::state();int n=s.trace.size();
  IntegerVector it(n),margin(n),block(n),K(n),r(n),nc(n),moved(n),verified(n);
  NumericVector err(n),delta(n),lb(n),la(n),ent(n),mp(n),em(n),sec(n);
  CharacterVector before(n),after(n),retained(n),mode(n);
  for(int j=0;j<n;++j){const auto& a=s.trace[j];it[j]=a.iteration;margin[j]=a.margin;block[j]=a.block;
    K[j]=a.K;r[j]=a.r;nc[j]=a.candidates;moved[j]=a.moved;verified[j]=a.verified;err[j]=a.max_error;
    delta[j]=a.delta;lb[j]=a.logp_before;la[j]=a.logp_after;ent[j]=a.entropy;mp[j]=a.max_probability;
    em[j]=a.expected_moved;sec[j]=a.seconds;before[j]=a.before;after[j]=a.after;
    retained[j]=a.retained;mode[j]=a.mode;}
  List tr=List::create(_["iteration"]=it,_["margin"]=margin,_["predictor_block"]=block,
    _["K"]=K,_["resampled_knots"]=r,_["candidate_count"]=nc,_["moved_knots"]=moved,
    _["verified_scores"]=verified,_["max_reference_ratio_error"]=err,
    _["selected_log_score_ratio"]=delta,_["log_probability_before"]=lb,
    _["log_probability_after"]=la,_["conditional_entropy"]=ent,
    _["conditional_max_probability"]=mp,_["conditional_expected_moved"]=em,
    _["elapsed_seconds"]=sec,_["before_mask"]=before,_["after_mask"]=after,
    _["retained_mask"]=retained,_["conditional_mode_mask"]=mode);
  tr.attr("class")="data.frame";tr.attr("row.names")=IntegerVector::create(NA_INTEGER,-n);
  return List::create(_["version"]="gaussian_collapsed_aux_block3_v1_20261027",
    _["every"]=s.every,_["max_knots"]=s.max_knots,_["predictor_block"]=s.predictor_block,
    _["verify"]=s.verify,_["record_trace"]=s.record,_["target_changed"]=false,
    _["prior_changed"]=false,_["updates"]=s.updates,_["changed"]=s.changed,
    _["candidate_scores"]=s.candidates,_["verified_scores"]=s.verified,
    _["max_reference_ratio_error"]=s.max_error,_["elapsed_seconds"]=s.seconds,_["trace"]=tr);
}

// Fixed numerical policy validated against the previous all-native-fast engine.
static bnpmccr_opt3a::Mode opt3a_mode_from_R() {
  return bnpmccr_opt3a::FAST;
}

// ===== Cholesky-based calculation =====
struct CholStats {
  double logdet;  // log|Σ|
  double quad;    // μᵀ Σ^{-1} μ
};

inline CholStats chol_stats(arma::mat Sigma, const arma::vec& mu) {
  // stability
  Sigma = 0.5 * (Sigma + Sigma.t());
  arma::mat L;
  bool ok = arma::chol(L, Sigma, "lower");
  if (!ok) Rcpp::stop("Marginal knot posterior precision is not SPD; no ridge fallback applied.");

  const double logdet = 2.0 * arma::sum(arma::log(L.diag()));
  arma::vec y = arma::solve(arma::trimatl(L), mu); // L y = μ → y = L^{-1} μ
  const double quad = arma::dot(y, y);             // μᵀ Σ^{-1} μ
  return {logdet, quad};
}

//------------------------------------------------------------------------------
// bdiag_rcpp
//------------------------------------------------------------------------------
arma::mat bdiag_rcpp(const Rcpp::List& mats) {
  int total_rows = 0, total_cols = 0;
  int n = mats.size();

  for (int i = 0; i < n; i++) {
    arma::mat current = as<arma::mat>(mats[i]);
    total_rows += current.n_rows;
    total_cols += current.n_cols;
  }

  arma::mat ans(total_rows, total_cols, arma::fill::zeros);

  int i1 = 0, j1 = 0;
  for (int i = 0; i < n; i++) {
    arma::mat current = as<arma::mat>(mats[i]);
    int nrows = current.n_rows, ncols = current.n_cols;
    ans.submat(i1, j1, i1 + nrows - 1, j1 + ncols - 1) = current;
    i1 += nrows; j1 += ncols;
  }
  return ans;
}

//------------------------------------------------------------------------------
// sampleGammaCpp
//------------------------------------------------------------------------------
Rcpp::IntegerVector sampleGammaSpeed6Core(Rcpp::IntegerVector Gammacurr,
                                   const arma::mat& totalW,
                                   const arma::mat& Xmat,
                                   const arma::mat& W,
                                   const arma::mat& blockPriorInv,
                                   const arma::vec& d,
                                   const arma::mat& Y,
                                   const arma::mat& ZTilde,
                                   Rcpp::CharacterVector responseType,
                                   const arma::vec& g,
                                   int num_basis,
                                   int p,
                                   int k,
                                   int start,
                                   int end,
                                   double omegaM,
                                   const arma::vec& Rh,
                                   const arma::vec& zeta,
                                   SEXP opt2_cache,
                                   SEXP opt9_design,
                                   SEXP opt11_spline, bnpmccr_speed6::Handoff* handoff) {

  int totalW_cols = totalW.n_cols;
  bnpmccr_knot::require_omega(omegaM);
  if (num_basis < 2 || p < 1 || k < 1 || k > responseType.size() ||
      Xmat.n_cols != static_cast<arma::uword>(p) ||
      totalW_cols != p * num_basis || start < 0 ||
      end - start + 1 != totalW_cols || end >= Gammacurr.size()) {
    Rcpp::stop("Invalid marginal knot block dimensions.");
  }
  for (int col=0; col<totalW_cols; ++col) {
    const int value=Gammacurr[start+col];
    if (value != 0 && value != 1) Rcpp::stop("Invalid marginal knot indicator.");
    const bool mandatory = col < p || ((col-p) % (num_basis-1) == 0);
    if (mandatory && value != 1) Rcpp::stop("Mandatory marginal coefficient excluded.");
  }

  bnpmccr_opt2::Workspace* cache=bnpmccr_opt2::workspace(opt2_cache);
  bnpmccr_opt2::prepare_gram(cache,W,num_basis-1,opt9_design);

  // always included
  std::vector<int> alwaysIncluded;
  for (int j = 0; j < p; j++) {
    alwaysIncluded.push_back(p + (num_basis - 1) * j);
  }

  // OPT1: a call-local cache, never shared between margins, iterations or fits.
  // The matrix expressions below are the original per-model expressions.
  // Do not replace them with a full-Gram submatrix or another factorization:
  // those can change floating-point rounding even when algebraically equal.
  struct MarginalScore { CholStats chol; double logdet_prior; std::shared_ptr<bnpmccr_opt6::KnotScore> factors; std::shared_ptr<const arma::mat> raw_prior; };
  bool have_score = false;
  std::vector<int> saved_idx;
  MarginalScore saved_score;
  // A new cache for this one margin/sweep; never reused after Rh/scale change.
  const bnpmccr_opt3a::Mode opt3a_mode = opt3a_mode_from_R();
  const bnpmccr_opt4::Mode opt4_mode=bnpmccr_opt4::mode_from_R();
  std::unique_ptr<bnpmccr_opt3a::SweepWeightedGram> weighted_gram;
  std::unique_ptr<bnpmccr_opt3a::SweepWeightedGram> reference_weighted_gram;
  const auto opt10_gram_mode=bnpmccr_opt10::mode_from_R("gram");
  bool opt10_reference_only=false;
  const bnpmccr_opt6::Mode opt6_mode=bnpmccr_opt6::mode_from_R();
  const bool sufficient=opt6_mode!=bnpmccr_opt6::OFF;
  const auto opt11_gram_mode=bnpmccr_opt11::mode_from_R("gram");
  bnpmccr_opt11::SplineDesign* spline=nullptr;
  if(opt11_gram_mode!=bnpmccr_opt11::OFF && sufficient && opt3a_mode==bnpmccr_opt3a::FAST && !Rf_isNull(opt11_spline)) {
    bnpmccr_timing::Scope timer("opt11_spline_bind");spline=bnpmccr_opt11::spline_handle(opt11_spline);
    if(!spline->matches(totalW))Rcpp::stop("OPT11 spline representation belongs to a different original design.");
  }
  arma::mat spline_gram;
  bool spline_disabled=false,spline_screened=false;
  const bool approximate_gram=(opt10_gram_mode!=bnpmccr_opt10::OFF || spline);

  bnpmccr_opt6::SelectedKnotSystem sufficient_system;
  arma::vec full_rhs;
  bool have_working_term=false;
  double sigma_scale=0.0;
  arma::vec term;
  auto compute_score = [&](const std::vector<int>& indices) -> MarginalScore {
    if(cache && cache->prior_mode!=bnpmccr_opt8::OFF) cache->gram.bind(W);
    arma::uvec idx_u(indices.size());
    for (unsigned int t = 0; t < indices.size(); ++t) idx_u[t] = indices[t];
    arma::mat W_model = totalW.cols(idx_u);
    std::vector<int> new_idx;
    for (unsigned int t = p; t < indices.size(); ++t) new_idx.push_back(indices[t] - p);
    std::vector<int> subidx;
    for (auto v : new_idx) if (v <= (num_basis - 1) - 1) subidx.push_back(v);
    const int start_g = (k - 1) * p;
    const int end_g = k * p - 1;
    arma::vec sub_g = g.subvec(start_g, end_g);
    bnpmccr_opt4::PriorBlocks prior(blockPriorInv,idx_u.n_elem,opt4_mode);
    if (!subidx.empty()) {
      arma::uvec subidx_u(subidx.size());
      for (unsigned int t = 0; t < subidx.size(); ++t) subidx_u[t] = subidx[t];
      prior.append(bnpmccr_opt2::legacy_scaled_gram(cache,W,subidx_u,1.0 / sub_g[0]));
    }
    for (int q = 2; q <= p; ++q) {
      const int lower_bound = (q - 1) * (num_basis - 1);
      const int upper_bound = q * (num_basis - 1) - 1;
      std::vector<int> subidx_q;
      for (auto v : new_idx) if (v >= lower_bound && v <= upper_bound) subidx_q.push_back(v);
      if (!subidx_q.empty()) {
        arma::uvec subidx_q_u(subidx_q.size());
        for (unsigned int t = 0; t < subidx_q.size(); ++t) subidx_q_u[t] = subidx_q[t];

        arma::mat block = bnpmccr_opt2::legacy_scaled_gram(cache,W,subidx_q_u,1.0 / sub_g[q - 1]);
        prior.append(block);
      }
    }
    arma::mat bdiagmat=prior.finish();
    if (!have_working_term) {
      const bool isGaussian = (as<std::string>(responseType[k - 1]) == "Gaussian");
      if (isGaussian) {
        double d_k = d[k - 1];
        sigma_scale = 1.0 / (d_k * d_k);
        term = (1.0 / d_k) * zeta + sigma_scale * (Rh % Y.col(k - 1));
      } else {
        sigma_scale = 1.0;
        term = zeta + (Rh % ZTilde.col(k - 1));
      }
      have_working_term=true;
    }
    arma::vec mu = W_model.t() * term;
    arma::mat Sigma;
    if (opt3a_mode == bnpmccr_opt3a::OFF) {
      // Exact legacy expression, including tiny Armadillo/BLAS paths.
      arma::mat W_weighted = W_model; W_weighted.each_col() %= Rh;
      Sigma = sigma_scale * (W_model.t() * W_weighted) + bdiagmat;
    } else {
      // A fallback/verification must not read tiled values from the fast cache.
      auto& reference_cache=opt10_gram_mode==bnpmccr_opt10::OFF?weighted_gram:reference_weighted_gram;
      if (!reference_cache) reference_cache.reset(new bnpmccr_opt3a::SweepWeightedGram(
        totalW, Rh, sigma_scale, opt3a_mode,bnpmccr_opt10::OFF));
      Sigma = reference_cache->precision(idx_u, W_model, bdiagmat);
    }
    bdiagmat = 0.5 * (bdiagmat + bdiagmat.t());
    double logdet_prior = arma::log_det_sympd(bdiagmat);
    CholStats cs = chol_stats(Sigma, mu);
    return MarginalScore{cs, logdet_prior, std::shared_ptr<bnpmccr_opt6::KnotScore>(), nullptr};
  };
  // OPT6 keeps the existing exact selected-block prior computation and lazy
  // ordered-pair likelihood cache. It removes repeated n-by-d design copies
  // and computes totalW' * term once. No full likelihood Gram is constructed.
  const auto speed5_knots=bnpmccr_speed5::mode_from_R("knots");
  arma::vec speed5_sub_g;
  auto assemble_optimized_prior = [&](const std::vector<int>& indices) -> arma::mat {
    arma::uvec idx_u(indices.size());
    for(arma::uword j=0;j<idx_u.n_elem;++j)idx_u[j]=indices[j];
    bnpmccr_opt4::PriorBlocks prior(blockPriorInv,idx_u.n_elem,opt4_mode);
    if(speed5_knots!=bnpmccr_speed5::OFF) {
      if(speed5_sub_g.n_elem==0) speed5_sub_g=g.subvec((k-1)*p,k*p-1);
      // One scan groups selected original W columns; unchanged block order and
      // original scaled_gram expression. The existing OPT8 cache is unchanged.
      std::vector<std::vector<arma::uword>> groups(static_cast<std::size_t>(p));
      for(arma::uword j=p;j<idx_u.n_elem;++j){
        const arma::uword wcol=idx_u[j]-p;groups[wcol/(num_basis-1)].push_back(wcol);
      }
      for(int q=0;q<p;++q)if(!groups[q].empty()){
        const arma::uvec cols(groups[q]);
        const arma::mat block=bnpmccr_opt2::scaled_gram(cache,W,cols,1.0/speed5_sub_g[q]);
        prior.append(block);
      }
    } else {
    std::vector<int> new_idx;
    for (unsigned int t = p; t < indices.size(); ++t) new_idx.push_back(indices[t] - p);
    std::vector<int> subidx;
    for (auto v : new_idx) if (v <= (num_basis - 1) - 1) subidx.push_back(v);
    const int start_g = (k - 1) * p;
    const int end_g = k * p - 1;
    arma::vec sub_g = g.subvec(start_g, end_g);
    if (!subidx.empty()) {
      arma::uvec subidx_u(subidx.size());
      for (unsigned int t = 0; t < subidx.size(); ++t) subidx_u[t] = subidx[t];
      prior.append(bnpmccr_opt2::scaled_gram(cache,W,subidx_u,1.0 / sub_g[0]));
    }
    for (int q = 2; q <= p; ++q) {
      const int lower_bound = (q - 1) * (num_basis - 1);
      const int upper_bound = q * (num_basis - 1) - 1;
      std::vector<int> subidx_q;
      for (auto v : new_idx) if (v >= lower_bound && v <= upper_bound) subidx_q.push_back(v);
      if (!subidx_q.empty()) {
        arma::uvec subidx_q_u(subidx_q.size());
        for (unsigned int t = 0; t < subidx_q.size(); ++t) subidx_q_u[t] = subidx_q[t];

        arma::mat block = bnpmccr_opt2::scaled_gram(cache,W,subidx_q_u,1.0 / sub_g[q - 1]);
        prior.append(block);
      }
    }
    }
    arma::mat bdiagmat=prior.finish();
    if(speed5_knots==bnpmccr_speed5::VERIFY) {
      const auto reference_prior = [&]() -> arma::mat {
        std::vector<int> new_idx;
        for (unsigned int t = p; t < indices.size(); ++t) new_idx.push_back(indices[t] - p);
        std::vector<int> subidx;
        for (auto v : new_idx) if (v <= (num_basis - 1) - 1) subidx.push_back(v);
        const int start_g = (k - 1) * p;
        const int end_g = k * p - 1;
        arma::vec sub_g = g.subvec(start_g, end_g);
        bnpmccr_opt4::PriorBlocks prior(blockPriorInv,idx_u.n_elem,opt4_mode);
        if (!subidx.empty()) {
          arma::uvec subidx_u(subidx.size());
          for (unsigned int t = 0; t < subidx.size(); ++t) subidx_u[t] = subidx[t];
          prior.append(bnpmccr_opt2::scaled_gram(cache,W,subidx_u,1.0 / sub_g[0]));
        }
        for (int q = 2; q <= p; ++q) {
          const int lower_bound = (q - 1) * (num_basis - 1);
          const int upper_bound = q * (num_basis - 1) - 1;
          std::vector<int> subidx_q;
          for (auto v : new_idx) if (v >= lower_bound && v <= upper_bound) subidx_q.push_back(v);
          if (!subidx_q.empty()) {
            arma::uvec subidx_q_u(subidx_q.size());
            for (unsigned int t = 0; t < subidx_q.size(); ++t) subidx_q_u[t] = subidx_q[t];
    
            arma::mat block = bnpmccr_opt2::scaled_gram(cache,W,subidx_q_u,1.0 / sub_g[q - 1]);
            prior.append(block);
          }
        }
        return prior.finish();
      };
      if(!bnpmccr_speed5::same_bits(bdiagmat,reference_prior()))
        Rcpp::stop("SPEED5 candidate prior assembly differs from the original expression.");
    }
    return bdiagmat;
  };
  auto compute_optimized = [&](const std::vector<int>& indices) -> MarginalScore {
    arma::uvec idx_u(indices.size());
    for(arma::uword j=0;j<idx_u.n_elem;++j)idx_u[j]=indices[j];
    arma::mat bdiagmat=assemble_optimized_prior(indices);
    if (!have_working_term) {
      const bool isGaussian = (as<std::string>(responseType[k - 1]) == "Gaussian");
      if (isGaussian) {
        double d_k = d[k - 1];
        sigma_scale = 1.0 / (d_k * d_k);
        term = (1.0 / d_k) * zeta + sigma_scale * (Rh % Y.col(k - 1));
      } else {
        sigma_scale = 1.0;
        term = zeta + (Rh % ZTilde.col(k - 1));
      }
      have_working_term=true;
    }

    if(full_rhs.n_elem==0) {
      bnpmccr_timing::Scope timer("knot_rhs");full_rhs=totalW.t()*term;
    }
    arma::vec mu=full_rhs.elem(idx_u);
    // Screen with the original small selected system BEFORE paying for the
    // full compact transform. The OPT10 condition threshold is unchanged.
    // Most dense/ill-conditioned spline candidates therefore incur no new
    // full-Gram construction at all; this first reference score is also used.
    if(spline && !spline_screened) {
      bnpmccr_timing::Scope screening("opt11_spline_preflight");spline_screened=true;
      if(!reference_weighted_gram)reference_weighted_gram.reset(new bnpmccr_opt3a::SweepWeightedGram(totalW,Rh,sigma_scale,opt3a_mode,bnpmccr_opt10::OFF));
      const arma::mat exact=reference_weighted_gram->precision_from_indices(idx_u,bdiagmat);
      auto first=std::make_shared<bnpmccr_opt6::KnotScore>(sufficient_system.score(idx_u,exact,bdiagmat,mu,nullptr));
      const double rc=arma::rcond(arma::trimatu(first->posterior));
      if(!std::isfinite(rc)||rc<5e-5) {
        opt10_reference_only=true;spline_disabled=true;
        bnpmccr_timing::count("opt11_spline_preflight_reference_sweeps");
      } else bnpmccr_timing::count("opt11_spline_preflight_eligible_sweeps");
      return MarginalScore{CholStats{first->logdet,first->quad},first->logdet_prior,first, handoff ? std::make_shared<arma::mat>(std::move(bdiagmat)) : nullptr};
    }
    arma::mat Sigma;
    {
      bnpmccr_timing::Scope timer("knot_weighted_gram");
      if(opt10_reference_only) {
        if(!reference_weighted_gram) reference_weighted_gram.reset(new bnpmccr_opt3a::SweepWeightedGram(totalW,Rh,sigma_scale,opt3a_mode,bnpmccr_opt10::OFF));
        Sigma=reference_weighted_gram->precision_from_indices(idx_u,bdiagmat);
      } else if(spline && !spline_disabled) {
        if(spline_gram.n_elem==0) {
          bnpmccr_timing::Scope prepare("opt11_spline_sufficient_statistics");
          spline_gram=spline->gram(Rh,sigma_scale);
          bnpmccr_timing::count("opt11_spline_sweeps");
        }
        Sigma=spline_gram.submat(idx_u,idx_u)+bdiagmat;
        bnpmccr_timing::count("opt11_spline_candidates");
      } else {
        if(!weighted_gram) weighted_gram.reset(new bnpmccr_opt3a::SweepWeightedGram(totalW,Rh,sigma_scale,opt3a_mode,opt10_gram_mode));
        Sigma=weighted_gram->precision_from_indices(idx_u,bdiagmat);
      }
    }
    const bnpmccr_opt6::KnotScore* old=(have_score && saved_score.factors)?saved_score.factors.get():nullptr;
    auto value=std::make_shared<bnpmccr_opt6::KnotScore>(sufficient_system.score(idx_u,Sigma,bdiagmat,mu,old));
    if(approximate_gram && !opt10_reference_only && opt3a_mode==bnpmccr_opt3a::FAST) {
      bnpmccr_timing::Scope conditioning("opt10_gram_condition_guard");
      const double rc=arma::rcond(arma::trimatu(value->posterior));
      if(!std::isfinite(rc) || rc<5e-5) {
        // Very ill-conditioned spline systems can amplify tiny dot-product
        // roundoff. Keep the old ordered-pair arithmetic for this AND the
        // remaining candidates of this sweep; no ridge or threshold relaxation.
        opt10_reference_only=true;weighted_gram.reset();spline_disabled=true;spline_gram.reset();
        bnpmccr_timing::count("opt10_gram_condition_fallback_sweeps");
        if(spline)bnpmccr_timing::count("opt11_spline_condition_fallback_sweeps");
        if(!reference_weighted_gram) reference_weighted_gram.reset(new bnpmccr_opt3a::SweepWeightedGram(totalW,Rh,sigma_scale,opt3a_mode,bnpmccr_opt10::OFF));
        const arma::mat exact=reference_weighted_gram->precision_from_indices(idx_u,bdiagmat);
        value=std::make_shared<bnpmccr_opt6::KnotScore>(sufficient_system.score(idx_u,exact,bdiagmat,mu,nullptr));
      } else if(opt10_gram_mode==bnpmccr_opt10::VERIFY || opt11_gram_mode==bnpmccr_opt11::VERIFY) {
        if(!reference_weighted_gram) reference_weighted_gram.reset(new bnpmccr_opt3a::SweepWeightedGram(totalW,Rh,sigma_scale,opt3a_mode,bnpmccr_opt10::OFF));
        const arma::mat exact=reference_weighted_gram->precision_from_indices(idx_u,bdiagmat);
        bnpmccr_opt6::SelectedKnotSystem checker;
        const auto ref=checker.score(idx_u,exact,bdiagmat,mu,nullptr);
        const double a=-.5*value->logdet+.5*value->quad+.5*value->logdet_prior;
        const double b=-.5*ref.logdet+.5*ref.quad+.5*ref.logdet_prior;
        if(!bnpmccr_opt6::close_scalar(a,b) || !bnpmccr_opt6::close_scalar(value->logdet,ref.logdet) ||
           !bnpmccr_opt6::close_scalar(value->quad,ref.quad))
          Rcpp::stop("OPT10 marginal-score verification failed; no knot draw used the failed score.");
        bnpmccr_timing::count("opt10_marginal_scores_verified");
        if(spline)bnpmccr_timing::count("opt11_spline_scores_verified");
        auto& st=bnpmccr_timing::state();
        if(st.enabled && st.running) st.counters["opt10_marginal_max_abs_error"]=std::max(st.counters["opt10_marginal_max_abs_error"],std::abs(a-b));
      }
    }
    return MarginalScore{CholStats{value->logdet,value->quad},value->logdet_prior,value, handoff ? std::make_shared<arma::mat>(std::move(bdiagmat)) : nullptr};
  };
  auto get_score = [&](const std::vector<int>& indices) -> MarginalScore {
    if (have_score && indices == saved_idx) return saved_score;
    if(!sufficient) return compute_score(indices);
    MarginalScore answer;
    try {answer=compute_optimized(indices);}
    catch(const std::runtime_error&) {
      if(opt11_gram_mode==bnpmccr_opt11::VERIFY || opt10_gram_mode==bnpmccr_opt10::VERIFY || opt6_mode==bnpmccr_opt6::VERIFY || (cache && cache->prior_mode==bnpmccr_opt8::VERIFY)) throw;
      if(approximate_gram) {
        opt10_reference_only=true;weighted_gram.reset();spline_disabled=true;spline_gram.reset();
        if(spline)bnpmccr_timing::count("opt11_spline_exception_fallback_sweeps");
        bnpmccr_timing::count("opt10_gram_exception_fallback_sweeps");
      }
      bnpmccr_timing::count("knot_legacy_fallbacks");return compute_score(indices);
    }
    if(opt6_mode==bnpmccr_opt6::VERIFY || (cache && cache->prior_mode==bnpmccr_opt8::VERIFY)) {
      bnpmccr_timing::Scope timer("knot_score_verification");
      const MarginalScore ref=compute_score(indices);
      const double a=-.5*answer.chol.logdet+.5*answer.chol.quad+.5*answer.logdet_prior;
      const double b=-.5*ref.chol.logdet+.5*ref.chol.quad+.5*ref.logdet_prior;
      if(!bnpmccr_opt6::close_scalar(answer.chol.logdet,ref.chol.logdet) ||
         !bnpmccr_opt6::close_scalar(answer.chol.quad,ref.chol.quad) ||
         !bnpmccr_opt6::close_scalar(answer.logdet_prior,ref.logdet_prior) ||
         !bnpmccr_opt6::close_scalar(a,b))
        Rcpp::stop("OPT6 VERIFY marginal score mismatch. Set bnpmccr.opt6.mode='off'; do not use an aborted fit.");
      ++sufficient_system.counts.checked;
    }
    return answer;
  };

  // cols
  for (int j = p; j < totalW_cols; j++) {
    if (std::find(alwaysIncluded.begin(), alwaysIncluded.end(), j) != alwaysIncluded.end())
      continue;

    // --- PART 1: idx, idx0  ---
    std::vector<int> idx1;
    for (int i = start; i <= start + j - 1; i++) {
      if (Gammacurr[i] > 0) idx1.push_back(i - start);
    }

    std::vector<int> idx, idx0;
    if (j == totalW_cols - 1) {
      idx = idx1; idx.push_back(j);
      idx0 = idx1;
    } else {
      std::vector<int> idx2;
      for (int i = start + j + 1; i <= end; i++) {
        if (Gammacurr[i] > 0) idx2.push_back(i - start);
      }
      idx  = idx1; idx.push_back(j); idx.insert(idx.end(), idx2.begin(), idx2.end());
      idx0 = idx1; idx0.insert(idx0.end(), idx2.begin(), idx2.end());
    }

    // --- PART 2: optional-knot prior odds ---
    // j is a column of totalW; each varying block starts with a mandatory
    // linear basis. Count ONLY the other optional knots in this block.
    const int stride = num_basis - 1;
    const int L_optional = num_basis - 2;
    const int block = (j - p) / stride;
    const int block_begin = p + block * stride;
    int r_optional = 0;
    for (int col = block_begin + 1; col < block_begin + stride; ++col) {
      if (col != j) r_optional += Gammacurr[start + col];
    }
    const double log_prior_odds = bnpmccr_knot::log_inclusion_odds(
      omegaM, L_optional, r_optional);

    // OPT1: retain ONLY the selected Gaussian score within this one knot
    // sweep. g, Rh, zeta, Y/ZTilde and the design are fixed during this call.
    // Prior odds are NOT cached: they depend on the block and candidate knot.
    const MarginalScore score1 = get_score(idx);
    const MarginalScore score0 = get_score(idx0);
    const CholStats s1 = score1.chol;
    const CholStats s0 = score0.chol;
    const double logdet_bdiag1 = score1.logdet_prior;
    const double logdet_bdiag0 = score0.logdet_prior;

    double logSr1 = -0.5 * s1.logdet + 0.5 * s1.quad + 0.5 * logdet_bdiag1 + log_prior_odds;
    double logSr0 = -0.5 * s0.logdet + 0.5 * s0.quad + 0.5 * logdet_bdiag0;

    if (!std::isfinite(logSr0) || !std::isfinite(logSr1))
      Rcpp::stop("Nonfinite marginal collapsed knot score.");
    double prob_gamma = bnpmccr_knot::logistic(logSr1 - logSr0);
    int gamma_sample = (R::runif(0.0, 1.0) < prob_gamma) ? 1 : 0;

    // update
    Gammacurr[start + j] = gamma_sample;
    saved_idx = gamma_sample ? idx : idx0;
    saved_score = gamma_sample ? score1 : score0;
    have_score = true;
  }


  // Added relocation scores use the original sorted-column Cholesky order.
  // Reuse exact ordered-pair Gram/RHS and prior caches, but do not inherit a
  // rank-updated/permuted factor or compact-spline Gram from the Gibbs sweep:
  // low-rank categorical models can amplify tiny roundoff in those factors.
  auto swap_score = [&](const std::vector<int>& indices) -> MarginalScore {
    arma::uvec idx_u(indices.size());
    for(arma::uword j=0;j<idx_u.n_elem;++j)idx_u[j]=indices[j];
    arma::mat raw=assemble_optimized_prior(indices);
    if(full_rhs.n_elem==0) full_rhs=totalW.t()*term;
    const arma::vec mu=full_rhs.elem(idx_u);
    if(!reference_weighted_gram)
      reference_weighted_gram.reset(new bnpmccr_opt3a::SweepWeightedGram(
        totalW,Rh,sigma_scale,opt3a_mode,bnpmccr_opt10::OFF));
    const arma::mat precision=reference_weighted_gram->precision_from_indices(idx_u,raw);
    const arma::mat symmetric=.5*(raw+raw.t());
    const double lp=arma::log_det_sympd(symmetric);
    const CholStats cs=chol_stats(precision,mu);
    return MarginalScore{cs,lp,nullptr,std::make_shared<arma::mat>(std::move(raw))};
  };

  // Fit-owned, single-knot relocation. Keep the original collapsed Gibbs
  // sweep (which still changes knot counts), reuse its current score and
  // weighted systems, and only then draw coefficients in the fused consumer.
  if(handoff && handoff->swaps && handoff->swaps->enabled(k-1)) {
    auto& ss=*handoff->swaps;
    if(as<std::string>(responseType[k-1])=="Gaussian" &&
       (bnpmccr_gswap::state().steps>0 || bnpmccr_gblock::state().every>0))
      Rcpp::stop("Disable experimental Gaussian controls before using marginal_swap_steps.");
    const int L=num_basis-2;
    bool swap_current_ready=false;
    const auto logscore=[](const MarginalScore& a) {
      return -.5*a.chol.logdet+.5*a.chol.quad+.5*a.logdet_prior;
    };
    for(int q=0;q<p;++q) {
      bnpmccr_swap::Timer timer(ss,k-1,q);
      const int begin=p+q*(num_basis-1)+1;
      std::vector<int> active,inactive;
      active.reserve(L); inactive.reserve(L);
      for(int j=0;j<L;++j)
        (Gammacurr[start+begin+j]?active:inactive).push_back(begin+j);
      for(int step=0;step<ss.steps[k-1];++step) {
        if(active.empty() || inactive.empty()) {
          ss.add(k-1,q,handoff->iteration,false,false); continue;
        }
        if(!have_score) Rcpp::stop("Missing collapsed score for marginal swap.");
        if(!swap_current_ready) {saved_score=swap_score(saved_idx);swap_current_ready=true;}
        const int ai=int(R::runif(0,1)*active.size());
        const int bi=int(R::runif(0,1)*inactive.size());
        const int a=active[ai], b=inactive[bi];
        std::vector<int> idx=saved_idx;
        idx.erase(std::lower_bound(idx.begin(),idx.end(),a));
        idx.insert(std::lower_bound(idx.begin(),idx.end(),b),b);
        const MarginalScore proposed=swap_score(idx);
        const double ratio=logscore(proposed)-logscore(saved_score);
        if(!std::isfinite(ratio)) Rcpp::stop("Nonfinite collapsed swap ratio.");
        // q(new|old)=1/[K(L-K)]=q(old|new). The knot count/subset prior
        // cancels; the coefficient prior determinant remains in logscore.
        double error=0;
        if(ss.verify) {
          const MarginalScore ref_new=compute_score(idx), ref_old=compute_score(saved_idx);
          const double reference=logscore(ref_new)-logscore(ref_old);
          error=std::abs(ratio-reference);
          // A log ratio subtracts two large scores. Verify the underlying
          // scores at the existing backend tolerance, and also bound the
          // resulting acceptance-probability error; relative error of a
          // near-zero difference is not an appropriate numerical test.
          const auto close=[](const MarginalScore& a,const MarginalScore& b) {
            return bnpmccr_opt6::close_scalar(a.chol.logdet,b.chol.logdet) &&
              bnpmccr_opt6::close_scalar(a.chol.quad,b.chol.quad) &&
              bnpmccr_opt6::close_scalar(a.logdet_prior,b.logdet_prior);
          };
          const double probability_error=std::abs(std::exp(std::min(0.0,ratio))-
                                                   std::exp(std::min(0.0,reference)));
          if(!std::isfinite(reference) || !close(proposed,ref_new) ||
             !close(saved_score,ref_old) || probability_error>1e-6)
            Rcpp::stop("Native collapsed swap score mismatch: iteration=%d margin=%d block=%d ratio=%.17g reference=%.17g error=%.17g.",
                       handoff->iteration,k,q+1,ratio,reference,error);
        }
        const bool accept=std::log(R::runif(0,1))<std::min(0.0,ratio);
        if(accept) {
          Gammacurr[start+a]=0; Gammacurr[start+b]=1;
          active[ai]=b; inactive[bi]=a;
          saved_idx=std::move(idx); saved_score=proposed;
        }
        ss.add(k-1,q,handoff->iteration,true,accept,ss.verify,error);
      }
    }
  }

  // Fixed-probability random scan between two invariant Gaussian knot kernels.
  // No state-dependent choice or adaptation. One selector per scheduled block;
  // the selected kernel keeps its original complete-path MH correction.
  std::vector<int> gaussian_extra_choice;
  if(handoff && handoff->swaps && handoff->swaps->gaussian_mixture.enabled &&
     as<std::string>(responseType[k-1])=="Gaussian") {
    auto& ss=*handoff->swaps;
    gaussian_extra_choice.assign(p,0);
    auto uniform=[](){return R::runif(0,1);};
    for(int q=0;q<p;++q) if(ss.gaussian_bridge.enabled(q,handoff->iteration))
      gaussian_extra_choice[q]=ss.gaussian_mixture.select(k-1,q,handoff->iteration,uniform);
  }

  // Auxiliary knot bridge. It starts and ends at the CURRENT count K;
  // the ordinary indicator Gibbs sweep above still freely changes K.
  // The temporary K+1 path and its reverse probabilities are MH corrected.
  // Coefficients are drawn only after committing the final knot state below.
  if(handoff && handoff->swaps && as<std::string>(responseType[k-1])=="Gaussian") {
    auto& bs=handoff->swaps->gaussian_bridge;
    if(bs.steps>0 && (bnpmccr_gswap::state().steps>0 || bnpmccr_gblock::state().every>0))
      Rcpp::stop("Disable old experimental Gaussian controls before enabling the bridge.");
    const int L=num_basis-2;
    const auto logscore=[](const MarginalScore& a) {
      return -.5*a.chol.logdet+.5*a.chol.quad+.5*a.logdet_prior;
    };
    for(int q=0;q<p;++q) if(bs.enabled(q,handoff->iteration) &&
        (gaussian_extra_choice.empty() || gaussian_extra_choice[q]==1)) {
      const int begin=p+q*(num_basis-1)+1;
      std::vector<int> pool(L);std::iota(pool.begin(),pool.end(),begin);
      for(int step=0;step<bs.steps;++step) {
        const auto t0=std::chrono::steady_clock::now();
        std::vector<int> current,base;
        for(int v:saved_idx) {
          if(v>=begin && v<begin+L)current.push_back(v);else base.push_back(v);
        }
        const int K=current.size();
        std::map<std::vector<int>,MarginalScore> cache;
        int evaluated=0;double max_error=0;
        auto full=[&](const std::vector<int>& g) {
          std::vector<int> ix=base;ix.insert(ix.end(),g.begin(),g.end());std::sort(ix.begin(),ix.end());return ix;
        };
        auto value=[&](const std::vector<int>& g)->double {
          auto found=cache.find(g);
          if(found==cache.end()) {
            const auto ix=full(g);const auto sc=swap_score(ix);++evaluated;
            if(bs.verify) {
              const auto ref=compute_score(ix);const double err=std::abs(logscore(sc)-logscore(ref));
              max_error=std::max(max_error,err);
              if(!std::isfinite(err) || err>5e-4)
                Rcpp::stop("Gaussian bridge score verification failed: iteration=%d block=%d error=%.17g",
                  handoff->iteration,q+1,err);
            }
            found=cache.emplace(g,sc).first;
          }
          return logscore(found->second)+bnpmccr_knot::log_mass(omegaM,L,g.size());
        };
        auto uniform=[](){return R::runif(0,1);};
        const auto move=bnpmccr_bridge::propose(current,pool,bs.inner,value,uniform);
        const auto chosen=move.accepted?move.proposed:current;
        if(move.accepted) {
          for(int v:pool)Gammacurr[start+v]=0;
          for(int v:chosen)Gammacurr[start+v]=1;
          saved_idx=full(chosen);saved_score=cache.at(chosen);have_score=true;
        }
        auto mask=[&](const std::vector<int>& g) {
          std::string s(L,'0');for(int v:g)s[v-begin]='1';return s;
        };
        const double sec=std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count();
        bs.add(k-1,q,handoff->iteration,K,move,evaluated,sec,max_error,
          bs.record?mask(current):"",bs.record?mask(move.proposed):"",bs.record?mask(chosen):"");
      }
    }
  }

  // Tempered knot transition: only the selected Gaussian predictor knot
  // block moves. The coefficients are integrated throughout the palindromic
  // temperature path and drawn by the original conditional step afterward.
  // The final knot count is unrestricted and other response updates are unchanged.
  if(handoff && handoff->swaps && as<std::string>(responseType[k-1])=="Gaussian") {
    auto& bs=handoff->swaps->gaussian_tempered;
    if(bs.steps>0 && (bnpmccr_gswap::state().steps>0 || bnpmccr_gblock::state().every>0))
      Rcpp::stop("Disable old experimental Gaussian controls before enabling tempered moves.");
    const int L=num_basis-2;
    const auto logscore=[](const MarginalScore& a) {
      return -.5*a.chol.logdet+.5*a.chol.quad+.5*a.logdet_prior;
    };
    for(int q=0;q<p;++q) if(bs.enabled(q,handoff->iteration) &&
        (gaussian_extra_choice.empty() || gaussian_extra_choice[q]==2)) {
      const int begin=p+q*(num_basis-1)+1;
      std::vector<int> pool(L);std::iota(pool.begin(),pool.end(),begin);
      for(int step=0;step<bs.steps;++step) {
        const auto t0=std::chrono::steady_clock::now();
        std::vector<int> current,base;
        for(int v:saved_idx) {
          if(v>=begin && v<begin+L)current.push_back(v);else base.push_back(v);
        }
        const int K=current.size();
        std::map<std::vector<int>,MarginalScore> cache;
        int evaluated=0;double max_error=0;
        auto full=[&](const std::vector<int>& g) {
          std::vector<int> ix=base;ix.insert(ix.end(),g.begin(),g.end());std::sort(ix.begin(),ix.end());return ix;
        };
        auto value=[&](const std::vector<int>& g)->double {
          auto found=cache.find(g);
          if(found==cache.end()) {
            const auto ix=full(g);const auto sc=swap_score(ix);++evaluated;
            if(bs.verify) {
              const auto ref=compute_score(ix);const double err=std::abs(logscore(sc)-logscore(ref));
              max_error=std::max(max_error,err);
              if(!std::isfinite(err) || err>5e-4)
                Rcpp::stop("Gaussian tempered score verification failed: iteration=%d block=%d error=%.17g",
                  handoff->iteration,q+1,err);
            }
            found=cache.emplace(g,sc).first;
          }
          return logscore(found->second)+bnpmccr_knot::log_mass(omegaM,L,g.size());
        };
        auto uniform=[](){return R::runif(0,1);};
        const auto move=bnpmccr_tempered::propose(current,pool,bs.temperatures,bs.inner,value,uniform);
        const auto chosen=move.accepted?move.proposed:current;
        if(move.accepted) {
          for(int v:pool)Gammacurr[start+v]=0;
          for(int v:chosen)Gammacurr[start+v]=1;
          saved_idx=full(chosen);saved_score=cache.at(chosen);have_score=true;
        }
        auto mask=[&](const std::vector<int>& g) {
          std::string s(L,'0');for(int v:g)s[v-begin]='1';return s;
        };
        const double sec=std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count();
        bs.add(k-1,q,handoff->iteration,K,move,evaluated,sec,max_error,
          bs.record?mask(current):"",bs.record?mask(move.proposed):"",bs.record?mask(chosen):"");
      }
    }
  }

  // Keep the original collapsed single-indicator sweep above. These extra
  // kernels run before the Gaussian coefficient draw and its final handoff.
  auto& gs=bnpmccr_gswap::state();
  if(gs.steps>0 && as<std::string>(responseType[k-1])=="Gaussian") {
    bnpmccr_timing::Scope swap_timer("gaussian_collapsed_swaps");
    const int iteration=++gs.iterations[k];
    const int L=num_basis-2;
    const auto log_score=[](const MarginalScore& a) {
      return -.5*a.chol.logdet+.5*a.chol.quad+.5*a.logdet_prior;
    };
    for(int block=0;block<p;++block) {
      const int begin=p+block*(num_basis-1)+1;
      for(int step=1;step<=gs.steps;++step) {
        Rcpp::checkUserInterrupt();
        const int r=gs.two_prob==0?1:(gs.two_prob==1?2:(R::runif(0,1)<gs.two_prob?2:1));
        auto& count=gs.counts[std::make_tuple(k,block+1,r)];++count.scheduled;
        std::vector<int> active,inactive;
        for(int j=0;j<L;++j) (Gammacurr[start+begin+j]?active:inactive).push_back(begin+j);
        const int K=active.size();
        bnpmccr_gswap::Row row;row.iteration=iteration;row.margin=k;row.block=block+1;
        row.step=step;row.r=r;row.K=K;
        if(gs.record)row.before=bnpmccr_gswap::mask(Gammacurr,start,begin,L);
        if(K<r || L-K<r) {
          ++count.skipped;
          if(gs.record){row.proposal=row.after=row.before;gs.trace.push_back(row);}
          continue;
        }
        if(!have_score)Rcpp::stop("Gaussian swap requires the completed Gibbs score.");
        const auto removed=bnpmccr_gswap::subset(active,r);
        const auto added=bnpmccr_gswap::subset(inactive,r);
        std::vector<int> idx=saved_idx;
        for(int col:removed)idx.erase(std::find(idx.begin(),idx.end(),col));
        idx.insert(idx.end(),added.begin(),added.end());std::sort(idx.begin(),idx.end());
        const MarginalScore proposal_score=get_score(idx);
        const double delta=log_score(proposal_score)-log_score(saved_score);
        if(!std::isfinite(delta))Rcpp::stop("Nonfinite Gaussian collapsed swap ratio.");
        // Uniform unordered r-subsets: q = w_r/[choose(K,r)*choose(L-K,r)].
        // Both counts and the mixture weight are unchanged by the reverse move.
        // The count/subset prior cancels at fixed K; coefficient prior factors
        // are already included in log_score and must NOT be dropped.
        row.proposed=true;row.score_ratio=delta;row.prior_ratio=0;row.q_ratio=0;
        row.log_alpha=std::min(0.0,delta);++count.proposed;
        if(gs.verify) {
          const double ref=log_score(compute_score(idx))-log_score(compute_score(saved_idx));
          const double err=std::abs(delta-ref);
          if(!std::isfinite(ref) || err>1e-7*(1+std::abs(ref)))
            Rcpp::stop("Gaussian swap collapsed-score verification failed.");
          ++count.verified;count.max_error=std::max(count.max_error,err);
        }
        if(gs.record) {
          row.proposal=row.before;
          for(int col:removed)row.proposal[col-begin]='0';
          for(int col:added)row.proposal[col-begin]='1';
        }
        if(std::log(R::runif(0,1))<row.log_alpha) {
          for(int col:removed)Gammacurr[start+col]=0;
          for(int col:added)Gammacurr[start+col]=1;
          saved_idx=idx;saved_score=proposal_score;++count.accepted;row.accepted=true;
        }
        if(gs.record){row.after=row.accepted?row.proposal:row.before;gs.trace.push_back(row);}
      }
    }
  }

  // Auxiliary retained-subset Gibbs kernel, after collapsed indicator updates
  // and BEFORE drawing coefficients conditional on the final selected model.
  auto& gb=bnpmccr_gblock::state();
  if(gb.every>0 && as<std::string>(responseType[k-1])=="Gaussian") {
    const int iteration=++gb.iterations[k];
    if(gb.predictor_block>p)Rcpp::stop("Gaussian predictor_block exceeds the number of predictors.");
    if(iteration%gb.every==0) {
      bnpmccr_timing::Scope block_timer("gaussian_collapsed_aux_block");
      const int L=num_basis-2;
      const auto ls=[](const MarginalScore& a){return -.5*a.chol.logdet+.5*a.chol.quad+.5*a.logdet_prior;};
      if(L>0) for(int block=0;block<p;++block) {
        if(gb.predictor_block>0 && block+1!=gb.predictor_block)continue;
        const auto started=std::chrono::steady_clock::now();
        const int begin=p+block*(num_basis-1)+1;
        std::vector<int> active;
        for(int j=0;j<L;++j)if(Gammacurr[start+begin+j])active.push_back(begin+j);
        const int K=active.size(),r=std::min(K,gb.max_knots);
        // Given K, sample R uniformly among the (K-r)-subsets of active knots.
        // pi(S,R|K,rest) is proportional to pi(S|K,rest)*1{R subset S}/choose(K,r).
        // Resample S over EVERY size-K superset of R. Therefore both updates
        // are Gibbs updates for this augmented target: no MH correction needed.
        const auto kept=bnpmccr_gswap::subset(active,K-r);
        std::vector<int> base=saved_idx,pool;
        for(int col:active)if(std::find(kept.begin(),kept.end(),col)==kept.end())
          base.erase(std::find(base.begin(),base.end(),col));
        for(int j=0;j<L;++j)if(std::find(kept.begin(),kept.end(),begin+j)==kept.end())pool.push_back(begin+j);
        if(bnpmccr_knot::log_choose(pool.size(),r)>std::log(100000.0)+1e-10)
          Rcpp::stop("Gaussian block enumeration exceeds 100000 models; reduce max_knots.");
        const auto combos=bnpmccr_gblock::combinations(pool,r);
        const int N=combos.size();std::vector<double> scores(N),weights(N);
        bnpmccr_gblock::Row row;row.iteration=iteration;row.margin=k;row.block=block+1;
        row.K=K;row.r=r;row.candidates=N;row.before=bnpmccr_gswap::mask(Gammacurr,start,begin,L);
        row.retained=std::string(L,'0');for(int col:kept)row.retained[col-begin]='1';
        const double before_score=ls(saved_score);
        const double reference_before=gb.verify?ls(compute_score(saved_idx)):0;
        auto verify_score=[&](const std::vector<int>& idx,double value){
          const double reference=ls(compute_score(idx))-reference_before;
          const double error=std::abs((value-before_score)-reference);
          if(!std::isfinite(reference) || error>1e-7*(1+std::abs(reference)))
            Rcpp::stop("Gaussian block collapsed-score verification failed.");
          ++row.verified;row.max_error=std::max(row.max_error,error);
        };
        int old_at=-1,mode_at=0;double largest=-std::numeric_limits<double>::infinity();
        for(int j=0;j<N;++j) {
          if(j%128==0)Rcpp::checkUserInterrupt();
          std::vector<int> idx=base;idx.insert(idx.end(),combos[j].begin(),combos[j].end());
          std::sort(idx.begin(),idx.end());scores[j]=ls(get_score(idx));
          if(!std::isfinite(scores[j]))Rcpp::stop("Nonfinite Gaussian block score.");
          if(idx==saved_idx)old_at=j;
          if(scores[j]>largest){largest=scores[j];mode_at=j;}
          // Reference-check all small enumerations and a regular sample of
          // large enumerations, plus the selected score below.
          if(gb.verify && (N<=16 || j%std::max(1,N/12)==0))verify_score(idx,scores[j]);
        }
        if(old_at<0)Rcpp::stop("Current model missing from Gaussian conditional enumeration.");
        long double total=0;
        for(int j=0;j<N;++j){weights[j]=std::exp(scores[j]-largest);total+=weights[j];}
        const long double threshold=R::runif(0,1)*total;long double cumulative=0;
        int selected=N-1;
        for(int j=0;j<N;++j){cumulative+=weights[j];if(threshold<cumulative){selected=j;break;}}
        const double lognorm=largest+std::log(double(total));
        row.logp_before=scores[old_at]-lognorm;row.logp_after=scores[selected]-lognorm;
        row.max_probability=1/double(total);row.delta=scores[selected]-before_score;
        for(int j=0;j<N;++j){const double prob=weights[j]/double(total);
          if(prob>0)row.entropy-=prob*(scores[j]-lognorm);
          int nnew=0;for(int col:combos[j])if(!Gammacurr[start+col])++nnew;
          row.expected_moved+=prob*nnew;}
        row.after=row.retained;row.mode=row.retained;
        for(int col:combos[selected])row.after[col-begin]='1';
        for(int col:combos[mode_at])row.mode[col-begin]='1';
        row.moved=0;for(int j=0;j<L;++j)if(row.before[j]=='0' && row.after[j]=='1')++row.moved;
        std::vector<int> idx=base;idx.insert(idx.end(),combos[selected].begin(),combos[selected].end());
        std::sort(idx.begin(),idx.end());const MarginalScore picked=get_score(idx);
        if(gb.verify)verify_score(idx,ls(picked));
        for(int j=0;j<L;++j)Gammacurr[start+begin+j]=(row.after[j]=='1');
        saved_idx=idx;saved_score=picked;have_score=true;
        row.seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-started).count();
        ++gb.updates;gb.changed+=(row.moved>0);gb.candidates+=N;gb.seconds+=row.seconds;
        gb.verified+=row.verified;gb.max_error=std::max(gb.max_error,row.max_error);
        if(gb.record)gb.trace.push_back(row);
      }
    }
  }

  if (handoff && have_score) {
    handoff->indices.set_size(saved_idx.size());
    for (arma::uword j=0;j<handoff->indices.n_elem;++j)
      handoff->indices[j]=saved_idx[j];
    handoff->prior=saved_score.raw_prior;
    // Only reuse elementwise weighted columns, never a differently reduced
    // Gram/RHS or a factor in the OPT6 internal permutation.
    bool copied=false;
    if (reference_weighted_gram)
      copied=reference_weighted_gram->copy_ready_weighted(handoff->indices,handoff->weighted);
    if (!copied && weighted_gram)
      weighted_gram->copy_ready_weighted(handoff->indices,handoff->weighted);
  }

  bnpmccr_timing::count("knot_candidates",sufficient_system.counts.candidates);
  bnpmccr_timing::count("knot_additions",sufficient_system.counts.additions);
  bnpmccr_timing::count("knot_deletions",sufficient_system.counts.deletions);
  bnpmccr_timing::count("knot_refactors",sufficient_system.counts.refactors);
  bnpmccr_timing::count("knot_guarded_refactors",sufficient_system.counts.guarded_refactors);
  return Gammacurr;
}


