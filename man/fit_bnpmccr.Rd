% Maintained alongside the native-only fit_bnpmccr interface.
\name{fit_bnpmccr}
\alias{fit_bnpmccr}
\title{Fit Bayesian nonparametric multivariate conditional copula regression}
\usage{
fit_bnpmccr(Y, covT, predX, responseType, niter, burnin, tau = 1, nTrial = NULL, negBinomParInit = NULL, 
    AlphaInit = NULL, mean_alpha = 1, std = TRUE, num_basis, initH = 10, num_basis2 = 10, tau2 = 10, 
    sdbeta1 = 0.1, initAlpha = 1e+10, gaussian_variance_prior_eps = 0.001, log_additional_param_prior_sd = 1000, 
    ordinal_threshold_prior_sd = 1000, adapt_ordinal_cutpoint_proposals = TRUE, ordinal_cutpoint_adapt_batch = 50L, 
    ordinal_cutpoint_adapt_delay = 300L, ordinal_cutpoint_proposal_sd_init = sqrt(0.1), ordinal_cutpoint_target_accept = 0.3, 
    ordinal_cutpoint_accept_tol = 0.05, ordinal_cutpoint_adapt_log_step = 0.05, ordinal_cutpoint_min_proposal_sd = 0.01, 
    ordinal_cutpoint_max_proposal_sd = 2, adapt_additional_params = TRUE, additional_param_adapt_batch = 50L, 
    additional_param_adapt_delay = 300L, gamma_additional_proposal_sd_init = 0.2, negbin_additional_proposal_sd_init = 0.05, 
    gamma_additional_target_accept = 0.35, negbin_additional_target_accept = 0.35, additional_param_accept_tol = 0.05, 
    additional_param_adapt_log_step = 0.1, additional_param_min_proposal_sd = 0.01, additional_param_max_proposal_sd = 2, 
    joint_esjd_control = list(), weight_block_control = list(), adapt_coefficient_proposals = FALSE, 
    coefficient_adapt_batch = 50L, coefficient_adapt_delay = 300L, coefficient_adapt_log_step = 0.05, 
    coefficient_proposal_var_min = 0, binomial_coefficient_proposal_var_min = NULL, coefficient_proposal_var_max = 10, 
    gamma_coefficient_proposal_var_init = 1.5, binomial_coefficient_proposal_var_init = 1.4, negbin_coefficient_proposal_var_init = 4, 
    gamma_coefficient_target_accept = 0.2, gamma_coefficient_accept_tol = c(0.02, 0.05), binomial_coefficient_target_accept = 0.07, 
    binomial_coefficient_accept_tol = c(0.03, 0.03), negbin_coefficient_target_accept = 0.04, negbin_coefficient_accept_tol = c(0.01, 
        0.03), negbin_coefficient_proposal_var_reset = NULL, omegaM = 0.1, omegaC = 0.1, verbose = interactive(), 
    progress_every = 100L, keep_burnin = TRUE, mh_updates = c(coefficient = 3L, knot = 3L), gamma_guided_swap = any(responseType == 
        "gamma") && num_basis >= 3L && (is.null(mh_updates) || .bnpmccr_mh_updates_steps(mh_updates)[["knot"]] > 
        0L), gamma_swap_steps = 0L, gamma_guided_steps = if (is.null(mh_updates)) 3L else .bnpmccr_mh_updates_steps(mh_updates)[["knot"]], 
    gaussian_dense_start = TRUE, threads = 2L, negbin_slope_guided = FALSE, negbin_slope_swap_steps = 0L, 
    marginal_swap_steps = 3L, marginal_swap_verify = FALSE, gaussian_bridge_steps = if (any(responseType == 
        "Gaussian") && num_basis >= 3L) 1L else 0L, gaussian_bridge_inner = 3L, gaussian_bridge_every = 1L, 
    gaussian_bridge_blocks = NULL, gaussian_bridge_verify = FALSE, gaussian_bridge_record = TRUE, gaussian_tempered_steps = if (any(responseType == 
        "Gaussian") && num_basis >= 3L) 1L else 0L, gaussian_tempered_every = 1L, gaussian_tempered_temperatures = c(1, 
        1.5, 2.5, 4), gaussian_tempered_inner = 3L, gaussian_tempered_blocks = NULL, gaussian_tempered_verify = FALSE, 
    gaussian_tempered_record = TRUE, gaussian_bridge_probability = if (gaussian_bridge_steps == 1L && 
        gaussian_tempered_steps == 1L) 0.5 else NULL, count_guided_steps = if (is.null(mh_updates)) 3L else .bnpmccr_mh_updates_steps(mh_updates)[["knot"]], 
    gamma_intercept_updates = FALSE, gamma_tempered_control = TRUE, binomial_coefficient_kernel = c("legacy", "mala"), binomial_mala_control = list(), 
    marginal_coefficient_kernel = c("legacy", "mala"), marginal_mala_control = list(), gaussian_latent_transport = FALSE) 
}
\arguments{
\item{marginal_mala_control}{Optional controls for the experimental nonconjugate MALA kernel; unused by the default release.}
\item{marginal_coefficient_kernel}{Initial nonconjugate proposal: legacy by default. Experimental mala is retained; disable ESJD before selecting it.}
\item{binomial_mala_control}{Optional controls for the experimental Binomial MALA kernel; unused by the default legacy+ESJD release.}
\item{binomial_coefficient_kernel}{Initial Binomial proposal: legacy by default. Experimental mala is retained for compatibility; disable ESJD before selecting it.}
\item{binomial_coefficient_proposal_var_min}{Optional separate lower clamp for the initial Binomial joint scale; NULL inherits the common lower bound (zero by default).}
\item{weight_block_control}{Default list() enables the nonadjacent mixture-weight insertion block. Fields: every=10L, start=101L, keep_probability=0.5, df=5, scale=1.2, maxiter=100L, python=NULL, timeout=3600. Iterations are scheduled when iteration >= start and divisible by every (first default attempt is 110). NULL or FALSE disables. The mask proposal mixes carrying masks and redrawing one stick mask in the moved interval, and jointly proposes the interval coefficients. The full MH correction includes the mixture mask mass and state-dependent pair selection. The residual component stays last. One persistent Python worker with NumPy/SciPy is used per fit.}
\item{joint_esjd_control}{Default list() enables warm-up-only ESJD-per-proposal-second selection for the original joint coefficient/knot proposal. Defaults: scales=2^(-3:3), start=ceiling(burnin/10), every=ceiling(burnin/100), update_every=ceiling(burnin/5), select=TRUE, cost_adjust=TRUE (schedule values are at least one). NULL disables. A positive warm-up is required. Probes preserve the production RNG state; timing-based scale selection can still vary across machines or runs. Tuning stops at burn-in. This does not retune the separate additional local MH or scalar proposals.}
\item{coefficient_proposal_var_min}{Lower bound for the legacy joint working scale. Default 0 removes the old lower clamp. Despite the historical var name, this is the working scale entering the data precision as its inverse square, not a scalar covariance for every coefficient.}
\item{gaussian_latent_transport}{Experimental exact-target joint proposal,
disabled by default. TRUE enables an additional Gaussian-intercept knot and
coefficient proposal coupled to all discrete latent scores by a triangular
truncated-normal quantile map. A named list accepts enabled, every, start,
local_probability, radius, max_swaps, coefficient_blocks, and verify.
Defaults are FALSE, 1L, 1L, 0.8, 1L, 1L, "intercept", and FALSE, respectively.
Exactly one Gaussian and at least one discrete response are required.
The slope and other marginal parameters are held fixed by this extra move;
the existing updates remain active. The optional "all" coefficient block also
proposes the Gaussian slope coefficients. Original birth/death updates still
select the knot count. The full Metropolis-Hastings and map-Jacobian correction
is always applied. verify only adds redundant numerical checks.
Diagnostics are returned in native_sampler$gaussian_latent_transport.}
\item{gamma_intercept_updates}{Compatibility argument, fixed FALSE in this release. Gamma-intercept-only extra guided and swap moves have been removed from the release settings.}
\item{gamma_tempered_control}{Exact-target tempered transitions for every Gamma margin, enabled by default in version 0.2.1.
FALSE or NULL disables the extra move and preserves the existing random-number stream.
TRUE or a named list enables it. List fields and defaults are steps=1L, every=1L,
temperatures=c(1,1.5,2.5,4), inner=3L, blocks=NULL, coefficient_scale=1,
verify=FALSE, and record=TRUE. NULL blocks selects all predictor functions,
including intercept block 1. Each selected block receives an up-and-down path
with a fixed equal-probability mixture of guided reversible-jump birth/death,
projection knot swaps, and symmetric fixed-knot coefficient Metropolis moves.
At temperature T the exact Gamma marginal-plus-copula conditional likelihood
is raised to power 1/T; the coefficient and knot priors are unchanged.
A final tempered-path Metropolis correction is always applied. Shape, shrinkage,
other functions, other responses, and copula parameters stay fixed within a path.
The guided proposal uses a local quadratic only to choose a proposal, never to
replace the target likelihood. Diagnostics, including outer acceptance, actual
knot changes, likelihood evaluations, and elapsed time, are returned in gamma_tempered.
Version 0.2.2 also reports likelihood_cache_hits and metric_cache_hits; evaluations
and metric_builds count computations remaining after exact reuse.
The existing Gamma updates remain active. Gaussian all-function mixing is also enabled
by default with gaussian_bridge_blocks=NULL and gaussian_tempered_blocks=NULL.}
\item{count_guided_steps}{Guided birth/death repeat count for Binomial and negative binomial. Defaults to the knot count in mh_updates (3). Positive values replace that count rather than adding another stage. Set mh_updates knot=0 to disable extra knot proposals. Zero in this low-level argument alone selects the legacy extra knot kernel.}
\item{negbin_coefficient_proposal_var_init}{Initial proposal variance for
negative-binomial coefficients; default 4.}
\item{negbin_coefficient_target_accept}{Target acceptance rate for adaptation
of negative-binomial coefficient proposals; default 0.04.}
\item{negbin_coefficient_accept_tol}{Lower and upper acceptance tolerances
for negative-binomial coefficient adaptation; default c(0.01, 0.03).}
\item{gaussian_dense_start}{Logical, default TRUE. All optional Gaussian knots
start active. FALSE uses Bernoulli(0.5); other margins retain Bernoulli(0.1).}
\item{threads}{Integer in 1:8, default 2. OpenMP thread count for numerical kernels, including Gamma scores and densities for vectors of at least 256 observations. Unsupported math runtimes use the original serial path.
The complete MCMC loop always uses the native backend.}
\item{marginal_swap_steps}{Extra single-knot swaps per predictor block per iteration for Gaussian, binary, ordinal, Binomial and negative binomial. Default 3 means three per intercept and three per slope. Use 0 to disable or a named vector to configure families; unlisted families get zero. For example \code{c(Gaussian=3L,binary=3L,ordinal=3L,binomial=0L,"negative binomial"=0L)}. Gamma is excluded. Knot count is preserved by this move. The Gaussian bridge/tempered mixture has its own controls.}
\item{marginal_swap_verify}{Logical, default FALSE. Diagnostic reference-score
and inverse-projection checks in native code; enable for validation, not timing.}
\item{gaussian_tempered_steps}{Additional Gaussian conditional tempered knot
transitions per scheduled iteration. Defaults to 1 when Gaussian responses and
optional knots are present, otherwise 0. The default fixed mixture acts on
all Gaussian predictor functions, including the intercept. Set both extra step counts to 0 to disable it.}
\item{gaussian_bridge_probability}{Defaults to 0.5 when both extra step counts equal 1, and NULL otherwise.
NULL disables mixing and retains separate bridge or tempered behavior. A fixed number in [0,1] enables a
state-independent mixture: select the bridge with this probability and the
tempered transition otherwise, once per scheduled Gaussian predictor block.
Both step counts must be exactly 1, and their every and blocks arguments must
match. For example, 0.5 selects each kernel half the time on average. The
probability is not adapted during sampling. Values 0 and 1 select a pure kernel
without an extra selector RNG draw. Each selected kernel retains its existing
Metropolis correction; the original posterior, prior, and other update steps
are unchanged. Selection counts and traces are returned in gaussian_mixture.}
\item{gaussian_tempered_every}{Execute the additional transition every this many
iterations. Default 1. Other response and copula update schedules are unchanged.}
\item{gaussian_tempered_temperatures}{Strictly increasing temperature ladder
starting at 1. It temporarily flattens the coefficient-integrated conditional
knot posterior including its prior. The complete path is MH corrected to retain
the original posterior; auxiliary hot states are not posterior draws.}
\item{gaussian_tempered_inner}{Number of reversible inner moves at each ascent
and descent level. Each move mixes indicator Gibbs and heat-bath relocation.}
\item{gaussian_tempered_blocks}{Gaussian predictor blocks to update. Default NULL
selects all predictor blocks, including the intercept. Use 1 for the intercept only.}
\item{gaussian_tempered_verify}{Check every additional Gaussian score against
the original direct calculation; diagnostic use only.}
\item{gaussian_tempered_record}{Save the small proposal trace, including count
changes, identity endpoints, and the two equivalent log acceptance expressions.}
\item{gaussian_bridge_steps}{Additional Gaussian auxiliary knot bridges per
scheduled predictor block. Defaults to 1 when Gaussian responses and optional
knots are present, otherwise 0. Zero disables; TRUE means 1. The original
knot-count updates remain active. Each additional proposal temporarily adds
one optional knot, relocates knots at that enlarged count, and returns to the
current count with a path-corrected Metropolis decision. No target knot count
or data-specific knot locations are specified. Integer in 0:20.}
\item{gaussian_bridge_inner}{Number of reversible random-scan heat-bath
relocations at the temporary enlarged count; default 3, integer in 1:100.}
\item{gaussian_bridge_every}{Schedule a bridge every this many MCMC iterations;
default 1. A positive integer, fixed throughout the fit.}
\item{gaussian_bridge_blocks}{Predictor blocks for Gaussian bridges, default NULL
(all functions, including intercept). Use 1 for the intercept only, or distinct block numbers; the first
slope is block 2. Other response families are unaffected.}
\item{gaussian_bridge_verify}{Diagnostic direct-score verification; default
FALSE. This adds substantial reference-computation cost.}
\item{gaussian_bridge_record}{Record the small bridge proposal trace; default
TRUE. Summary counters are retained even when FALSE.}
\item{negbin_slope_guided}{Legacy diagnostic switch for guided negative-binomial
first-slope birth/death proposals, default FALSE. Not enabled by marginal swaps.}
\item{negbin_slope_swap_steps}{Legacy first-slope-only negative-binomial swap
count, default zero. Cannot be combined with positive marginal_swap_steps for
the same response.}
\item{Y}{Response matrix with \code{n} rows and \code{m} columns.}

\item{covT}{Numeric covariate used for varying coefficients / PSBP weights.}

\item{predX}{Predictor matrix (without intercept).}

\item{responseType}{Character vector of length \code{ncol(Y)}.}

\item{niter}{Total number of MCMC iterations.}

\item{burnin}{Burn-in iterations.}

\item{tau}{Global prior scale for spline coefficients.}

\item{nTrial}{Binomial trial sizes, one entry per binomial margin.}

\item{negBinomParInit}{Initial size parameter(s) for negative-binomial margins.}

\item{AlphaInit}{Initial shape parameter(s) for gamma margins.}

\item{mean_alpha}{Mean used for PSBP intercept initialization.}

\item{std}{Logical; if \code{TRUE}, non-binary predictors and Gaussian responses
are standardized as in the original code.}

\item{num_basis}{Number of marginal basis terms per predictor block,
including the linear term.}

\item{initH}{Truncation level for the PSBP mixture.}

\item{num_basis2}{Number of basis terms for the PSBP weight functions.}

\item{tau2}{Prior scale for PSBP spline coefficients.}

\item{sdbeta1}{Proposal scale for PSBP spline coefficients.}

\item{initAlpha}{Prior variance for fixed effects.}

\item{gaussian_variance_prior_eps}{Small positive hyperparameter \verb{\\epsilon}
in the Gaussian marginal prior \verb{IG(\\epsilon, \\epsilon)}.}

\item{log_additional_param_prior_sd}{Prior standard deviation for the normal
prior on \verb{log(\\xi_k)} in gamma and negative-binomial marginals.}

\item{ordinal_threshold_prior_sd}{Prior standard deviation for the normal
prior on transformed ordinal threshold spacings.}

\item{adapt_ordinal_cutpoint_proposals}{Logical; if \code{TRUE}, adapt the
random-walk proposal standard deviation for ordinal cutpoint updates during
burn-in.}

\item{ordinal_cutpoint_adapt_batch}{Batch size used to compute observed
acceptance rates for ordinal cutpoint proposal adaptation.}

\item{ordinal_cutpoint_adapt_delay}{Number of initial iterations kept at the
initial ordinal cutpoint proposal scale before adaptation begins.}

\item{ordinal_cutpoint_proposal_sd_init}{Initial random-walk proposal
standard deviation for transformed ordinal cutpoint spacings.}

\item{ordinal_cutpoint_target_accept}{Target acceptance rate used when
adapting ordinal cutpoint proposals during burn-in.}

\item{ordinal_cutpoint_accept_tol}{Symmetric tolerance around the target
acceptance rate before ordinal cutpoint adaptation is triggered.}

\item{ordinal_cutpoint_adapt_log_step}{Log-scale multiplicative step size
used when adapting the ordinal cutpoint proposal standard deviation.}

\item{ordinal_cutpoint_min_proposal_sd, ordinal_cutpoint_max_proposal_sd}{Lower and upper bounds for the adaptive ordinal cutpoint proposal
standard deviation.}

\item{adapt_additional_params}{Logical; if \code{TRUE}, adapt the log-scale
random-walk proposal standard deviations for gamma and negative-binomial
additional parameters during burn-in. Binomial margins do not have a
model-specific additional parameter \verb{\\xi_k} in the paper, so no
additional-parameter proposal is used for them.}

\item{additional_param_adapt_batch}{Batch size used to compute observed
acceptance rates for additional-parameter proposal adaptation.}

\item{additional_param_adapt_delay}{Number of initial iterations kept at the
initial additional-parameter proposal scales before adaptation begins.}

\item{gamma_additional_proposal_sd_init}{Initial log-scale random-walk
proposal standard deviation for gamma shape parameters.}

\item{negbin_additional_proposal_sd_init}{Initial log-scale random-walk
proposal standard deviation for negative-binomial size parameters.
Binomial margins do not have a separate additional parameter in the
current model, so no analogous proposal adaptation is applied to them.}

\item{gamma_additional_target_accept}{Target acceptance rate used when
adapting gamma additional-parameter proposals during burn-in.}

\item{negbin_additional_target_accept}{Target acceptance rate used when
adapting negative-binomial additional-parameter proposals during burn-in.}

\item{additional_param_accept_tol}{Symmetric tolerance around the target
acceptance rate before proposal adaptation is triggered.}

\item{additional_param_adapt_log_step}{Log-scale multiplicative step size
used when adapting additional-parameter proposal standard deviations.}

\item{additional_param_min_proposal_sd, additional_param_max_proposal_sd}{Lower and upper bounds for the adaptive proposal standard deviations.}

\item{adapt_coefficient_proposals}{Legacy target-acceptance adaptation of the initial joint proposal, FALSE by default. Must be FALSE while joint_esjd_control is enabled.}

\item{coefficient_adapt_batch}{Batch size used to compute observed
acceptance rates for coefficient-proposal adaptation.}

\item{coefficient_adapt_delay}{Number of initial MCMC iterations kept at the
initial coefficient proposal variance before adaptation begins. If set to
\code{300}, adaptation starts after iteration 300 and is still stopped at
\code{burnin}.}

\item{coefficient_adapt_log_step}{Log-scale multiplicative step size used
when adapting the coefficient proposal variance parameter.}

\item{coefficient_proposal_var_max}{Upper bound for the legacy joint working scale (10 by default).}

\item{gamma_coefficient_proposal_var_init, binomial_coefficient_proposal_var_init}{Initial joint working scales used
in coefficient updates for gamma, binomial, and negative-binomial
marginals, respectively.}

\item{gamma_coefficient_target_accept, binomial_coefficient_target_accept}{Legacy target acceptance rates (unused with default ESJD) for the
burn-in-only coefficient-proposal adaptation by response family.}

\item{gamma_coefficient_accept_tol, binomial_coefficient_accept_tol}{Length-2 numeric vectors giving the lower
and upper tolerances around the target acceptance rate. For example,
\code{c(0.02, 0.05)} means adapt downward below \code{target - 0.02} and upward
above \code{target + 0.05}.}

\item{negbin_coefficient_proposal_var_reset}{Legacy reset of the negative-binomial joint working scale. NULL by default, so no fixed reset overrides ESJD selection.}

\item{omegaM, omegaC}{Knot-selection hyperparameters for the marginal and
copula components.}

\item{verbose}{Logical; print progress messages when \code{TRUE}.}

\item{progress_every}{Progress frequency.}

\item{keep_burnin}{Logical; if \code{FALSE}, only post-burn-in draws are returned.}

\item{mh_updates}{Independent extra proposal counts for Gamma, Binomial and negative binomial: \code{c(coefficient=3L,knot=3L)} by default. The execution order is initial joint MH once, extra knot birth/death (and optional non-Gamma swaps), then fixed-knot local coefficient MH. Either count may be zero independently; coefficient ranges 0:100 and knot ranges 0:20. FALSE disables both; NULL inherits low-level options. These counts are per response and iteration. A guided knot attempt selects one predictor block, not every block. Initial joint MH remains active when both extras are off.}

\item{gamma_guided_swap}{Use guided extra birth/death for Gamma. Defaults to TRUE when Gamma has optional knots and the knot count in mh_updates is positive; otherwise FALSE. Despite the legacy name, no Gamma swaps are added.}

\item{gamma_guided_steps}{Extra Gamma guided birth/death attempts. Defaults to the knot count in mh_updates (3). Each attempt selects one predictor block. Set mh_updates knot=0 to turn the extra knot stage off.}

\item{gamma_swap_steps}{Compatibility argument, fixed 0 in this release. No Gamma-only additional knot swaps.}

}
\value{
An object of class \code{"bnpmccr_fit"}, including joint_esjd and weight_block diagnostics, mh_updates and marginal_swaps counts, and posterior draws.
}
\description{
Fits mixed-response varying-coefficient copula regression using the native MCMC
engine. No off/fast execution switches are required or accepted. Initialization,
input validation and final result assembly remain in R. The prior and original kernels follow the validated all-native implementation.
Additional swaps change random-draw order when enabled. Setting marginal_swap_steps
to zero retains the previous path. Per-family and per-block acceptance counts,
including post-burn-in counts, are returned in marginal_swaps.
}
\details{
With \code{gaussian_dense_start = TRUE}, every Gaussian
optional spline indicator starts at one. Otherwise Gaussian optional indicators
start from Bernoulli(0.5). Gamma and other response families retain their
Bernoulli(0.1) initialization, as do PSBP optional indicators. Fixed effects
and mandatory linear terms start at one. These are initialization settings,
not the knot-selection prior or subsequent update probabilities. Normal knot
selection proceeds from the first MCMC sweep. The pre-MCMC indicators and
probabilities are saved in \code{initialization}.
}
