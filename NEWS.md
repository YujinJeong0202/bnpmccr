# bnpmccr 0.2.7 — 2026-11-21

- Include the R 4.3 build fix for the bundled Mathlib adapter and the negative-binomial log-tail handling used in the six-response simulations.
- Reuse private Python objective workspaces while returning independent derivatives.
- Specialize finite float64 C-order row logsumexp for SciPy 1.17.0's existing
  maximum-separated algorithm; retain installed SciPy for all other cases.
- Remove native PSBP input copies, the DP-result R round trip and duplicate
  latent-matrix allocation; retain the public wrappers and RNG order.
- Reuse exact final-state normal tails in the following membership step.
- Batch independent Gamma tempered curvature likelihoods into one OpenMP region,
  retaining scalar fallback, row arithmetic, cache ordering and serial reductions.
- Keep all priors, proposal and optimizer settings, temperature ladders, transition
  frequencies, default threads and ESJD adaptation policy unchanged.
- Do not retain the trial selected-design or Gaussian prior-factor caches, which
  did not show an additional whole-fit timing benefit in the tested settings.

# bnpmccr 0.2.6 — 2026-11-21

- Reuse bit-identical alpha/eta normal tails within each native PSBP step;
  retain at most two states per stick with an 8 MiB cache budget.
- Reuse identical exterior likelihood terms within Python insertion proposals.
  Preserve the full BLAS product and key by its actual outside predictors and
  atoms; bound retention to two entries with 4 MiB of payload each.
- Keep all targets, proposals, optimizer settings, arithmetic grouping, RNG
  calls, Gaussian/Gamma temperature ladders and transition schedules.
- Add full-profile native tail-column hit/miss counters; oversized cache
  requests execute the existing uncached path.

# bnpmccr 0.2.5 — 2026-11-21

- Reuse identical finite Poisson terms within each paired Gamma score/density
  evaluation; keep thread-local state, warning fallback and reduction order.
- Lower the Gamma parallel threshold from 512 to 256 observations so n=500
  can use the requested threads. The default thread count remains two.
- Evaluate both normal log tails together in native collapsed PSBP weights
  and adjacent-stick transports, extending an existing paired Rmath helper.
- Optimize the original weight-order proposal with private work buffers,
  reused prior constants and pair probabilities. Skip unused derivatives in
  MH target evaluations and unused likelihood calculations during g refresh.
- Preserve targets, proposals, temperature ladders, move frequencies, optimizer
  tolerances, all RNG draws, and arithmetic grouping.

# bnpmccr 0.2.4 — 2026-11-21

- Parallelize Gamma normal scores and log densities across observations using
  the existing `threads` argument, with a 512-row threshold and serial fallback.
- Bundle an isolated R 4.5.0 Mathlib subset with thread-local error flags; workers
  never call R, allocate R memory, draw random numbers, or reduce likelihoods.
- Preserve temperature ladders, all transition schedules, arithmetic grouping,
  and serial reductions. Add runtime compatibility probes and optional per-row
  verification via `options(bnpmccr.gamma_parallel="verify")`.
- Add `fit$gamma_parallel` with backend eligibility and compatibility information.
- The combined distribution is GPL (>= 2) because it includes R Mathlib sources;
  original bnpmccr MIT terms are preserved in `LICENSE.original-MIT`.

# bnpmccr 0.2.3 — 2026-11-21

* Fuse native Gamma normal-score and density evaluation using the same Rmath
  calls and long-double scaling, with one exact y/eta/shape cache entry.
* Reuse original selected-basis BLAS Gram products for immutable prior designs
  within a fit; preserve all g scaling and arithmetic order.
* Limit the new Gram cache to 4096 entries / 8 MiB of matrix payload.
* Preserve the 0.2.2 MCMC controls, temperature ladders, proposals and RNG calls.
* Add full-profile counters for fused Gamma rows and prior Gram reuse.

# bnpmccr 0.2.2 — 2026-11-21

* Reuse Gamma upper-tail evaluations when the evaluated tail is safely below
  one half; retain the original tie rule and Rmath CDF/quantile functions.
* Evaluate native Gamma likelihoods without constructing intermediate R lists
  and vectors; reuse fixed precision rows and C++ buffers within a margin step.
* Cache byte-identical eta likelihoods and knot/temperature metric factors
  across tempered paths in the same margin step, with bounded retention.
* Add likelihood_cache_hits and metric_cache_hits diagnostics.
* Keep all 0.2.1 sampler defaults, temperatures, proposals and priors.
* Update the source installer and bundled runners to 0.2.2.

# bnpmccr 0.2.1 — 2026-11-21

* Enable the fixed 50:50 Gaussian bridge/tempered mixture for all predictor
  functions by default (`gaussian_bridge_blocks=NULL`,
  `gaussian_tempered_blocks=NULL`).
* Include exact Gamma knot/coefficient tempered transitions and enable them by
  default for every Gamma margin and predictor function.
* Use one additional path per function per iteration, with temperatures
  `c(1,1.5,2.5,4)` and three inner moves on each ascent/descent level.
* Preserve existing updates, priors, target posterior, and native kernels from
  the preceding validated Gaussian/Gamma experiment.
* Align the bundled batch runner and installer with version 0.2.1; retain
  Gamma tempered diagnostics in batch `posterior.rds` files.
* Update function documentation and installation instructions. Temperatures
  remain the previously used settings; no temperature optimization is claimed.

