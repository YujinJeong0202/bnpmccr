
# bnpmccr

`bnpmccr` is an R package for **Bayesian nonparametric multivariate conditional copula regression with varying coefficients** for **mixed-type multivariate responses**.

The package jointly models:

1. **marginal distributions with varying coefficients**, using natural cubic spline basis expansions with adaptive knot selection, and
2. **covariate-dependent dependence structures**, using a Gaussian copula mixture with **probit stick-breaking process (PSBP)** weights.

This package implements the method described in the accompanying manuscript.

> Yujin Jeong and Seonghyun Jeong (2026). *Bayesian Nonparametric Modeling for Multivariate Conditional Copula Regression with Varying Coefficients*.

---

## Main idea

The main fitting function is `fit_bnpmccr()`.

The model is designed for settings in which both of the following may vary with an additional covariate `covT` (for example, age or time):

- the **marginal effects** of predictors on each response,
- the **dependence structure** among multiple responses.

In other words, `bnpmccr` is intended for multivariate mixed-outcome regression problems where a single global copula or a fixed linear marginal model is too restrictive.

---

## Supported response types

The `responseType` argument is a character vector with one entry per column of `Y`.
Current supported types are:

- `"binary"`
- `"ordinal"`
- `"negative binomial"`
- `"binomial"`
- `"Gaussian"`
- `"gamma"`

For example, a six-response model can be specified as:

```r
responseType <- c(
  "binary",
  "ordinal",
  "negative binomial",
  "binomial",
  "Gaussian",
  "gamma"
)
```

---

## Package layout

The repository is organized as follows:

```text
bnpmccr/
├── DESCRIPTION
├── NAMESPACE
├── README.md
├── bnpmccr.Rproj
├── .Rbuildignore
├── .gitignore
├── R/
├── src/
├── man/
├── inst/python/
├── data/
└── scripts/
```

Recommended roles for each component:

- `R/`: exported user-facing functions and R helper functions
- `src/`: Rcpp/C++ backend routines for MCMC updates
- `man/` contains the R help pages.
- `inst/python/` contains the Python worker for the mixture-weight update.
- `data/` and `scripts/` contain the data dictionary and analysis scripts for the earlier BRFSS 2023 application.
- `DESCRIPTION`: package metadata, dependencies, and license information
- `NAMESPACE`: exported functions and registered compiled routines
- `README.md`: package overview, installation instructions, and basic usage
- `bnpmccr.Rproj`: RStudio project file

---

## Installation

The package can be installed from GitHub using:

```r
install.packages("remotes")
remotes::install_github("YujinJeong0202/bnpmccr")
library(bnpmccr)
```

Installation from source requires Rcpp, RcppArmadillo and a C++14 toolchain.
On Windows, install the Rtools version corresponding to your R installation.
OpenMP is optional. The default mixture-weight update uses Python 3, NumPy
and SciPy. To install the Python dependencies, run this in a terminal.

```sh
python -m pip install "numpy>=1.24" "scipy>=1.10"
```

If your Python executable is outside the R session's search path, set
`BNPMCCR_PYTHON` to its full path before calling `fit_bnpmccr()`.

## Source for version 0.2.7

This release includes the R 4.3 compilation fix and the negative-binomial
log-tail update used in the six-response simulations. The native sampler is
in `src/`. The archived BRFSS scripts, `sessionInfo.txt`, and
`package_versions.csv` describe the earlier application.

---

## Main interface

```r
output <- fit_bnpmccr(
  Y,
  covT,
  predX,
  responseType,
  niter,
  burnin,
  ...
)
```

### Core inputs

- `Y`: `n x m` response matrix
- `covT`: numeric covariate used for varying coefficients and PSBP weights
- `predX`: predictor matrix **without** an intercept column
- `responseType`: response family for each column of `Y`
- `niter`: total number of MCMC iterations
- `burnin`: number of burn-in iterations
- `num_basis`: number of spline basis terms for the marginal model
- `num_basis2`: number of spline basis terms for the PSBP weight model
- `initH`: truncation level for the PSBP mixture

### Commonly used additional inputs

- `tau`, `tau2`: prior scale parameters
- `omegaM`, `omegaC`: knot-selection hyperparameters
- `nTrial`: number of trials for binomial margins
- `negBinomParInit`: initial value(s) for negative-binomial additional parameters
- `AlphaInit`: initial value(s) for gamma shape parameters
- `std`: whether to standardize non-binary predictors and Gaussian margins
- `verbose`: whether to print MCMC progress messages
- `progress_every`: progress reporting frequency

---

## Quick example

This example assumes that `Y`, `covT`, and `predX` contain your data and that the columns of `Y` have the response types listed below.

```r
responseType <- c(
  "binary",
  "ordinal",
  "negative binomial",
  "binomial",
  "Gaussian",
  "gamma"
)

output <- fit_bnpmccr(
  Y = Y,
  covT = covT,
  predX = cbind(predX),
  responseType = responseType,
  niter = 10000,
  burnin = 5000,
  tau = 1e5,
  nTrial = 10,
  negBinomParInit = 1,
  AlphaInit = 10,
  std = FALSE,
  num_basis = 42,
  initH = 10,
  num_basis2 = 22,
  tau2 = 1,
  sdbeta1 = sqrt(0.1),
  initAlpha = 1e20,
  omegaM = 0.2,
  omegaC = 0.3,
  mean_alpha = 1,
  verbose = TRUE,
  progress_every = 100
)
```

If `verbose = TRUE`, the function prints progress messages every `progress_every` iterations.

---

## Returned object

`fit_bnpmccr()` returns a list with class `"bnpmccr_fit"`.

Common components include:

- `output$B`: posterior draws of marginal regression coefficients
- `output$G`: posterior draws of marginal basis inclusion indicators
- `output$cutPoint`: posterior samples of ordinal cutpoints
- `output$gammaPar`: posterior samples of gamma additional parameters
- `output$negPar`: posterior samples of negative-binomial additional parameters
- `output$alpha_h`, `output$beta2`: posterior draws for PSBP weight functions
- `output$numPi`: saved mixture-weight or component-count information
- `output$R`, `output$Rmat`, `output$D`: copula dependence objects
- `output$d`: posterior draws related to Gaussian marginal scale parameters
- `output$var_z`: proposal variance state
- `output$acceptratio`: family-specific acceptance summary

---

## Plotting workflow

The toy example for this package typically produces two kinds of plots.

### 1. Marginal coefficient function plots

The coefficient plots are based on `output$B`.
For each response `k` and predictor `j`, the corresponding coefficient block is extracted, multiplied by the relevant basis matrix, and reconstructed as a function of `t`.

So these plots are **coefficient function plots**,
showing

\[
\beta_{jk}(t)
\]

rather than only a single linear predictor curve.

### 2. PSBP mixture-weight plots

Using `output$alpha_h` and `output$beta2`, the probit stick-breaking weights can be reconstructed and plotted as

\[
\pi_h(t).
\]

These plots summarize how the mixture weights vary with the covariate.

---

## Toy example

For package examples or reproducible simulations, it is convenient to keep a separate script such as:

```text
inst/examples/toy_example_fit_bnpmccr.R
```

A typical workflow is:

1. simulate mixed-type responses,
2. run `output <- fit_bnpmccr(...)`,
3. draw marginal coefficient function plots,
4. draw PSBP mixture-weight plots.

---

## Notes

- The column order of `Y` must match the order of `responseType`.
- If a `binomial` margin is included, `nTrial` must be supplied.
- `predX` should **not** contain an intercept; the intercept is added internally.
- `burnin` must satisfy `burnin < niter`.
- If required backend functions are not available in the package namespace, model fitting will fail.

---

## Reference

Yujin Jeong and Seonghyun Jeong (2026). *Bayesian Nonparametric Modeling for Multivariate Conditional Copula Regression with Varying Coefficients*.

---

## Development note

This package is a package-oriented refactoring of the original research code around the main interface `fit_bnpmccr()`.
Additional `print()`, `summary()`, `plot()`, and vignette support can be added later to make the package more polished for distribution.
