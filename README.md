<div align="center">

# adaGO

### Triple-Shrinkage Adaptive Penalized Regression via Coordinate Descent

*An `R` package implementing the **adaptive Generalized O'Sullivan (Ad-GO)** estimator.*

[![R](https://img.shields.io/badge/R-%E2%89%A53.5-276DC3?logo=r&logoColor=white)](https://www.r-project.org/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE.md)
[![Tuning](https://img.shields.io/badge/tuning-BIC%20%7C%20CV-success)](#-tuning)

</div>

---

The Ad-GO estimator combines **three shrinkage parameters** $(\lambda_1, \lambda_2, \kappa)$ with **adaptive penalty weights** in a pathwise coordinate-descent algorithm, tuned by BIC and cross-validation. The `adaGO` package (in `R/`) exposes this estimator through a single entry point, `adaGO()`, with standard `coef()`, `predict()`, `print()`, and `plot()` methods. The `reproduction/` directory additionally reproduces the full simulation study, timing table, MSE boxplots, and a real-data application on two benchmark datasets from the accompanying manuscript.

---

## Fitting Pipeline

<p align="center">
  <img src="docs/figures/pipeline.png" width="860" alt="Ad-GO fitting pipeline"/>
  <br><em>Figure 1 — Four-stage Ad-GO pipeline: initial OLS/ridge fit → adaptive weights → BIC/CV grid search over (λ₁, λ₂, κ) → coordinate descent with soft-threshold update (Eq. 5.4)</em>
</p>

---

## The Estimator

For a standardized design the Ad-GO coordinate update is the soft-thresholding rule **(Eq. 5.4)**:

$$\hat\beta_j = \frac{1}{1+\lambda_2} S\left((1+\kappa\lambda_{2})\beta_{j}^{ls}, \lambda_{1} w_{j}\right), \qquad S(z,t) = \mathrm{sign}(z)\cdot(|z|-t)_{+}$$

where $\beta_j^{ls}$ is the univariate LS coefficient of the partial residual on column $j$, and $\hat{w}_j = 1/|\hat\beta_j^{ init}|^\gamma$ are adaptive weights.

| Symbol | Role |
|:------:|------|
| $\lambda_1$ | $\ell_1$ sparsity penalty |
| $\lambda_2$ | ridge-type shrinkage toward $\kappa \cdot \beta^{ls}$ |
| $\kappa$ | shrinkage target multiplier |
| $w_j$ | adaptive weights; $\hat\beta^{init}$ = OLS if $p<n$, ridge otherwise |

> Setting $w_j \equiv 1$ recovers the non-adaptive **GO** estimator.

---

## Regularisation Paths

The three panels below illustrate how adding ridge shrinkage ($\lambda_2$) and adaptive weights ($w_j$) progressively improves selection — noise variables zero out faster, signal variables are retained longer.

<p align="center">
  <img src="docs/figures/reg_paths.png" width="860" alt="Regularisation paths: Lasso, Elastic Net, Ad-GO"/>
  <br><em>Figure 2 — Left: standard Lasso path. Centre: Elastic Net (ridge adds grouping). Right: Ad-GO with adaptive weights concentrates the L1 penalty on noise variables, producing sparser paths for small coefficients.</em>
</p>

---

## Triple-Shrinkage Tuning

The three parameters $(\lambda_1, \lambda_2, \kappa)$ are selected jointly over a grid by BIC or cross-validation. The BIC surface below shows the joint landscape over $(\lambda_1, \lambda_2)$ at a fixed $\kappa$, and the profile over $\kappa$ at the selected $(\lambda_{1}^{\star}, \lambda_{2}^{\star})$.

<p align="center">
  <img src="docs/figures/tuning_surface.png" width="820" alt="Triple-shrinkage tuning surface"/>
  <br><em>Figure 3 — Left: BIC surface over (λ₁, λ₂) at κ = 0.6; star marks the selected pair. Right: BIC profile over κ at fixed (λ₁*, λ₂*), showing the optimal κ*.</em>
</p>

---

## Simulation Results

### Performance — Scenario 2, BIC-tuned ($n=400$, $\rho=0.5$)

<p align="center">
  <img src="docs/figures/simulation_metrics.png" width="860" alt="Simulation metrics across 7 methods"/>
  <br><em>Figure 4 — Ad-GO (blue) leads on all three metrics: highest correct zeros (CZ ↑), fewest incorrect zeros (IZ ↓), lowest MSE (↓) against six competing methods.</em>
</p>

### Design Grid

Data generated from $y = X\beta^* + \varepsilon$, $\varepsilon \sim N(0, 6^2)$, $X \sim N_p(0, \Sigma)$ with $\Sigma_{jk} = \rho^{|j-k|}$. Active set $A = \{1,\ldots,s\}$, $s = 3\lfloor p/9 \rfloor$.

| Scenario | Dimension growth | $p$ at $n = 200, 400, 800$ |
|:--------:|:----------------:|:--------------------------|
| **1** | $O(n^{1/2})$ | $\lfloor 4\sqrt{n}\rfloor - 5$ |
| **2** | $O(n^{2/3})$ | $\lfloor 4n^{2/3}\rfloor - 5$ |

Crossed with $\rho \in \{0, 0.5, 0.75\}$, over 100 replications.

| Metric | Meaning | Direction |
|--------|---------|:---------:|
| **CZ** | Correctly identified zeros | ↑ |
| **IZ** | Active coefficients wrongly zeroed | ↓ |
| **MSE** | $(\hat\beta - \beta^{\star})^\top \Sigma (\hat\beta - \beta^{\star})$ | ↓ |

---

## Methods Compared

| Method | Implementation | Tuning |
|--------|----------------|:------:|
| Lasso | `glmnet` (α = 1) | BIC & CV |
| Elastic Net | `glmnet` (α = 0.5) | BIC & CV |
| Adaptive Lasso | `glmnet` + penalty weights | BIC & CV |
| Adaptive Elastic Net | `glmnet` + penalty weights | BIC & CV |
| SCAD | `ncvreg` | BIC & CV |
| GO | coordinate descent | BIC & CV |
| **Ad-GO** | **coordinate descent** | **BIC & CV** |

---

## Installation

`adaGO` is not yet on CRAN. Install the development version from GitHub:

```r
# install.packages("remotes")
remotes::install_github("rkmishra1/Triple-Shrinkage-Adaptive-GO")
```

## Quick Start

```r
library(adaGO)

set.seed(1)
n <- 100; p <- 20
x <- matrix(rnorm(n * p), n, p)
beta <- c(rep(2, 4), rep(0, p - 4))
y <- drop(x %*% beta) + rnorm(n)

fit <- adaGO(x, y)                              # Ad-GO, tuned by BIC
coef(fit)
predict(fit, newx = x[1:5, ])
plot(fit)

adaGO(x, y, adaptive = FALSE, criterion = "cv") # non-adaptive GO, tuned by 5-fold CV
```

See `vignette("adaGO-intro")` for a walkthrough, and `?adaGO` for the full
argument list (candidate grids for $\lambda_1, \lambda_2, \kappa$, adaptive
weight exponent, intercept, tolerance, etc.).

---

## Reproducing the Manuscript

The `reproduction/` directory (not part of the installed package) reproduces
the manuscript's simulation study, timing table, MSE boxplots, and real-data
application against six competing methods.

```bash
Rscript reproduction/install_deps.R          # one-time: glmnet, ncvreg, ppls, lars
```

| Goal | Command |
|------|---------|
| Full simulation (100 reps) | `Rscript reproduction/run_simulation.R both 100` |
| Quick simulation (Scenario 1, 25 reps) | `Rscript reproduction/run_simulation.R 1 25` |
| Real-data application | `Rscript reproduction/run_realdata.R` |
| MSE boxplots (Scenario 1) | `Rscript reproduction/make_boxplots.R 1` |
| Timing table | `Rscript reproduction/run_timing.R` |

Run these from the repository root, with `adaGO` installed. All outputs are
written to `results/` (git-ignored).

### Real-Data Application

| Dataset | Source | $n$ | $p$ | Response |
|---------|--------|:---:|:---:|----------|
| **cookie** (NIR) | `ppls` | 72 | 700 | fat content |
| **diabetes** | `lars` | 442 | 10 | disease progression |

```bash
Rscript reproduction/run_realdata.R          # 100 splits, 70/30 train/test
Rscript reproduction/run_realdata.R 25       # quick: 25 splits
```

---

## Repository Layout

```
R/                    the adaGO package source
├── adaGO-package.R   package-level documentation
├── core.R            coordinate descent, λ-path, BIC & CV tuning (internal engine)
├── adaGO.R           adaGO(): standardization, weights, fitting, tuning
└── methods.R         print / coef / predict / plot S3 methods
tests/testthat/        unit tests for the package
vignettes/              adaGO-intro.Rmd walkthrough

reproduction/          manuscript reproduction scripts (not part of the package)
├── competitors.R      glmnet / ncvreg wrappers, BIC path selection, adaptive weights
├── simulation.R       data generation, standardization, (CZ, IZ, MSE), shared fit core
├── realdata.R         dataset loaders, train/test split evaluation (MSPE, model size)
├── run_simulation.R   Tables 6.1 / 6.2   (Scenario 1 & 2)
├── run_realdata.R     real-data application (cookie NIR + diabetes)
├── run_timing.R       Table 6.4           (computation time vs p)
├── make_boxplots.R    MSE boxplots        (Figures Boxplot1 / Boxplot2)
└── install_deps.R     installs glmnet, ncvreg, ppls, lars

docs/figures/          figures embedded in this README
```

---

## Tuning

```
BIC = n · log(RSS/n) + log(n) · df,    df = number of nonzero coefficients
```

(Wang et al. 2007 — operational form of Eq. 5.5). `adaGO(..., criterion = "cv")` selects $(\lambda_1, \lambda_2, \kappa)$ by K-fold cross-validation instead. The `reproduction/` scripts tune the six competing methods the same way: `cv.glmnet`/`cv.ncvreg` for glmnet/SCAD methods, the same CV machinery over the $(\lambda_1, \lambda_2, \kappa)$ grid for GO/Ad-GO.

---

## License

[MIT](LICENSE.md) © 2026 R. K. Mishra, A. Mishra, G. Garg
