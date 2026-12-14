# Statistical Computing from Scratch in R

A dependency-free educational toolkit for numerical linear algebra, statistical modeling, simulation and Bayesian inference. Algorithms are implemented explicitly using base R, with independent comparisons against established R functions in the test suite.

## Quick start

Requires R 4.x. From the repository root:

```sh
Rscript tests/run.R
Rscript examples/analysis.R
```

The example writes a four-panel diagnostic PDF to output/analysis.pdf.

```r
source("load.R")
set.seed(42)
x <- matrix(rnorm(200), 100, 2)
y <- 1 + as.vector(x %*% c(2, -1)) + rnorm(100)
model <- fit_ols(x, y)
model$coefficients
model$r_squared
posterior <- beta_binomial(7, 10, 2, 2)
empirical_interval(sample_beta_posterior(posterior))
```

## Modules

| Module | Implemented capabilities |
| --- | --- |
| Linear algebra | Pivoted LU, triangular systems, inverse, signed log determinant, Householder QR, Cholesky, symmetric eigen, compact SVD, rank |
| Regression | QR-based OLS, prediction, standard errors, R-squared, leverage, Cook's distance, VIF, t-tests and confidence intervals, logistic IRLS |
| Probability | Lanczos log gamma, normal/beta densities, gamma, Dirichlet, multinomial, Wishart and multivariate normal sampling, covariance and Mahalanobis distance |
| Bayesian | Beta-binomial update, posterior draws, empirical intervals, scalar random-walk Metropolis, conjugate Bayesian regression |

## Design

```text
R/                   Numerical kernels and shared contracts
tests/               Deterministic reference and seeded simulation checks
examples/analysis.R End-to-end synthetic analysis and diagnostic plots
docs/design.md      Numerical choices, limitations and references
load.R              Explicit module loader
```

No external packages are used. Standard R statistical solvers appear only in tests as reference oracles. Tests cover reconstruction, orthogonality, reference agreement, invalid inputs and sampling properties. GitHub Actions runs the checks and the example on pushes and pull requests. Consult the Actions tab for actual execution status; no benchmark is claimed.

See [design notes](docs/design.md) for limitations and the remaining scope. This is an educational toolkit, not a production replacement for validated statistical libraries.

## License

MIT. See [LICENSE.md](LICENSE.md).

## Install as an R package

```sh
R CMD INSTALL .
```
```r
library(scratchstats)
```

The expanded toolkit includes ridge, lasso and elastic net coordinate descent, PCA, GLS, random-intercept Gaussian profile ML, independent-prior Gibbs regression, classical split R-hat, approximate single-chain ESS, WAIC and posterior predictive simulation.

```sh
Rscript examples/real_data.R
Rscript benchmarks/run.R
R CMD build .
R CMD check --no-manual scratchstats_*.tar.gz
```

See [mathematical methods](docs/methods.md). Generated metrics and figures are uploaded by CI when verification succeeds. The code is an AI-assisted educational portfolio project; review and reproduce the results before presenting it as personal proficiency. No external runtime dependencies.

## Verified baseline

[Verification run #2](https://github.com/Mounir-Almzayek/statistical-computing-from-scratch-r/actions/runs/49316263657) completed successfully, including all three test suites, R package build and check (Status: OK), PDF generation and benchmark artifacts.

On the seeded mtcars holdout, RMSE was 2.849 MPG (OLS), 2.977 (ridge) and 2.887 (lasso). These are descriptive results for eight held-out observations; penalty values were fixed rather than tuned. On the three diagonally shifted random linear systems, relative solution error against base R ranged from 1.88e-16 to 3.66e-16. Timing at these small dimensions is often below the timer resolution, so these results do not imply performance superiority.

The real-data example also generates a same-observation Bayesian WAIC comparison. Use the latest CI artifacts for its results and consult the high-variance flags before interpreting model differences.
