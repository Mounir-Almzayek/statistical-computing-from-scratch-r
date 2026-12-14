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
| Linear algebra | Pivoted LU, triangular systems, inverse, signed log determinant, Householder QR, Cholesky |
| Regression | QR-based OLS, prediction, standard errors, R-squared, leverage, Cook's distance, VIF |
| Probability | Lanczos log gamma, normal/beta densities, gamma, Dirichlet and multivariate normal sampling |
| Bayesian | Beta-binomial update, posterior draws, empirical intervals, scalar random-walk Metropolis |

## Design

```text
R/                   Numerical kernels and shared contracts
tests/run.R          Deterministic reference and seeded simulation checks
examples/analysis.R End-to-end synthetic analysis and diagnostic plots
docs/design.md      Numerical choices, limitations and references
load.R              Explicit module loader
```

No external packages are used. Standard R statistical solvers appear only in tests as reference oracles. Tests cover reconstruction, orthogonality, reference agreement, invalid inputs and sampling properties. No test result or accuracy benchmark is claimed until the suite is executed.

See [design notes](docs/design.md) for limitations and the remaining scope. This is an educational toolkit, not a production replacement for validated statistical libraries.
