# Numerical design and verification

The implementation uses only base R primitives and basic random generators. Reference functions such as solve, lm, chol, dnorm and qbeta are permitted only as independent test oracles. No external runtime or test packages are required.

- LU uses partial row pivoting; the permutation is explicit. Determinant is represented in signed logarithmic form. Singular or near-singular inputs are rejected rather than regularized silently.
- Householder QR uses normalized reflectors and thin Q. OLS solves the triangular factor instead of normal equations. The current QR constructs a full square Q internally; it is intended for educational and moderate-sized dense problems, not large-scale production workloads.
- Cholesky returns a lower factor. Symmetry and positive pivots are checked.
- Gamma uses Marsaglia–Tsang rejection sampling, with shape augmentation below one. Dirichlet and multivariate normal draws reuse the numerical kernels.
- Beta-binomial inference uses conjugate updating, with Monte Carlo intervals. Metropolis is a scalar educational sampler, not a general Bayesian modeling engine; acceptance rate alone does not establish convergence.

## Scope and next steps

Implemented: LU, linear solving, inverse, signed log determinant, QR, Cholesky, OLS, prediction, influence diagnostics, VIF, normal and beta densities, gamma/Dirichlet/multivariate normal sampling, conjugate beta-binomial and scalar Metropolis.

Not yet implemented: eigen/SVD, rank-revealing QR, multivariate-response regression, Wishart and multinomial distributions, general GLMs, numerical integration and broader MCMC diagnostics. These are explicit extensions, not claimed capabilities.

## References

- Golub and Van Loan, Matrix Computations, 4th ed.
- Marsaglia and Tsang (2000), A Simple Method for Generating Gamma Variables, ACM TOMS 26(3).
- Gelman et al., Bayesian Data Analysis, 3rd ed.

The implementation is independently written as an educational portfolio project. It should be reviewed and reproduced before being presented as personal proficiency or used in production.
