# Numerical design and verification

The implementation uses only base R primitives and basic random generators. Reference functions such as solve, lm, chol, dnorm and qbeta are permitted only as independent test oracles. No external runtime or test packages are required.

- LU uses partial row pivoting; the permutation is explicit. Determinant is represented in signed logarithmic form. Singular or near-singular inputs are rejected rather than regularized silently.
- Householder QR uses normalized reflectors and thin Q. OLS solves the triangular factor instead of normal equations. The current QR constructs a full square Q internally; it is intended for educational and moderate-sized dense problems, not large-scale production workloads.
- Cholesky returns a lower factor. Symmetry and positive pivots are checked.
- Gamma uses Marsaglia–Tsang rejection sampling, with shape augmentation below one. Dirichlet and multivariate normal draws reuse the numerical kernels.
- Beta-binomial inference uses conjugate updating, with Monte Carlo intervals. Metropolis is a scalar educational sampler, not a general Bayesian modeling engine; acceptance rate alone does not establish convergence.

## Scope and next steps

Implemented: LU, linear solving, inverse, signed log determinant, QR, Cholesky, symmetric eigen, compact one-sided Jacobi SVD, numerical rank, OLS, prediction, influence diagnostics, VIF, coefficient inference, logistic IRLS, normal and beta densities, gamma/Dirichlet/multivariate normal/multinomial/Wishart sampling, covariance and correlation, Mahalanobis distance, conjugate beta-binomial and Bayesian linear regression, and scalar Metropolis.

SVD returns only retained singular triplets, not a complete orthogonal basis. The cutoff and convergence criterion are intended for well-scaled moderate-sized problems. The beta CDF uses a continued fraction; very extreme shape parameters are not validated. Logistic IRLS rejects near-separation rather than claiming finite maximum-likelihood estimates. Bayesian linear regression draws independently from the conjugate posterior, not from an iterative Gibbs chain.

Additional implemented modules: penalized regression, PCA, GLS, bounded random-intercept ML, independent-prior Gibbs regression, split R-hat, approximate ESS, WAIC and posterior predictive simulation. Remaining scope: rank-revealing QR, multivariate-response regression, general mixed models and GLMs, numerical integration, full model selection, rank-normalized diagnostics and extreme numerical regimes. See methods.md for conventions.

## References

- Golub and Van Loan, Matrix Computations, 4th ed.
- Marsaglia and Tsang (2000), A Simple Method for Generating Gamma Variables, ACM TOMS 26(3).
- Gelman et al., Bayesian Data Analysis, 3rd ed.

The implementation is independently written as an educational portfolio project. It should be reviewed and reproduced before being presented as personal proficiency or used in production.
