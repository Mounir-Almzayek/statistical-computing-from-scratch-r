# Mathematical methods

## Least squares and regularization
For design X, thin QR gives X = QR, beta = R^-1 Q' y. Covariance is residual variance times R^-1 R^-T. Ridge/Lasso operate on centered, population-scaled predictors and minimize RSS/(2n) + lambda[(1-alpha)||b||²/2 + alpha||b||1]. Each coordinate uses soft thresholding of its partial residual correlation. Termination checks the KKT subgradient, not merely coefficient movement. The intercept is unpenalized.

## Spectral methods
Symmetric Jacobi eigendecomposition annihilates off-diagonal entries by orthogonal similarity transforms. One-sided Jacobi SVD orthogonalizes pairs of columns directly, then obtains singular values from their norms. PCA applies SVD to centered (optionally sample-standardized) data; component variances are d²/(n-1). The numerical-rank threshold truncates near-zero singular values.

## Gaussian models
GLS uses L^-1 X and L^-1 y for covariance shape LL'. A random-intercept group has covariance sigma²(I + ratio 11'). The inverse square root shrinks its mean direction by (1 + ratio*m)^-1/2. Profile ML optimizes the nonnegative ratio, using a coarse log-ratio grid and local golden-section refinement; it reports boundary fits. This is a bounded one-dimensional approximation, not a general mixed-model optimizer or REML.

## Bayesian models
Conjugate normal-inverse-gamma regression samples sigma² and then beta given sigma². Independent normal priors instead yield Gibbs conditionals: coefficient precision X'X/sigma² + diag(1/prior_sd²), and variance shape a+n/2 with rate b+RSS/2. Cholesky solves avoid explicit covariance inversion in Gibbs.

Classical split R-hat compares within- and between-chain variation; ESS uses a truncated positive autocorrelation-pair estimate for a single chain. These are educational diagnostics, not modern rank-normalized bulk/tail ESS. Use multiple chains and examine trace plots; no diagnostic guarantees convergence.

WAIC = -2 sum(log mean(exp(log_lik)) - variance(log_lik)) over observations. A stable log-mean-exp prevents underflow. High pointwise variance is flagged; compare only models fitted to identical observations and use predictive validation where possible.

## Reproducibility
The case study uses the built-in mtcars dataset for a fixed train/holdout regression comparison and iris for PCA. Holdout metrics are descriptive for these small datasets, not evidence of general superiority. The microbenchmark reports timing and error against base R; zero measured time means below timer resolution. The reference solvers are used only for validation, not implementation.

References: Golub & Van Loan, Matrix Computations; Friedman, Hastie & Tibshirani (2010), Regularization Paths for Generalized Linear Models via Coordinate Descent; Gelman et al., Bayesian Data Analysis; Watanabe (2010), Asymptotic Equivalence of Bayes Cross Validation and Widely Applicable Information Criterion.
