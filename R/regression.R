# QR-based least squares avoids explicitly forming or inverting X'X.
fit_ols <- function(x, y, intercept = TRUE, tol = 1e-12) {
  x <- numeric_matrix(x); y <- numeric_vector(y)
  if (!is.logical(intercept) || length(intercept) != 1L || is.na(intercept)) stop("invalid intercept")
  if (nrow(x) != length(y)) stop("response length must equal number of rows")
  design <- if (intercept) cbind(1,x) else x
  n <- nrow(design); p <- ncol(design)
  if (n <= p) stop("positive residual degrees of freedom required")
  f <- householder_qr(design,tol)
  beta <- triangular_solve(f$R, as.vector(t(f$Q) %*% y))
  fitted <- as.vector(design %*% beta); residuals <- y-fitted
  rss <- sum(residuals^2); df <- n-p; sigma2 <- rss/df
  r_inv <- matrix_inverse(f$R,tol)
  covariance <- sigma2 * r_inv %*% t(r_inv)
  tss <- sum((y-if (intercept) mean(y) else 0)^2)
  h <- rowSums(f$Q^2)
  valid <- sigma2 > 0 & h < 1-1e-12
  standardized <- cooks <- rep(NA_real_,n)
  standardized[valid] <- residuals[valid]/sqrt(sigma2*(1-h[valid]))
  cooks[valid] <- standardized[valid]^2*h[valid]/(p*(1-h[valid]))
  structure(list(coefficients=beta, fitted=fitted, residuals=residuals,
    sigma2=sigma2, df=df, covariance=covariance, standard_errors=sqrt(diag(covariance)),
    r_squared=if (tss>0) 1-rss/tss else NA_real_, leverage=h,
    standardized_residuals=standardized, cooks_distance=cooks,
    predictors=ncol(x), intercept=intercept), class="scratch_ols")
}
predict_ols <- function(model, x) {
  if (!inherits(model,"scratch_ols")) stop("expected scratch_ols model")
  x <- numeric_matrix(x)
  if (ncol(x)!=model$predictors) stop("wrong predictor count")
  as.vector((if (model$intercept) cbind(1,x) else x) %*% model$coefficients)
}
vif_scores <- function(x) {
  x <- numeric_matrix(x)
  if (ncol(x)==1L) return(1)
  vapply(seq_len(ncol(x)),function(j) {
    y <- x[,j]
    if (sum((y-mean(y))^2)==0) return(NA_real_)
    fit <- fit_ols(x[,-j,drop=FALSE],y)
    if (fit$r_squared>=1-1e-12) Inf else 1/(1-fit$r_squared)
  },numeric(1))
}
