# Stable log-likelihood and inverse-logit for Bernoulli IRLS.
logistic_probability <- function(eta) {
  a <- exp(-abs(eta))
  ifelse(eta>=0,1/(1+a),a/(1+a))
}
fit_logistic <- function(x,y,intercept=TRUE,tol=1e-8,max_iter=100L) {
  x <- numeric_matrix(x); y <- numeric_vector(y); positive_scalar(tol,"tol")
  max_iter <- count_scalar(max_iter)
  if (!is.logical(intercept) || length(intercept)!=1L || is.na(intercept)) stop("invalid intercept")
  if (length(y)!=nrow(x) || any(!y%in%c(0,1)) || length(unique(y))<2L) stop("binary response with both classes required")
  d <- if (intercept) cbind(1,x) else x
  if (nrow(d)<=ncol(d)) stop("insufficient observations")
  b <- numeric(ncol(d))
  loglik <- function(b) {
    z <- as.vector(d%*%b)
    sum(y*z-pmax(z,0)-log1p(exp(-abs(z))))
  }
  for (i in seq_len(max_iter)) {
    p <- logistic_probability(as.vector(d%*%b))
    w <- p*(1-p)
    if (any(w<1e-14)) stop("near separation or extreme fitted probabilities")
    q <- householder_qr(d*sqrt(w))
    step <- triangular_solve(q$R,as.vector(t(q$Q)%*%((y-p)/sqrt(w))))
    factor <- 1; previous <- loglik(b)
    while (loglik(b+factor*step)<previous-1e-12) {
      factor <- factor/2
      if (factor<2^-30) stop("IRLS line search failed")
    }
    b <- b+factor*step
    if (max(abs(factor*step))<=tol*(1+max(abs(b)))) {
      p <- logistic_probability(as.vector(d%*%b))
      q <- householder_qr(d*sqrt(p*(1-p)))
      ri <- matrix_inverse(q$R)
      return(list(coefficients=b,probabilities=p,standard_errors=sqrt(rowSums(ri^2)),
        log_likelihood=loglik(b),iterations=i))
    }
  }
  stop("IRLS failed to converge; check separation and scaling")
}
# Normal-inverse-gamma conjugate posterior, using a stable residual expression.
bayesian_linear <- function(x,y,prior_mean,prior_covariance,shape=1,rate=1) {
  x <- numeric_matrix(x); y <- numeric_vector(y); prior_mean <- numeric_vector(prior_mean)
  positive_scalar(shape,"shape"); positive_scalar(rate,"rate")
  l <- cholesky_factor(prior_covariance); p <- ncol(x)
  if (nrow(l)!=p || length(prior_mean)!=p || nrow(x)!=length(y)) stop("incompatible dimensions")
  prior_precision <- matrix_inverse(prior_covariance)
  precision <- prior_precision+t(x)%*%x
  v <- matrix_inverse(precision); v <- (v+t(v))/2
  m <- linear_solve(precision,as.vector(prior_precision%*%prior_mean+t(x)%*%y))
  residual <- y-as.vector(x%*%m)
  delta <- m-prior_mean
  rate <- rate+.5*(sum(residual^2)+sum(delta*as.vector(prior_precision%*%delta)))
  list(mean=m,covariance=v,shape=shape+length(y)/2,rate=rate)
}
sample_bayesian_linear <- function(posterior,n=1000L) {
  n <- count_scalar(n); sigma2 <- 1/sample_gamma(n,posterior$shape,posterior$rate)
  z <- sample_mvn(n,rep(0,length(posterior$mean)),posterior$covariance)
  list(coefficients=sweep(z*sqrt(sigma2),2,posterior$mean,"+"),sigma2=sigma2)
}
