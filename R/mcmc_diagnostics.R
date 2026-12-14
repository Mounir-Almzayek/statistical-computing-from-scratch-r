# Independent normal coefficient prior and inverse-gamma variance prior.
gibbs_regression <- function(x,y,prior_sd,shape=1,rate=1,draws=2000L,burn=500L) {
  x <- numeric_matrix(x); y <- numeric_vector(y); prior_sd <- numeric_vector(prior_sd)
  draws <- count_scalar(draws); burn <- count_scalar(burn,"burn",0L)
  positive_scalar(shape,"shape"); positive_scalar(rate,"rate")
  n <- nrow(x); p <- ncol(x)
  if (length(y)!=n || length(prior_sd)!=p || any(prior_sd<=0)) stop("incompatible prior or data")
  precision <- diag(1/prior_sd^2,p); xx <- t(x)%*%x; xy <- as.vector(t(x)%*%y)
  beta <- matrix(0,draws,p); sigma2 <- numeric(draws); s2 <- 1
  for (i in seq_len(as.double(draws)+burn)) {
    q <- cholesky_factor(xx/s2+precision)
    mu <- triangular_solve(t(q),triangular_solve(q,xy/s2,TRUE))
    b <- mu+triangular_solve(t(q),rnorm(p))
    rss <- sum((y-as.vector(x%*%b))^2)
    s2 <- 1/sample_gamma(1,shape+n/2,rate+rss/2)
    if (i>burn) { beta[i-burn,] <- b; sigma2[i-burn] <- s2 }
  }
  list(coefficients=beta,sigma2=sigma2)
}
# Classical split R-hat, not rank-normalized R-hat.
split_rhat <- function(chains) {
  chains <- numeric_matrix(chains)
  if (ncol(chains)<2L || nrow(chains)<8L) stop("need >=2 chains of length >=8")
  half <- floor(nrow(chains)/2)
  split <- cbind(chains[seq_len(half),,drop=FALSE],
                 chains[(nrow(chains)-half+1L):nrow(chains),,drop=FALSE])
  w <- mean(apply(split,2,var)); b <- half*var(colMeans(split))
  if (w==0) return(if (b==0) NA_real_ else Inf)
  sqrt(((half-1)*w/half+b/half)/w)
}
# Single-chain ESS with initial positive paired autocorrelations.
effective_sample_size <- function(samples,max_lag=NULL) {
  x <- numeric_vector(samples); n <- length(x)
  if (n<4L) stop("at least four draws required")
  z <- x-mean(x); denom <- sum(z^2)
  if (denom==0) return(NA_real_)
  limit <- if (is.null(max_lag)) min(n-1L,1000L) else min(count_scalar(max_lag),n-1L)
  rho <- vapply(seq_len(limit),function(k) sum(z[seq_len(n-k)]*z[(k+1L):n])/denom,numeric(1))
  total <- 0; last <- Inf
  if (limit>=2L) for (k in seq(1L,limit-1L,by=2L)) {
    pair <- min(last,rho[k]+rho[k+1L])
    if (pair<=0) break
    total <- total+pair; last <- pair
  }
  n/(1+2*total)
}
pointwise_log_likelihood <- function(x,y,posterior) {
  x <- numeric_matrix(x); y <- numeric_vector(y)
  beta <- numeric_matrix(posterior$coefficients); sigma2 <- numeric_vector(posterior$sigma2)
  if (ncol(x)!=ncol(beta) || nrow(x)!=length(y) || nrow(beta)!=length(sigma2) || any(sigma2<=0))
    stop("incompatible posterior dimensions")
  mu <- beta%*%t(x); residual <- sweep(mu,2,y,"-")
  -.5*(log(2*pi*sigma2)+residual^2/sigma2)
}
waic <- function(log_likelihood) {
  x <- numeric_matrix(log_likelihood)
  if (nrow(x)<2L) stop("at least two posterior draws required")
  maxes <- apply(x,2,max)
  lppd <- maxes+log(colMeans(exp(sweep(x,2,maxes,"-"))))
  penalty <- apply(x,2,var)
  pointwise <- -2*(lppd-penalty)
  list(waic=sum(pointwise),effective_parameters=sum(penalty),elpd=sum(lppd-penalty),
       standard_error=if (length(pointwise)>1) sqrt(length(pointwise)*var(pointwise)) else NA_real_,
       pointwise=pointwise,high_variance_points=which(penalty>.4))
}
posterior_predictive <- function(x,posterior) {
  x <- numeric_matrix(x); beta <- numeric_matrix(posterior$coefficients)
  sigma2 <- numeric_vector(posterior$sigma2)
  if (ncol(x)!=ncol(beta) || nrow(beta)!=length(sigma2) || any(sigma2<=0)) stop("incompatible posterior")
  mu <- beta%*%t(x)
  mu+matrix(rnorm(length(mu)),nrow(mu),ncol(mu))*sqrt(sigma2)
}
