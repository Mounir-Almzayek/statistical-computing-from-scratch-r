# Lanczos approximation on the positive real axis.
log_gamma_scratch <- function(z) {
  positive_scalar(z,"z")
  if (z < 0.5) return(log(pi)-log(sin(pi*z))-log_gamma_scratch(1-z))
  c <- c(676.5203681218851,-1259.1392167224028,771.3234287776531,
    -176.6150291621406,12.507343278686905,-0.13857109526572012,
    9.984369578019572e-6,1.5056327351493116e-7)
  z <- z-1; a <- 0.99999999999980993
  for (i in seq_along(c)) a <- a+c[i]/(z+i)
  t <- z+7.5
  0.5*log(2*pi)+(z+0.5)*log(t)-t+log(a)
}
normal_density <- function(x, mean=0, sd=1, log_scale=FALSE) {
  x <- numeric_vector(x); numeric_vector(mean); positive_scalar(sd,"sd")
  if (length(mean)!=1L) stop("mean must be scalar")
  value <- -0.5*((x-mean)/sd)^2-log(sd)-0.5*log(2*pi)
  if (log_scale) value else exp(value)
}
beta_density <- function(x, alpha, beta) {
  x <- numeric_vector(x); positive_scalar(alpha,"alpha"); positive_scalar(beta,"beta")
  out <- numeric(length(x)); inside <- x>0 & x<1
  norm <- log_gamma_scratch(alpha)+log_gamma_scratch(beta)-log_gamma_scratch(alpha+beta)
  out[inside] <- exp((alpha-1)*log(x[inside])+(beta-1)*log1p(-x[inside])-norm)
  out[x==0] <- if (alpha<1) Inf else if (alpha==1) beta else 0
  out[x==1] <- if (beta<1) Inf else if (beta==1) alpha else 0
  out
}
# Marsaglia-Tsang gamma sampler; rate parameterization.
sample_gamma <- function(n, shape, rate=1) {
  n <- count_scalar(n); positive_scalar(shape,"shape"); positive_scalar(rate,"rate")
  if (shape<1) return(sample_gamma(n,shape+1,rate)*runif(n)^(1/shape))
  d <- shape-1/3; c <- 1/sqrt(9*d); out <- numeric(n)
  for (i in seq_len(n)) repeat {
    z <- rnorm(1); v <- (1+c*z)^3
    if (v<=0) next
    u <- runif(1)
    if (log(u)<0.5*z*z+d*(1-v+log(v))) { out[i] <- d*v/rate; break }
  }
  out
}
sample_dirichlet <- function(n, alpha) {
  n <- count_scalar(n); alpha <- numeric_vector(alpha)
  if (any(alpha<=0)) stop("alpha must be positive")
  g <- matrix(0,n,length(alpha))
  for (j in seq_along(alpha)) g[,j] <- sample_gamma(n,alpha[j])
  totals <- rowSums(g)
  if (any(totals<=0 | !is.finite(totals))) stop("numerical underflow or overflow in gamma draws")
  g/totals
}
sample_mvn <- function(n, mean, covariance) {
  n <- count_scalar(n); mean <- numeric_vector(mean)
  l <- cholesky_factor(covariance); d <- length(mean)
  if (nrow(l)!=d) stop("incompatible covariance dimensions")
  z <- matrix(rnorm(n*d),n,d)
  sweep(z %*% t(l),2L,mean,"+")
}
