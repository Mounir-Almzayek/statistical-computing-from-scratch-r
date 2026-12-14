sample_covariance <- function(x) {
  x <- numeric_matrix(x)
  if (nrow(x)<2L) stop("at least two observations required")
  centered <- sweep(x,2,colMeans(x),"-")
  t(centered)%*%centered/(nrow(x)-1)
}
sample_correlation <- function(x) {
  s <- sample_covariance(x); d <- sqrt(diag(s))
  if (any(d==0)) stop("correlation undefined for constant columns")
  s/(d%o%d)
}
mahalanobis_squared <- function(x,center,covariance) {
  x <- numeric_matrix(x); center <- numeric_vector(center)
  l <- cholesky_factor(covariance)
  if (ncol(x)!=length(center) || nrow(l)!=length(center)) stop("incompatible dimensions")
  vapply(seq_len(nrow(x)),function(i)
    sum(triangular_solve(l,x[i,]-center,TRUE)^2),numeric(1))
}
sample_multinomial <- function(n,size,probability) {
  n <- count_scalar(n); size <- count_scalar(size,"size",0L)
  p <- numeric_vector(probability)
  if (any(p<0) || max(p)==0) stop("invalid probabilities")
  p <- p/max(p); cp <- cumsum(p/sum(p)); cp[length(cp)] <- 1
  out <- matrix(0L,n,length(p))
  for (i in seq_len(n)) for (j in seq_len(size)) {
    k <- which(runif(1)<cp)[1]
    out[i,k] <- out[i,k]+1L
  }
  out
}
# Bartlett decomposition supports non-integer degrees of freedom > dimension-1.
sample_wishart <- function(n,df,scale) {
  n <- count_scalar(n); positive_scalar(df,"df")
  l <- cholesky_factor(scale); p <- nrow(l)
  if (df<=p-1) stop("df must exceed dimension minus one")
  out <- array(0,c(p,p,n))
  for (k in seq_len(n)) {
    b <- matrix(0,p,p)
    for (i in seq_len(p)) {
      b[i,i] <- sqrt(sample_gamma(1,(df-i+1)/2,rate=.5))
      if (i<p) b[(i+1L):p,i] <- rnorm(p-i)
    }
    a <- l%*%b; out[,,k] <- a%*%t(a)
  }
  out
}
