# Modified Lentz continued fraction for the regularized incomplete beta.
beta_fraction <- function(a,b,x,tol=3e-14,max_iter=10000L) {
  tiny <- 1e-300
  guard <- function(z) if (abs(z)<tiny) if (z<0) -tiny else tiny else z
  c <- 1; d <- 1/guard(1-(a+b)*x/(a+1)); h <- d
  for (m in seq_len(max_iter)) {
    k <- 2*m
    aa <- m*(b-m)*x/((a+k-1)*(a+k))
    d <- 1/guard(1+aa*d); c <- guard(1+aa/c); h <- h*d*c
    aa <- -(a+m)*(a+b+m)*x/((a+k)*(a+k+1))
    d <- 1/guard(1+aa*d); c <- guard(1+aa/c)
    delta <- d*c; h <- h*delta
    if (abs(delta-1)<tol) return(h)
  }
  stop("incomplete beta continued fraction did not converge")
}
beta_cdf <- function(x,a,b) {
  x <- numeric_vector(x); positive_scalar(a,"a"); positive_scalar(b,"b")
  norm <- log_gamma_scratch(a+b)-log_gamma_scratch(a)-log_gamma_scratch(b)
  vapply(x,function(z) {
    if (z<=0) return(0)
    if (z>=1) return(1)
    front <- exp(norm+a*log(z)+b*log1p(-z))
    value <- if (z<(a+1)/(a+b+2)) front*beta_fraction(a,b,z)/a else
      1-front*beta_fraction(b,a,1-z)/b
    min(1,max(0,value))
  },numeric(1))
}
student_t_cdf <- function(x,df) {
  x <- numeric_vector(x); positive_scalar(df,"df")
  tail <- beta_cdf(1/(1+(x/sqrt(df))^2),df/2,.5)/2
  ifelse(x<0,tail,1-tail)
}
student_t_two_sided <- function(x,df) {
  x <- numeric_vector(x); positive_scalar(df,"df")
  beta_cdf(1/(1+(x/sqrt(df))^2),df/2,.5)
}
student_t_quantile <- function(p,df,tol=1e-10) {
  p <- numeric_vector(p); positive_scalar(df,"df"); positive_scalar(tol,"tol")
  if (any(p<=0 | p>=1)) stop("probabilities must lie strictly inside (0,1)")
  vapply(p,function(z) {
    if (z==.5) return(0)
    target <- 2*min(z,1-z); lo <- 0; hi <- 1
    while (student_t_two_sided(hi,df)>target) {
      hi <- 2*hi
      if (!is.finite(hi)) stop("quantile outside finite range")
    }
    for (i in seq_len(2048L)) {
      mid <- lo+(hi-lo)/2
      if (hi-lo<=tol*max(1,mid)) return(sign(z-.5)*mid)
      if (student_t_two_sided(mid,df)>target) lo <- mid else hi <- mid
    }
    stop("quantile did not converge")
  },numeric(1))
}
ols_inference <- function(model,level=.95) {
  if (!inherits(model,"scratch_ols")) stop("expected scratch_ols model")
  positive_scalar(level,"level"); if (level>=1) stop("level must be below one")
  se <- model$standard_errors; estimate <- model$coefficients
  t_stat <- p <- rep(NA_real_,length(se)); ok <- se>0
  t_stat[ok] <- estimate[ok]/se[ok]
  p[ok] <- student_t_two_sided(t_stat[ok],model$df)
  critical <- student_t_quantile((1+level)/2,model$df)
  cbind(estimate=estimate,standard_error=se,t=t_stat,p=p,
    lower=estimate-critical*se,upper=estimate+critical*se)
}
