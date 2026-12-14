# Gaussian GLS via triangular whitening, with known covariance shape.
fit_gls <- function(x,y,covariance,intercept=TRUE) {
  x <- numeric_matrix(x); y <- numeric_vector(y)
  if (!is.logical(intercept) || length(intercept)!=1L || is.na(intercept)) stop("invalid intercept")
  l <- cholesky_factor(covariance); n <- nrow(x)
  if (nrow(l)!=n || length(y)!=n) stop("incompatible dimensions")
  d <- if (intercept) cbind(1,x) else x
  whitened <- vapply(seq_len(ncol(d)),function(j) triangular_solve(l,d[,j],TRUE),numeric(n))
  fit <- fit_ols(whitened,triangular_solve(l,y,TRUE),intercept=FALSE)
  list(coefficients=fit$coefficients,sigma2=fit$sigma2,
       covariance=fit$covariance,standard_errors=fit$standard_errors,
       fitted=as.vector(d%*%fit$coefficients))
}
# Profile ML for a random-intercept Gaussian model. Variance ratio bounded above;
# group block whitening avoids construction of the dense n-by-n covariance.
fit_random_intercept <- function(x,y,group,max_ratio=1e4,tol=1e-7) {
  x <- numeric_matrix(x); y <- numeric_vector(y); positive_scalar(max_ratio,"max_ratio")
  positive_scalar(tol,"tol")
  n <- nrow(x)
  if (length(y)!=n || length(group)!=n || anyNA(group)) stop("incompatible dimensions")
  groups <- split(seq_len(n),group)
  if (length(groups)<2L || all(lengths(groups)==1L)) stop("replicated groups required")
  d <- cbind(1,x)
  profile <- function(ratio) {
    wx <- d; wy <- y; logdet <- 0
    for (idx in groups) {
      size <- length(idx); shrink <- 1-1/sqrt(1+ratio*size)
      wx[idx,] <- sweep(d[idx,,drop=FALSE],2,shrink*colMeans(d[idx,,drop=FALSE]),"-")
      wy[idx] <- y[idx]-shrink*mean(y[idx])
      logdet <- logdet+log1p(ratio*size)
    }
    fit <- fit_ols(wx,wy,intercept=FALSE)
    s2 <- sum(fit$residuals^2)/n
    if (s2<=0 || !is.finite(s2)) stop("degenerate residual variance")
    list(nll=.5*(n*(log(2*pi*s2)+1)+logdet),beta=fit$coefficients,s2=s2)
  }
  # Coarse grid followed by golden-section refinement of the best interval.
  grid <- seq(0,log1p(max_ratio),length.out=65)
  values <- vapply(grid,function(t) profile(expm1(t))$nll,numeric(1))
  best <- which.min(values)
  lo <- grid[max(1,best-1)]; hi <- grid[min(length(grid),best+1)]
  phi <- (sqrt(5)-1)/2
  while (hi-lo>tol) {
    left <- hi-phi*(hi-lo); right <- lo+phi*(hi-lo)
    if (profile(expm1(left))$nll<profile(expm1(right))$nll) hi <- right else lo <- left
  }
  candidates <- c(0,expm1((lo+hi)/2),max_ratio)
  fits <- lapply(candidates,profile); j <- which.min(vapply(fits,function(f) f$nll,numeric(1)))
  f <- fits[[j]]; ratio <- candidates[j]
  residual <- y-as.vector(d%*%f$beta)
  effects <- vapply(groups,function(idx) ratio*sum(residual[idx])/(1+ratio*length(idx)),numeric(1))
  list(coefficients=f$beta,residual_variance=f$s2,group_variance=ratio*f$s2,
       random_intercepts=effects,log_likelihood=-f$nll,boundary=ratio==0 || ratio==max_ratio)
}
