# Coordinate descent on centered, scaled predictors.
# Objective: RSS/(2*n) + lambda*((1-alpha)*||b||^2/2 + alpha*||b||_1).
soft_threshold <- function(x, threshold) sign(x)*pmax(abs(x)-threshold,0)
fit_penalized <- function(x,y,lambda,alpha=1,tol=1e-8,max_iter=10000L) {
  x <- numeric_matrix(x); y <- numeric_vector(y); positive_scalar(lambda,"lambda")
  positive_scalar(tol,"tol"); max_iter <- count_scalar(max_iter)
  if (length(alpha)!=1L || !is.numeric(alpha) || !is.finite(alpha) || alpha<0 || alpha>1)
    stop("alpha must be in [0,1]")
  n <- nrow(x); p <- ncol(x)
  if (length(y)!=n || n<2L) stop("incompatible dimensions")
  center <- colMeans(x); z <- sweep(x,2,center,"-")
  scale <- sqrt(colMeans(z^2))
  if (any(scale<=0)) stop("constant predictor")
  z <- sweep(z,2,scale,"/"); yc <- y-mean(y)
  b <- numeric(p); residual <- yc; converged <- FALSE
  for (i in seq_len(max_iter)) {
    for (j in seq_len(p)) {
      partial <- residual+z[,j]*b[j]
      updated <- soft_threshold(sum(z[,j]*partial)/n,lambda*alpha)/(1+lambda*(1-alpha))
      residual <- partial-z[,j]*updated
      b[j] <- updated
    }
    gradient <- as.vector(-t(z)%*%residual)/n+lambda*(1-alpha)*b
    violation <- ifelse(b==0,pmax(abs(gradient)-lambda*alpha,0),
                        abs(gradient+lambda*alpha*sign(b)))
    if (max(violation)<=tol*(1+max(abs(b)))) { converged <- TRUE; break }
  }
  if (!converged) stop("coordinate descent did not converge")
  coefficients <- b/scale
  list(coefficients=coefficients,intercept=mean(y)-sum(center*coefficients),
       standardized_coefficients=b,center=center,scale=scale,
       iterations=i,kkt_error=max(violation),
       objective=sum(residual^2)/(2*n)+lambda*((1-alpha)*sum(b^2)/2+alpha*sum(abs(b))))
}
fit_ridge <- function(x,y,lambda,tol=1e-8,max_iter=10000L)
  fit_penalized(x,y,lambda,alpha=0,tol=tol,max_iter=max_iter)
fit_lasso <- function(x,y,lambda,tol=1e-8,max_iter=10000L)
  fit_penalized(x,y,lambda,alpha=1,tol=tol,max_iter=max_iter)
predict_penalized <- function(model,x) {
  x <- numeric_matrix(x)
  if (length(model$coefficients)!=ncol(x)) stop("wrong predictor count")
  as.vector(model$intercept+x%*%model$coefficients)
}
fit_pca <- function(x,scale=TRUE,components=NULL,tol=1e-12) {
  x <- numeric_matrix(x)
  if (nrow(x)<2L) stop("at least two observations required")
  if (!is.logical(scale) || length(scale)!=1L || is.na(scale)) stop("invalid scale")
  center <- colMeans(x); z <- sweep(x,2,center,"-")
  scales <- if (scale) sqrt(colSums(z^2)/(nrow(x)-1)) else rep(1,ncol(x))
  if (any(scales==0)) stop("constant predictor")
  z <- sweep(z,2,scales,"/"); s <- compact_svd(z,tol)
  if (!length(s$d)) stop("zero numerical rank")
  k <- if (is.null(components)) length(s$d) else count_scalar(components)
  if (k>length(s$d)) stop("components exceed numerical rank")
  keep <- seq_len(k); variance <- s$d^2/(nrow(x)-1)
  list(rotation=s$v[,keep,drop=FALSE],scores=z%*%s$v[,keep,drop=FALSE],
       variance=variance[keep],explained_ratio=variance[keep]/sum(variance),
       center=center,scale=scales)
}
transform_pca <- function(model,x) {
  x <- numeric_matrix(x)
  if (ncol(x)!=length(model$center)) stop("wrong predictor count")
  sweep(sweep(x,2,model$center,"-"),2,model$scale,"/")%*%model$rotation
}
