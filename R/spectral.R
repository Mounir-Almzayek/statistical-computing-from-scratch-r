# Jacobi rotations for real symmetric matrices.
jacobi_rotation <- function(tau) {
  t <- if (tau==0) 1 else sign(tau)/(abs(tau)+sqrt(1+tau^2))
  c <- 1/sqrt(1+t*t)
  c(c, t*c)
}
symmetric_eigen <- function(a,tol=1e-12,max_sweeps=100L) {
  a <- square_matrix(a); positive_scalar(tol,"tol")
  max_sweeps <- count_scalar(max_sweeps)
  n <- nrow(a); scale <- max(abs(a)); v <- diag(n)
  if (scale==0 || n==1L) return(list(values=diag(a),vectors=v))
  if (max(abs(a-t(a)))>tol*scale) stop("matrix must be symmetric")
  w <- (a/scale+t(a/scale))/2
  for (sweep in seq_len(max_sweeps)) {
    for (p in seq_len(n-1L)) for (q in (p+1L):n) {
      if (abs(w[p,q])<=tol/n) next
      cs <- jacobi_rotation((w[q,q]-w[p,p])/(2*w[p,q]))
      rot <- matrix(c(cs[1],-cs[2],cs[2],cs[1]),2)
      j <- c(p,q)
      w[,j] <- w[,j,drop=FALSE]%*%rot
      w[j,] <- t(rot)%*%w[j,,drop=FALSE]
      w[p,q] <- w[q,p] <- 0
      v[,j] <- v[,j,drop=FALSE]%*%rot
    }
    off <- w; diag(off) <- 0
    if (max(abs(off))<=tol) {
      idx <- order(diag(w),decreasing=TRUE)
      return(list(values=diag(w)[idx]*scale,vectors=v[,idx,drop=FALSE]))
    }
  }
  stop("Jacobi eigensolver did not converge")
}
# One-sided Jacobi SVD, avoiding the condition-number squaring of A' A.
# Returns compact singular triplets above the requested relative threshold.
compact_svd <- function(a,tol=1e-12,max_sweeps=100L) {
  a <- numeric_matrix(a); positive_scalar(tol,"tol"); max_sweeps <- count_scalar(max_sweeps)
  m <- nrow(a); n <- ncol(a)
  if (m<n) {
    f <- compact_svd(t(a),tol,max_sweeps)
    return(list(d=f$d,u=f$v,v=f$u))
  }
  scale <- max(abs(a))
  if (scale==0) return(list(d=numeric(),u=matrix(0,m,0),v=matrix(0,n,0)))
  b <- a/scale; v <- diag(n)
  converged <- n==1L
  if (n>1L) for (sweep in seq_len(max_sweeps)) {
    changed <- FALSE
    for (p in seq_len(n-1L)) for (q in (p+1L):n) {
      bp <- b[,p]; bq <- b[,q]
      aa <- sum(bp*bp); bb <- sum(bq*bq); ab <- sum(bp*bq)
      if (min(aa,bb)<=tol^2 || abs(ab)<=tol*sqrt(aa)*sqrt(bb)) next
      cs <- jacobi_rotation((bb-aa)/(2*ab))
      rot <- matrix(c(cs[1],-cs[2],cs[2],cs[1]),2)
      j <- c(p,q)
      b[,j] <- b[,j,drop=FALSE]%*%rot
      v[,j] <- v[,j,drop=FALSE]%*%rot
      changed <- TRUE
    }
    if (!changed) { converged <- TRUE; break }
  }
  if (!converged) stop("Jacobi SVD did not converge")
  d <- sqrt(colSums(b^2)); keep <- order(d,decreasing=TRUE)
  keep <- keep[d[keep]>tol*max(d)]
  list(d=d[keep]*scale,u=sweep(b[,keep,drop=FALSE],2,d[keep],"/"),v=v[,keep,drop=FALSE])
}
matrix_rank <- function(a,tol=1e-12) length(compact_svd(a,tol)$d)
