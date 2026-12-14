# Partial-pivot LU: P A = L U. Relative pivot guard for near-singularity.
lu_factor <- function(a, tol = 1e-12) {
  a <- square_matrix(a); positive_scalar(tol, "tol")
  n <- nrow(a); u <- a; l <- diag(n); p <- seq_len(n)
  scale <- max(abs(a))
  for (k in seq_len(n)) {
    candidates <- k:n
    pivot <- candidates[which.max(abs(u[candidates, k]))]
    if (abs(u[pivot, k]) <= tol * scale) stop("singular or ill-conditioned matrix")
    if (pivot != k) {
      rows <- c(k, pivot); revrows <- rev(rows)
      u[rows, ] <- u[revrows, , drop = FALSE]
      p[rows] <- p[revrows]
      if (k > 1L) l[rows, seq_len(k-1L)] <- l[revrows, seq_len(k-1L), drop = FALSE]
    }
    if (k < n) for (i in (k+1L):n) {
      l[i,k] <- u[i,k] / u[k,k]
      u[i,k:n] <- u[i,k:n] - l[i,k] * u[k,k:n]
      u[i,k] <- 0
    }
  }
  list(L = l, U = u, permutation = p)
}
triangular_solve <- function(a, b, lower = FALSE) {
  a <- square_matrix(a); b <- numeric_vector(b)
  n <- nrow(a)
  if (length(b) != n || any(diag(a) == 0)) stop("invalid triangular system")
  x <- numeric(n)
  for (i in if (lower) seq_len(n) else rev(seq_len(n))) {
    known <- if (lower) seq_len(i-1L) else if (i < n) (i+1L):n else integer()
    x[i] <- (b[i] - sum(a[i,known] * x[known])) / a[i,i]
  }
  x
}
linear_solve <- function(a, b, tol = 1e-12) {
  b <- numeric_vector(b); f <- lu_factor(a, tol)
  if (length(b) != nrow(f$L)) stop("incompatible right-hand side")
  triangular_solve(f$U, triangular_solve(f$L, b[f$permutation], TRUE))
}
matrix_inverse <- function(a, tol = 1e-12) {
  f <- lu_factor(a, tol); n <- nrow(a)
  out <- matrix(0, n, n)
  for (j in seq_len(n)) {
    b <- as.numeric(f$permutation == j)
    out[,j] <- triangular_solve(f$U, triangular_solve(f$L, b, TRUE))
  }
  out
}
matrix_logdet <- function(a, tol = 1e-12) {
  f <- lu_factor(a, tol); p <- f$permutation
  inversions <- sum(vapply(seq_along(p), function(i) sum(p[seq_len(i-1L)] > p[i]), integer(1)))
  list(sign = (-1)^inversions * prod(sign(diag(f$U))), logabs = sum(log(abs(diag(f$U)))))
}
# Householder QR for full-column-rank tall or square matrices.
householder_qr <- function(a, tol = 1e-12) {
  a <- numeric_matrix(a); positive_scalar(tol, "tol")
  m <- nrow(a); n <- ncol(a)
  if (m < n) stop("QR requires rows >= columns")
  r <- a; q <- diag(m); scale <- max(abs(a))
  for (k in seq_len(n)) {
    rows <- k:m; x <- r[rows,k]
    s <- max(abs(x))
    if (s == 0 || s <= tol * scale) stop("rank-deficient design")
    v <- x/s; v[1] <- v[1] + if (v[1] >= 0) sqrt(sum(v*v)) else -sqrt(sum(v*v))
    v <- v / sqrt(sum(v*v))
    block <- r[rows,k:n,drop=FALSE]
    r[rows,k:n] <- block - 2 * v %*% (t(v) %*% block)
    qb <- q[,rows,drop=FALSE]
    q[,rows] <- qb - 2 * (qb %*% v) %*% t(v)
    if (k < m) r[(k+1L):m,k] <- 0
  }
  list(Q = q[,seq_len(n),drop=FALSE], R = r[seq_len(n),,drop=FALSE])
}
cholesky_factor <- function(a, tol = 1e-12) {
  a <- square_matrix(a); positive_scalar(tol, "tol")
  n <- nrow(a); scale <- max(abs(a))
  if (max(abs(a-t(a))) > tol*scale) stop("matrix must be symmetric")
  l <- matrix(0,n,n)
  for (i in seq_len(n)) {
    prev <- seq_len(i-1L)
    d <- a[i,i] - sum(l[i,prev]^2)
    if (d <= tol*scale) stop("matrix must be positive definite")
    l[i,i] <- sqrt(d)
    if (i < n) for (j in (i+1L):n)
      l[j,i] <- (a[j,i] - sum(l[j,prev]*l[i,prev])) / l[i,i]
  }
  l
}
