\name{lu_factor}
\alias{lu_factor}
\alias{triangular_solve}
\alias{linear_solve}
\alias{matrix_inverse}
\alias{matrix_logdet}
\alias{householder_qr}
\alias{cholesky_factor}
\title{Linear algebra routines}
\description{Explicit numerical and statistical algorithms using base R primitives.}
\usage{
lu_factor(a, tol = 1e-12)
triangular_solve(a, b, lower = FALSE)
linear_solve(a, b, tol = 1e-12)
matrix_inverse(a, tol = 1e-12)
matrix_logdet(a, tol = 1e-12)
householder_qr(a, tol = 1e-12)
cholesky_factor(a, tol = 1e-12)
}
\arguments{
\item{a}{Numeric matrix; for beta_cdf, positive first shape parameter.}
\item{tol}{Positive numerical or convergence tolerance.}
\item{b}{Right-hand side vector; for beta_cdf, positive second shape parameter.}
\item{lower}{Whether the supplied triangular matrix is lower triangular.}
}
\details{
\code{lu_factor}: Factor a square matrix with partial row pivoting; returns L, U and row permutation such that A[permutation,] = L U.

\code{triangular_solve}: Solve a triangular system by forward or backward substitution.

\code{linear_solve}: Solve a square linear system using pivoted LU.

\code{matrix_inverse}: Invert a nonsingular square matrix via repeated triangular solves.

\code{matrix_logdet}: Return determinant sign and logarithm of absolute determinant.

\code{householder_qr}: Compute thin Householder QR for a full-column-rank design.

\code{cholesky_factor}: Return lower-triangular Cholesky factor L satisfying A = L L'.
}
\value{A numeric vector, matrix, array, scalar or named list depending on the routine, as described above.}
\seealso{\code{\link{scratchstats}}}
