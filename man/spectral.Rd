\name{symmetric_eigen}
\alias{symmetric_eigen}
\alias{compact_svd}
\alias{matrix_rank}
\title{Spectral routines}
\description{Explicit numerical and statistical algorithms using base R primitives.}
\usage{
symmetric_eigen(a,tol=1e-12,max_sweeps=100L)
compact_svd(a,tol=1e-12,max_sweeps=100L)
matrix_rank(a,tol=1e-12)
}
\arguments{
\item{a}{Numeric matrix; for beta_cdf, positive first shape parameter.}
\item{tol}{Positive numerical or convergence tolerance.}
\item{max_sweeps}{Maximum number of Jacobi sweeps.}
}
\details{
\code{symmetric_eigen}: Compute real symmetric eigenpairs by Jacobi rotations.

\code{compact_svd}: Return retained singular values and left/right singular vectors via one-sided Jacobi rotations.

\code{matrix_rank}: Estimate numerical rank using retained singular triplets.
}
\value{A numeric vector, matrix, array, scalar or named list depending on the routine, as described above.}
\seealso{\code{\link{scratchstats}}}
