\name{fit_gls}
\alias{fit_gls}
\alias{fit_random_intercept}
\title{Mixed models routines}
\description{Explicit numerical and statistical algorithms using base R primitives.}
\usage{
fit_gls(x,y,covariance,intercept=TRUE)
fit_random_intercept(x,y,group,max_ratio=1e4,tol=1e-7)
}
\arguments{
\item{x}{Numeric observations or predictor matrix, as required by the routine; for density and CDF routines, numeric evaluation points.}
\item{y}{Numeric response vector.}
\item{covariance}{Symmetric positive-definite covariance matrix or covariance shape.}
\item{intercept}{Whether to include an intercept column.}
\item{group}{Vector of group identifiers without missing values.}
\item{max_ratio}{Upper bound on random-intercept to residual variance ratio.}
\item{tol}{Positive numerical or convergence tolerance.}
}
\details{
\code{fit_gls}: Fit generalized least squares with known covariance shape using Cholesky whitening.

\code{fit_random_intercept}: Fit Gaussian random-intercept profile ML with bounded variance-ratio search.
}
\value{A numeric vector, matrix, array, scalar or named list depending on the routine, as described above.}
\seealso{\code{\link{scratchstats}}}
