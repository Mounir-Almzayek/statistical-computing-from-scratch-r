\name{sample_covariance}
\alias{sample_covariance}
\alias{sample_correlation}
\alias{mahalanobis_squared}
\alias{sample_multinomial}
\alias{sample_wishart}
\title{Multivariate routines}
\description{Explicit numerical and statistical algorithms using base R primitives.}
\usage{
sample_covariance(x)
sample_correlation(x)
mahalanobis_squared(x,center,covariance)
sample_multinomial(n,size,probability)
sample_wishart(n,df,scale)
}
\arguments{
\item{x}{Numeric observations or predictor matrix, as required by the routine; for density and CDF routines, numeric evaluation points.}
\item{center}{Numeric center vector.}
\item{covariance}{Symmetric positive-definite covariance matrix or covariance shape.}
\item{n}{Positive integer number of draws.}
\item{size}{Nonnegative number of categorical trials per sample.}
\item{probability}{Nonnegative categorical probabilities or relative weights.}
\item{df}{Positive degrees of freedom; Wishart requires greater than dimension minus one.}
\item{scale}{Positive-definite Wishart scale matrix; for PCA, whether to standardize predictors.}
}
\details{
\code{sample_covariance}: Compute sample covariance with denominator n minus one.

\code{sample_correlation}: Compute sample correlation from covariance and marginal scales.

\code{mahalanobis_squared}: Compute squared Mahalanobis distance for each row by triangular whitening.

\code{sample_multinomial}: Generate rows of multinomial counts.

\code{sample_wishart}: Generate a three-dimensional array of Wishart matrices using Bartlett factorization.
}
\value{A numeric vector, matrix, array, scalar or named list depending on the routine, as described above.}
\seealso{\code{\link{scratchstats}}}
