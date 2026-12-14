\name{log_gamma_scratch}
\alias{log_gamma_scratch}
\alias{normal_density}
\alias{beta_density}
\alias{sample_gamma}
\alias{sample_dirichlet}
\alias{sample_mvn}
\title{Probability routines}
\description{Explicit numerical and statistical algorithms using base R primitives.}
\usage{
log_gamma_scratch(z)
normal_density(x, mean=0, sd=1, log_scale=FALSE)
beta_density(x, alpha, beta)
sample_gamma(n, shape, rate=1)
sample_dirichlet(n, alpha)
sample_mvn(n, mean, covariance)
}
\arguments{
\item{z}{Positive scalar gamma-function argument.}
\item{x}{Numeric observations or predictor matrix, as required by the routine; for density and CDF routines, numeric evaluation points.}
\item{mean}{Normal location or multivariate mean vector.}
\item{sd}{Positive standard deviation.}
\item{log_scale}{Return log density if true.}
\item{alpha}{Positive shape parameter or vector for distributions; elastic-net mixing fraction in [0,1] for fit_penalized.}
\item{beta}{Positive second beta shape parameter.}
\item{n}{Positive integer number of draws.}
\item{shape}{Positive gamma or inverse-gamma shape.}
\item{rate}{Positive gamma or inverse-gamma rate.}
\item{covariance}{Symmetric positive-definite covariance matrix or covariance shape.}
}
\details{
\code{log_gamma_scratch}: Approximate the logarithm of the gamma function on the positive real axis.

\code{normal_density}: Evaluate normal density or log density.

\code{beta_density}: Evaluate beta density including support boundaries.

\code{sample_gamma}: Generate gamma draws with shape and rate using rejection sampling.

\code{sample_dirichlet}: Generate rows of Dirichlet draws by normalizing independent gamma samples.

\code{sample_mvn}: Generate rows of multivariate normal draws using Cholesky transformation.
}
\value{A numeric vector, matrix, array, scalar or named list depending on the routine, as described above.}
\seealso{\code{\link{scratchstats}}}
