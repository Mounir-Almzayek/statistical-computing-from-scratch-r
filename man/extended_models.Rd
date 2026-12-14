\name{logistic_probability}
\alias{logistic_probability}
\alias{fit_logistic}
\alias{bayesian_linear}
\alias{sample_bayesian_linear}
\title{Extended models routines}
\description{Explicit numerical and statistical algorithms using base R primitives.}
\usage{
logistic_probability(eta)
fit_logistic(x,y,intercept=TRUE,tol=1e-8,max_iter=100L)
bayesian_linear(x,y,prior_mean,prior_covariance,shape=1,rate=1)
sample_bayesian_linear(posterior,n=1000L)
}
\arguments{
\item{eta}{Numeric linear predictor.}
\item{x}{Numeric observations or predictor matrix, as required by the routine; for density and CDF routines, numeric evaluation points.}
\item{y}{Numeric response vector.}
\item{intercept}{Whether to include an intercept column.}
\item{tol}{Positive numerical or convergence tolerance.}
\item{max_iter}{Maximum number of iterations.}
\item{prior_mean}{Prior coefficient mean vector.}
\item{prior_covariance}{Positive-definite prior covariance multiplier.}
\item{shape}{Positive gamma or inverse-gamma shape.}
\item{rate}{Positive gamma or inverse-gamma rate.}
\item{posterior}{Posterior list from the corresponding regression or beta-binomial routine.}
\item{n}{Positive integer number of draws.}
}
\details{
\code{logistic_probability}: Evaluate the inverse logit without exponential overflow.

\code{fit_logistic}: Fit binary logistic regression via IRLS with step halving; rejects near separation.

\code{bayesian_linear}: Compute the normal-inverse-gamma conjugate posterior for a supplied design matrix.

\code{sample_bayesian_linear}: Draw independent coefficients and variance from the conjugate posterior.
}
\value{A numeric vector, matrix, array, scalar or named list depending on the routine, as described above.}
\seealso{\code{\link{scratchstats}}}
