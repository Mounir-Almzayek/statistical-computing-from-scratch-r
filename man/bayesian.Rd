\name{beta_binomial}
\alias{beta_binomial}
\alias{sample_beta_posterior}
\alias{empirical_interval}
\alias{metropolis}
\title{Bayesian routines}
\description{Explicit numerical and statistical algorithms using base R primitives.}
\usage{
beta_binomial(successes, trials, alpha=1, beta=1)
sample_beta_posterior(posterior, n=10000L)
empirical_interval(samples, level=0.95)
metropolis(log_target, initial, draws=10000L, burn=1000L, proposal_sd=1)
}
\arguments{
\item{successes}{Number of successes.}
\item{trials}{Number of trials.}
\item{alpha}{Positive shape parameter or vector for distributions; elastic-net mixing fraction in [0,1] for fit_penalized.}
\item{beta}{Positive second beta shape parameter.}
\item{posterior}{Posterior list from the corresponding regression or beta-binomial routine.}
\item{n}{Positive integer number of draws.}
\item{samples}{Numeric sample vector.}
\item{level}{Interval probability strictly between zero and one.}
\item{log_target}{Function returning the scalar log target density.}
\item{initial}{Finite scalar initial state.}
\item{draws}{Positive number of retained draws.}
\item{burn}{Nonnegative burn-in length.}
\item{proposal_sd}{Positive proposal standard deviation.}
}
\details{
\code{beta_binomial}: Compute the conjugate beta posterior after binomial observations.

\code{sample_beta_posterior}: Draw samples from a beta-binomial posterior.

\code{empirical_interval}: Compute an equal-tailed interval using linear interpolation of order statistics.

\code{metropolis}: Simulate a scalar random-walk Metropolis chain with burn-in.
}
\value{A numeric vector, matrix, array, scalar or named list depending on the routine, as described above.}
\seealso{\code{\link{scratchstats}}}
