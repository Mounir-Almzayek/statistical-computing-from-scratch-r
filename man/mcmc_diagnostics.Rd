\name{gibbs_regression}
\alias{gibbs_regression}
\alias{split_rhat}
\alias{effective_sample_size}
\alias{pointwise_log_likelihood}
\alias{waic}
\alias{posterior_predictive}
\title{Mcmc diagnostics routines}
\description{Explicit numerical and statistical algorithms using base R primitives.}
\usage{
gibbs_regression(x,y,prior_sd,shape=1,rate=1,draws=2000L,burn=500L)
split_rhat(chains)
effective_sample_size(samples,max_lag=NULL)
pointwise_log_likelihood(x,y,posterior)
waic(log_likelihood)
posterior_predictive(x,posterior)
}
\arguments{
\item{x}{Numeric observations or predictor matrix, as required by the routine; for density and CDF routines, numeric evaluation points.}
\item{y}{Numeric response vector.}
\item{prior_sd}{Positive prior standard deviations, one per coefficient.}
\item{shape}{Positive gamma or inverse-gamma shape.}
\item{rate}{Positive gamma or inverse-gamma rate.}
\item{draws}{Positive number of retained draws.}
\item{burn}{Nonnegative burn-in length.}
\item{chains}{Numeric matrix with draws in rows and chains in columns.}
\item{samples}{Numeric sample vector.}
\item{max_lag}{Maximum lag for autocorrelation estimation or NULL for default.}
\item{posterior}{Posterior list from the corresponding regression or beta-binomial routine.}
\item{log_likelihood}{Finite numeric matrix with posterior draws in rows and observations in columns.}
}
\details{
\code{gibbs_regression}: Simulate independent-normal-prior Gaussian regression by Gibbs sampling.

\code{split_rhat}: Calculate classical split R-hat from columns representing chains.

\code{effective_sample_size}: Estimate single-chain ESS from truncated positive paired autocorrelations.

\code{pointwise_log_likelihood}: Return posterior draws by observations log-likelihood matrix.

\code{waic}: Calculate WAIC, effective parameter count and pointwise contributions.

\code{posterior_predictive}: Generate replicated Gaussian observations from posterior coefficient and variance draws.
}
\value{A numeric vector, matrix, array, scalar or named list depending on the routine, as described above.}
\seealso{\code{\link{scratchstats}}}
