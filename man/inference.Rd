\name{beta_cdf}
\alias{beta_cdf}
\alias{student_t_cdf}
\alias{student_t_two_sided}
\alias{student_t_quantile}
\alias{ols_inference}
\title{Inference routines}
\description{Explicit numerical and statistical algorithms using base R primitives.}
\usage{
beta_cdf(x,a,b)
student_t_cdf(x,df)
student_t_two_sided(x,df)
student_t_quantile(p,df,tol=1e-10)
ols_inference(model,level=.95)
}
\arguments{
\item{x}{Numeric observations or predictor matrix, as required by the routine; for density and CDF routines, numeric evaluation points.}
\item{a}{Numeric matrix; for beta_cdf, positive first shape parameter.}
\item{b}{Right-hand side vector; for beta_cdf, positive second shape parameter.}
\item{df}{Positive degrees of freedom; Wishart requires greater than dimension minus one.}
\item{p}{Probabilities strictly between zero and one.}
\item{tol}{Positive numerical or convergence tolerance.}
\item{model}{Fitted model returned by the corresponding fit function.}
\item{level}{Interval probability strictly between zero and one.}
}
\details{
\code{beta_cdf}: Evaluate regularized incomplete beta via continued fraction.

\code{student_t_cdf}: Evaluate Student t cumulative probability.

\code{student_t_two_sided}: Evaluate two-sided Student t tail probability.

\code{student_t_quantile}: Invert Student t tail probability by bracketed bisection.

\code{ols_inference}: Return coefficient estimates, standard errors, t statistics, p-values and confidence intervals.
}
\value{A numeric vector, matrix, array, scalar or named list depending on the routine, as described above.}
\seealso{\code{\link{scratchstats}}}
