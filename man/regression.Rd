\name{fit_ols}
\alias{fit_ols}
\alias{predict_ols}
\alias{vif_scores}
\title{Regression routines}
\description{Explicit numerical and statistical algorithms using base R primitives.}
\usage{
fit_ols(x, y, intercept = TRUE, tol = 1e-12)
predict_ols(model, x)
vif_scores(x)
}
\arguments{
\item{x}{Numeric observations or predictor matrix, as required by the routine; for density and CDF routines, numeric evaluation points.}
\item{y}{Numeric response vector.}
\item{intercept}{Whether to include an intercept column.}
\item{tol}{Positive numerical or convergence tolerance.}
\item{model}{Fitted model returned by the corresponding fit function.}
}
\details{
\code{fit_ols}: Fit a full-rank multiple linear regression via Householder QR; returns coefficients, residuals, standard errors and influence diagnostics.

\code{predict_ols}: Predict responses from a fitted OLS model.

\code{vif_scores}: Calculate variance inflation factors via auxiliary regressions.
}
\value{A numeric vector, matrix, array, scalar or named list depending on the routine, as described above.}
\seealso{\code{\link{scratchstats}}}
