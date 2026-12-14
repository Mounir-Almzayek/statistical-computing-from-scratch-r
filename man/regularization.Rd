\name{fit_penalized}
\alias{fit_penalized}
\alias{fit_ridge}
\alias{fit_lasso}
\alias{predict_penalized}
\alias{fit_pca}
\alias{transform_pca}
\title{Regularization routines}
\description{Explicit numerical and statistical algorithms using base R primitives.}
\usage{
fit_penalized(x,y,lambda,alpha=1,tol=1e-8,max_iter=10000L)
fit_ridge(x,y,lambda,tol=1e-8,max_iter=10000L)
fit_lasso(x,y,lambda,tol=1e-8,max_iter=10000L)
predict_penalized(model,x)
fit_pca(x,scale=TRUE,components=NULL,tol=1e-12)
transform_pca(model,x)
}
\arguments{
\item{x}{Numeric observations or predictor matrix, as required by the routine; for density and CDF routines, numeric evaluation points.}
\item{y}{Numeric response vector.}
\item{lambda}{Positive penalty strength on standardized coefficients.}
\item{alpha}{Positive shape parameter or vector for distributions; elastic-net mixing fraction in [0,1] for fit_penalized.}
\item{tol}{Positive numerical or convergence tolerance.}
\item{max_iter}{Maximum number of iterations.}
\item{model}{Fitted model returned by the corresponding fit function.}
\item{scale}{Positive-definite Wishart scale matrix; for PCA, whether to standardize predictors.}
\item{components}{Number of retained components or NULL for all nonzero components.}
}
\details{
\code{fit_penalized}: Fit elastic net with population-scaled predictors and KKT convergence.

\code{fit_ridge}: Fit ridge regression on standardized predictors with unpenalized intercept.

\code{fit_lasso}: Fit lasso regression on standardized predictors with unpenalized intercept.

\code{predict_penalized}: Predict on original predictor scales.

\code{fit_pca}: Compute PCA scores, loadings and explained variance via compact SVD.

\code{transform_pca}: Project new observations using training centering, scaling and loadings.
}
\value{A numeric vector, matrix, array, scalar or named list depending on the routine, as described above.}
\seealso{\code{\link{scratchstats}}}
