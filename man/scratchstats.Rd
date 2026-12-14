\name{scratchstats}
\alias{scratchstats}
\title{Statistical Computing from Scratch}
\description{Educational base R routines for numerical linear algebra, regression, probability, multivariate analysis and Bayesian computation.}
\details{See the repository README and mathematical methods documentation for algorithms, conventions, examples and limitations. The matrix routines accept finite numeric matrices, regression routines accept a predictor matrix and response vector, and simulation routines accept positive parameters and explicit sample sizes. Results are returned as numeric vectors, matrices or named lists. These routines are intended for learning and moderate-sized problems.}
\examples{
x <- matrix(c(1,2,3,4,5,6), ncol=1)
y <- c(2,4,5,8,9,13)
fit_ols(x,y)$coefficients
beta_binomial(7,10,2,2)
}
