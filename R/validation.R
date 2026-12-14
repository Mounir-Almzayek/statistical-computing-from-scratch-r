# Shared input contracts; all public numerical routines reject non-finite data.
numeric_matrix <- function(x, name = "x") {
  if (!is.matrix(x) || !is.numeric(x) || any(!is.finite(x)) ||
      nrow(x) < 1L || ncol(x) < 1L) stop(name, " must be a nonempty finite numeric matrix")
  x
}
numeric_vector <- function(x, name = "x") {
  if (!is.numeric(x) || !is.null(dim(x)) || !length(x) || any(!is.finite(x)))
    stop(name, " must be a nonempty finite numeric vector")
  x
}
positive_scalar <- function(x, name = "value") {
  if (!is.numeric(x) || length(x) != 1L || !is.finite(x) || x <= 0)
    stop(name, " must be a positive finite scalar")
  x
}
count_scalar <- function(x, name = "count", minimum = 1L) {
  if (!is.numeric(x) || length(x) != 1L || !is.finite(x) ||
      x < minimum || x > .Machine$integer.max || x != floor(x))
    stop(name, " must be an integer >= ", minimum)
  as.integer(x)
}
square_matrix <- function(x) {
  x <- numeric_matrix(x)
  if (nrow(x) != ncol(x)) stop("matrix must be square")
  x
}
