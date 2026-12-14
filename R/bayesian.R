# Exact conjugate update; credible intervals approximated via posterior draws.
beta_binomial <- function(successes, trials, alpha=1, beta=1) {
  trials <- count_scalar(trials,"trials",0L)
  successes <- count_scalar(successes,"successes",0L)
  if (successes>trials) stop("successes cannot exceed trials")
  positive_scalar(alpha,"alpha"); positive_scalar(beta,"beta")
  a <- alpha+successes; b <- beta+trials-successes
  list(alpha=a,beta=b,mean=a/(a+b),variance=a*b/((a+b)^2*(a+b+1)),
    mode=if (a>1 && b>1) (a-1)/(a+b-2) else NA_real_)
}
sample_beta_posterior <- function(posterior, n=10000L) {
  a <- sample_gamma(n,posterior$alpha); b <- sample_gamma(n,posterior$beta)
  if (any(a+b<=0 | !is.finite(a+b))) stop("invalid gamma draw total")
  a/(a+b)
}
empirical_interval <- function(samples, level=0.95) {
  samples <- sort(numeric_vector(samples)); positive_scalar(level,"level")
  if (level>=1) stop("level must be below one")
  p <- c((1-level)/2,(1+level)/2)
  h <- 1+(length(samples)-1)*p; lo <- floor(h); hi <- ceiling(h)
  samples[lo]+(h-lo)*(samples[hi]-samples[lo])
}
# Random-walk Metropolis with log-density target; scalar state.
metropolis <- function(log_target, initial, draws=10000L, burn=1000L, proposal_sd=1) {
  if (!is.function(log_target)) stop("log_target must be a function")
  initial <- numeric_vector(initial); if (length(initial)!=1L) stop("scalar state required")
  draws <- count_scalar(draws); burn <- count_scalar(burn,"burn",0L)
  positive_scalar(proposal_sd,"proposal_sd")
  state <- initial; lp <- log_target(state)
  if (length(lp)!=1L || !is.finite(lp)) stop("initial log density must be finite")
  out <- numeric(draws); accepted <- 0
  for (i in seq_len(as.double(draws)+burn)) {
    candidate <- state+rnorm(1,sd=proposal_sd); cp <- log_target(candidate)
    if (length(cp)!=1L || is.na(cp) || cp==Inf) stop("invalid target log density")
    if (log(runif(1)) < cp-lp) { state <- candidate; lp <- cp; if (i>burn) accepted <- accepted+1 }
    if (i>burn) out[i-burn] <- state
  }
  list(samples=out,acceptance_rate=accepted/draws)
}
