source("load.R")
set.seed(101); dir.create("output",showWarnings=FALSE)
rows <- lapply(c(10,30,60),function(n) {
  a <- matrix(rnorm(n*n),n); a <- a+diag(n,n); b <- rnorm(n)
  elapsed <- function(f) median(replicate(5,system.time(f())[["elapsed"]]))
  ours <- linear_solve(a,b); reference <- solve(a,b)
  data.frame(size=n,algorithm="pivoted LU",scratch_seconds=elapsed(function() linear_solve(a,b)),
    base_seconds=elapsed(function() solve(a,b)),relative_error=sqrt(sum((ours-reference)^2))/sqrt(sum(reference^2)),
    relative_residual=sqrt(sum((as.vector(a%*%ours)-b)^2))/sqrt(sum(b^2)))
})
result <- do.call(rbind,rows); print(result); write.csv(result,"output/benchmark.csv",row.names=FALSE)
