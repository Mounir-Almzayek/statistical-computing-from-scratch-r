# Run from the repository root.
for (file in c("validation","linear_algebra","regression","probability","bayesian","spectral","multivariate","inference","extended_models"))
  source(file.path("R",paste0(file,".R")),local=TRUE)
rm(file)
