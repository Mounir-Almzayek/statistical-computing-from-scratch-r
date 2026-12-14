# Public R datasets; no download or external packages.
source("load.R")
dir.create("output",showWarnings=FALSE)
data <- datasets::mtcars
x <- as.matrix(data[,c("wt","hp","disp")]); y <- data$mpg
set.seed(17); train <- sort(sample(seq_len(nrow(x)),24)); test <- setdiff(seq_len(nrow(x)),train)
models <- list(ols=fit_ols(x[train,,drop=FALSE],y[train]),
               ridge=fit_ridge(x[train,,drop=FALSE],y[train],.1),
               lasso=fit_lasso(x[train,,drop=FALSE],y[train],.1))
pred <- cbind(ols=predict_ols(models$ols,x[test,,drop=FALSE]),
              ridge=predict_penalized(models$ridge,x[test,,drop=FALSE]),
              lasso=predict_penalized(models$lasso,x[test,,drop=FALSE]))
scores <- data.frame(model=colnames(pred),rmse=sqrt(colMeans((pred-y[test])^2)),
                     mae=colMeans(abs(pred-y[test])))
print(scores); write.csv(scores,"output/mtcars_metrics.csv",row.names=FALSE)
iris_x <- as.matrix(datasets::iris[,1:4]); pca <- fit_pca(iris_x,components=2)
pdf("output/real_data.pdf",width=9,height=7)
par(mfrow=c(2,2))
matplot(y[test],pred,pch=1:3,main="mtcars holdout predictions",xlab="Observed MPG",ylab="Predicted MPG")
abline(0,1,lty=2); legend("topleft",colnames(pred),pch=1:3,col=1:3,bty="n")
barplot(scores$rmse,names.arg=scores$model,main="Holdout RMSE",ylab="MPG")
plot(pca$scores,col=as.integer(datasets::iris$Species),pch=19,main="Iris PCA",xlab="PC1",ylab="PC2")
barplot(pca$explained_ratio,names.arg=c("PC1","PC2"),main="Explained variance")
dev.off()

# Compare Bayesian specifications on the same observations with identical likelihood units.
# Full-data WAIC is an internal predictive estimate, not the held-out MPG score above.
set.seed(18)
base_design <- cbind(1,scale(x[,1,drop=FALSE]))
full_design <- cbind(1,scale(x))
compare <- function(design) {
  posterior <- bayesian_linear(design,y,rep(0,ncol(design)),diag(10,ncol(design)))
  draws <- sample_bayesian_linear(posterior,4000)
  waic(pointwise_log_likelihood(design,y,draws))
}
base_waic <- compare(base_design); full_waic <- compare(full_design)
comparison <- data.frame(model=c("weight_only","weight_hp_disp"),
  waic=c(base_waic$waic,full_waic$waic),
  effective_parameters=c(base_waic$effective_parameters,full_waic$effective_parameters),
  flagged_observations=c(length(base_waic$high_variance_points),length(full_waic$high_variance_points)))
comparison$delta_waic <- comparison$waic-min(comparison$waic)
print(comparison); write.csv(comparison,"output/waic_comparison.csv",row.names=FALSE)
