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
