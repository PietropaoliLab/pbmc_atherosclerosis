suppressMessages({library(glmnet);library(pROC);library(ranger);library(xgboost);library(parallel);library(data.table)}); SEED <- 2026
D <- readRDS("dati.rds"); M <- D$MESA; I <- D$ImmVar; X <- t(M$E); y <- M$f; pl <- M$placca; chip <- M$chip
std <- function(A,B) { m <- colMeans(A); s <- sqrt(colMeans(sweep(A,2,m)^2)); k <- s>1e-6; list(a=sweep(sweep(A[,k],2,m[k]),2,s[k],"/"),b=sweep(sweep(B[,k,drop=FALSE],2,m[k]),2,s[k],"/")) }
parti <- function(g,k=10) { u <- unique(g); z <- sample(rep_len(1:k,length(u))); z[match(g,u)] }
en <- function(a,ya,b,ga,alpha=.5,k=5) { fo <- parti(ga,k); m <- cv.glmnet(a,ya,family="binomial",alpha=alpha,foldid=fo,standardize=FALSE,nlambda=50,lambda.min.ratio=.05); list(p=as.vector(predict(m,b,s="lambda.min")),m=m) }
tt <- function(a,ya) { n1 <- sum(ya); n0 <- sum(!ya); m1 <- colMeans(a[ya==1,]); m0 <- colMeans(a[ya==0,]); v <- (colSums(sweep(a[ya==1,],2,m1)^2)+colSums(sweep(a[ya==0,],2,m0)^2))/(n1+n0-2); (m1-m0)/sqrt(v*(1/n1+1/n0)) }
mod <- function(tipo,a,ya,b,ga) switch(tipo,
 en=en(a,ya,b,ga)$p, ridge=en(a,ya,b,ga,0)$p,
 no20={ k <- order(-abs(tt(a,ya)))[-(1:20)]; en(a[,k],ya,b[,k],ga)$p },
 rf=qlogis(pmin(.999,pmax(.001,predict(ranger(x=a,y=factor(ya),num.trees=1000,probability=TRUE,num.threads=1,seed=sample.int(1e6,1)),b,num.threads=1)$predictions[,"1"]))),
 xgb={ m <- xgb.train(list(objective="binary:logistic",eta=.05,max_depth=3,subsample=.8,colsample_bytree=.1,nthread=1,tree_method="hist",max_bin=32,seed=sample.int(1e6,1)),xgb.DMatrix(a,label=ya),nrounds=200); qlogis(predict(m,xgb.DMatrix(b))) },
 gene1={ j <- which.max(abs(tt(a,ya))); g <- glm(ya~a[,j],family=binomial); coef(g)[1]+coef(g)[2]*b[,j] })
oof <- function(X,y,g,tipo="en",k=10) { fo <- parti(g,k); p <- numeric(length(y)); for(i in 1:k) { v <- fo==i; s <- std(X[!v,],X[v,,drop=FALSE]); p[v] <- mod(tipo,s$a,y[!v],s$b,g[!v]) }; p }
A <- function(y,p) { r <- rank(p); n1 <- sum(y); n0 <- length(y)-n1; (sum(r[y==1])-n1*(n1+1)/2)/n1/n0 }
par <- function(n,f) { RNGkind("L'Ecuyer-CMRG"); set.seed(SEED); r <- mclapply(1:n,f,mc.cores=as.integer(Sys.getenv("NC","4")),mc.preschedule=FALSE); stopifnot(length(r)==n,!sapply(r,inherits,"try-error"),!sapply(r,is.null)); r }
ic <- function(y,P) { a <- apply(P,2,function(p) A(y,p)); v <- mean(apply(P,2,function(p) var(roc(y,p,levels=0:1,direction="<",quiet=TRUE)))); c(AUC=mean(a),inf=mean(a)-1.96*sqrt(v),sup=min(1,mean(a)+1.96*sqrt(v)),se=sqrt(v)) }
