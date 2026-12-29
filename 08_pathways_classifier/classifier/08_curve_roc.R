# 08 - Curve ROC per la figura: ripete solo i modelli principali degli script 02 e 04 (stessi semi, stessi flussi casuali) e salva le predizioni.
# Le AUC devono coincidere con 02_auc.csv e 04_esterna.csv.
A0 <- "."; source("f.R")
G <- list(placca=pl==1,senza=pl==0,tutti=rep(TRUE,length(y))); J <- rbind(CJ(g=names(G),t="en",r=1:10),CJ(g=names(G),t=c("ridge","rf","xgb"),r=1:3),CJ(g=names(G),t=c("gene1","no20","nopar","noeta","eta"),r=1:10)); J <- J[order(match(t,c("xgb","ridge","rf")))]
P <- par(nrow(J),function(i) { if(J$t[i]!="en") return(0); k <- G[[J$g[i]]]; oof(X[k,],y[k],chip[k],"en") })
int <- lapply(names(G),function(n) list(y=y[G[[n]]],S=do.call(cbind,P[J[,which(g==n&t=="en")]]))); names(int) <- names(G)
g <- intersect(colnames(X),rownames(I$E)); zs <- function(m) scale(m)[,]; B <- zs(t(I$E[g,])); yi <- I$f; Xg <- X[,g]
fitp <- function(k) { a <- Xg[k,]; en(zs(a),y[k],B,chip[k],.5)$p }
est <- lapply(list(placca=which(pl==1),senza=which(pl==0),tutti=seq_along(y)),function(k) list(y=yi,S=do.call(cbind,par(12,function(i) fitp(k)))))
a <- fread(file.path(A0,"02_auc.csv"))[t=="en"]; b <- fread(file.path(A0,"04_esterna.csv"))
for(n in names(G)) { u <- ic(int[[n]]$y,int[[n]]$S)[1]; v <- ic(est[[n]]$y,est[[n]]$S)[1]; cat(n,"interna",u,"salvata",a[g==n,AUC],"| esterna",v,"salvata",b[modello==n,AUC],"\n"); stopifnot(abs(u-a[g==n,AUC])<1e-6,abs(v-b[modello==n,AUC])<1e-6) }
# curva: sensibilita media delle ripetizioni a ogni valore di 1 - specificita
gr <- seq(0,1,.0025); cu <- function(q) rowMeans(apply(q$S,2,function(p) { r <- roc(q$y,p,levels=0:1,direction="<",quiet=TRUE); approx(1-rev(r$specificities),rev(r$sensitivities),gr,ties=max,rule=2)$y }))
O <- rbind(rbindlist(lapply(names(int),function(n) data.table(prova="MESA",modello=n,fpr=gr,tpr=cu(int[[n]])))),rbindlist(lapply(names(est),function(n) data.table(prova="ImmVar",modello=n,fpr=gr,tpr=cu(est[[n]]))))); fwrite(O,"08_curve_roc.csv"); capture.output(sessionInfo(),file="sessionInfo_08.txt"); cat("FINE\n")
