# 06 - Test F vs M sugli Z-score, gene per gene, in ogni studio: p non corretta, FDR (Benjamini-Hochberg entro studio e gruppo), IC95% della SMD (t non centrale)
set.seed(2026); suppressMessages(library(data.table)); options(width=170)
r <- readRDS("zscore_smd.rds"); A <- r$SMD; x <- readRDS("../matrici_5_studi/matrici_5_studi.rds"); S <- x$campioni
J <- function(m) exp(lgamma(m/2)-lgamma((m-1)/2)-log(sqrt(m/2)))
# fattore c del modello (varianza non scalata del coefficiente F), stesso modello delle SMD
cf <- function(g,s){k<-S[S$studio==s&(S$gruppo=="Malato")==(g=="malati"),];X<-cbind(1,k$sesso_genetico=="F");if(s%in%c("GSE27034","GSE250283"))X<-cbind(X,as.numeric(factor(k$set_originale))-1);if(s=="GSE250283"&g=="controlli")X<-cbind(X,k$gruppo=="Sano senza diabete");c(solve(crossprod(X))[2,2],nrow(X)-ncol(X))}
A <- A[!is.na(SMD)]; A[,c("cc","gl2"):=as.list(cf(insieme[1],studio[1])),by=.(insieme,studio)]; stopifnot(all(A$gl==A$gl2)); A[,t:=(SMD/J(gl))/sqrt(cc)]; A[,p:=2*pt(-abs(t),gl)]
A[,testato:=espresso]; A[testato==TRUE,FDR:=p.adjust(p,"BH"),by=.(insieme,studio)]
nc <- function(t,df,q) { f<-function(n) suppressWarnings(pt(t,df,ncp=n))-q; a<-t-8-2*abs(t)/sqrt(df)*3; b<-t+8+2*abs(t)/sqrt(df)*3; tryCatch(uniroot(f,c(a,b),tol=1e-6,extendInt="yes")$root,error=function(e) NA_real_) }
sig <- A[FDR<.05]; sig[,IC_inf:=mapply(function(t,d,c) nc(t,d,.975)*sqrt(c)*J(d),t,gl,cc)]; sig[,IC_sup:=mapply(function(t,d,c) nc(t,d,.025)*sqrt(c)*J(d),t,gl,cc)]
library(org.Hs.eg.db); ch <- suppressMessages(AnnotationDbi::mapIds(org.Hs.eg.db,as.character(unique(A$entrez)),"CHR","ENTREZID",multiVals="first")); A[,cromosoma:=ch[as.character(entrez)]]; sig[,cromosoma:=ch[as.character(entrez)]]
print(A[testato==TRUE,.(geni=.N,p05=sum(p<.05),FDR05=sum(FDR<.05,na.rm=TRUE)),by=.(insieme,studio)]); print(sig[order(insieme,studio,p),.(insieme,studio,gene,cromosoma,SMD,IC_inf=round(IC_inf,2),IC_sup=round(IC_sup,2),p=signif(p,2),FDR=signif(FDR,2))],nrows=200)
saveRDS(list(A=A,sig=sig),"test.rds")
