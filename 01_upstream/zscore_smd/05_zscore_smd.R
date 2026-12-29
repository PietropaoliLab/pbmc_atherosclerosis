# 05 - Z-score per gene e individuo, separati per studio e per gruppo (malati / controlli); poi SMD (g di Hedges) F - M sugli Z-score
# Nessun soggetto escluso. Nessuna meta-analisi. Malati e controlli non entrano mai nello stesso calcolo.
set.seed(2026); suppressMessages({library(limma);library(data.table)}); options(width=170)
x <- readRDS("../matrici_5_studi/matrici_5_studi.rds"); S <- x$campioni; S$insieme <- ifelse(S$gruppo=="Malato","malati","controlli"); stopifnot(nrow(S)==228,all(S$sesso_genetico%in%c("F","M")))
J <- function(m) exp(lgamma(m/2)-lgamma((m-1)/2)-log(sqrt(m/2)))   # correzione di Hedges
Z <- list(); SMD <- list(); IND <- list(); LOG <- list(); ESP <- list()
for(g in c("malati","controlli")) for(s in names(x$espressione)) {
  k <- S[S$studio==s&S$insieme==g,]; E <- x$espressione[[s]][,k$campione]; n <- ncol(E); F1 <- as.numeric(k$sesso_genetico=="F"); nF <- sum(F1); nM <- n-nF
  # covariate tecniche dello studio (fisse) e, per i controlli di GSE250283, stato sano/diabetico
  B <- NULL; if(s%in%c("GSE27034","GSE250283")) { b <- factor(k$set_originale); if(nlevels(b)>1) B <- cbind(B,serie=as.numeric(b==levels(b)[2])) }
  if(s=="GSE250283"&g=="controlli") B <- cbind(B,sano=as.numeric(k$gruppo=="Sano senza diabete"))
  te <- if(is.null(B)) "nessuna" else paste(colnames(B),collapse=" + ")
  if(!is.null(B)) { X <- cbind(1,if(nF>0&nM>0) F1,B); stopifnot(qr(X)$rank==ncol(X)); be <- solve(crossprod(X),t(E%*%X)); ib <- (ncol(X)-ncol(B)+1):ncol(X); Bc <- sweep(B,2,colMeans(B)); C <- E-t(Bc%*%be[ib,,drop=FALSE]) } else C <- E
  if(s=="GSE23746") { ch <- factor(k$lotto); r <- duplicateCorrelation(E,matrix(1,n,1),block=ch)$consensus.correlation; mu <- rowMeans(E); m <- sapply(levels(ch),function(l) rowMeans(E[,ch==l,drop=FALSE])-mu); nj <- as.numeric(table(ch)); w <- nj*r/(1+(nj-1)*r); C <- E-(m%*%diag(w))[,as.integer(ch)]; te <- sprintf("chip, effetto casuale (correlazione %.2f)",r) }
  sdv <- apply(C,1,sd); ok <- sdv>1e-8; z <- (C-rowMeans(C))/sdv; z[!ok,] <- NA; colnames(z) <- k$campione; stopifnot(max(abs(rowMeans(z[ok,])))<1e-8,max(abs(apply(z[ok,],1,sd)-1))<1e-8)
  Z[[g]][[s]] <- z; an <- x$annotazione[[s]]; ez <- an$entrez[match(rownames(z),an$gene)]
  fwrite(data.table(gene=rownames(z),entrez=ez,round(z,4)),paste0("Z_",g,"_",s,".tsv.gz"),sep="\t")
  # espresso: RNA-seq, almeno 10 letture in un numero di soggetti pari al sesso meno numeroso (minimo 2); microarray: non valutabile dai conteggi, sempre TRUE
  N <- x$conteggi[[s]]; es <- if(is.null(N)) rep(TRUE,nrow(E)) else rowSums(N[rownames(E),k$campione]>=10)>=max(2,min(nF,nM)); ESP[[paste(g,s)]] <- sum(es&ok)
  # individui: ampiezza complessiva degli scostamenti (atteso circa 1)
  zz <- z[ok&es,]; q <- sqrt(colMeans(zz^2)); mx <- (n-1)/sqrt(n); IND[[paste(g,s)]] <- data.table(insieme=g,k[,c("studio","campione","titolo","gruppo","sesso_genetico","eta")],n_soggetti=n,z_massimo_possibile=round(mx,2),geni=nrow(zz),ampiezza_z=round(q,3),pct_geni_z_oltre_2=round(100*colMeans(abs(zz)>2),2),pct_geni_z_oltre_3=round(100*colMeans(abs(zz)>3),2),nota=k$nota)
  if(nF>0&nM>0) { Xf <- cbind(1,F1,B); df <- n-ncol(Xf); cc <- solve(crossprod(Xf))[2,2]
    d0 <- rowMeans(z[,F1==1,drop=FALSE])-rowMeans(z[,F1==0,drop=FALSE]); rss <- rowSums((z[,F1==1,drop=FALSE]-rowMeans(z[,F1==1,drop=FALSE]))^2)+rowSums((z[,F1==0]-rowMeans(z[,F1==0]))^2); sp <- sqrt(rss/df); sp[sp<1e-8] <- NA
    gg <- J(df)*d0/sp; v <- J(df)^2*(df/(df-2))*(cc+(d0/sp)^2)-(gg)^2; v <- pmax(v,cc*0+J(df)^2*cc)
    # controprova: stessa SMD dai valori log2 con modello lineare completo
    fit <- lmFit(E,Xf); g2 <- J(df)*fit$coefficients[,2]/fit$sigma; cat(g,s,"differenza massima SMD da Z e da log2:",signif(max(abs(gg-g2),na.rm=TRUE),2),"\n")
    SMD[[paste(g,s)]] <- data.table(insieme=g,studio=s,gene=rownames(z),entrez=ez,espresso=es,n_F=nF,n_M=nM,media_z_F=round(rowMeans(z[,F1==1,drop=FALSE]),4),media_z_M=round(rowMeans(z[,F1==0]),4),SMD=round(gg,4),SE=round(sqrt(v),4),gl=df) } else SMD[[paste(g,s)]] <- data.table(insieme=g,studio=s,gene=rownames(z),entrez=ez,espresso=es,n_F=nF,n_M=nM,media_z_F=NA_real_,media_z_M=round(rowMeans(z),4),SMD=NA_real_,SE=NA_real_,gl=NA_integer_)
  LOG[[paste(g,s)]] <- data.table(insieme=g,studio=s,F=nF,M=nM,geni_con_z=sum(ok),geni_espressi=sum(ok&es),geni_senza_variazione=sum(!ok),correzione=te,z_max=round(mx,2)) }
L <- rbindlist(LOG); print(L); IND <- rbindlist(IND); stopifnot(nrow(IND)==228,!anyDuplicated(IND$campione)); fwrite(IND,"individui_228.csv"); A <- rbindlist(SMD)
for(g in c("malati","controlli")) { a <- A[insieme==g]; fwrite(a[,!"insieme"],paste0("SMD_FvsM_",g,"_lungo.tsv.gz"),sep="\t"); w <- dcast(a,gene+entrez~studio,value.var=c("SMD","SE","espresso")); fwrite(w,paste0("SMD_FvsM_",g,".csv.gz")) }
saveRDS(list(Z=Z,SMD=A,individui=IND,riepilogo=L),"zscore_smd.rds"); fwrite(L,"riepilogo.csv")
q <- A[gene%in%c("XIST","KDM6A","ZFX","RPS4Y1","DDX3Y","KDM5D")&studio!="GSE23746"]; print(dcast(q,insieme+gene~studio,value.var="SMD"))
print(A[!is.na(SMD)&espresso==TRUE,.(oltre5=sum(abs(SMD)>5),geni=.N,SMD_mediana=round(median(SMD),3),SD=round(sd(SMD),2),SE_mediano=round(median(SE),2)),by=.(insieme,studio)])
print(IND[order(-ampiezza_z)][1:14,.(insieme,studio,campione,titolo,sesso_genetico,ampiezza_z,pct_geni_z_oltre_2)]); print(IND[,.(min=min(ampiezza_z),mediana=median(ampiezza_z),max=max(ampiezza_z)),by=.(insieme,studio)])
writeLines(capture.output(sessionInfo()),"sessionInfo.txt")
