set.seed(2026); suppressMessages(library(data.table)); options(width=170); r<-readRDS("test.rds"); A<-r$A; s<-r$sig
cat("righe FDR<0.05 in tabella:",nrow(A[testato==TRUE&FDR<.05]),"| nel grafico 1:",nrow(s),"| geni unici:",uniqueN(s$gene),"\n"); s[,x:=fifelse(cromosoma%in%c("X","Y"),cromosoma,"altri")]; print(s[,.(righe=.N,geni_unici=uniqueN(gene)),by=x])
for(k in c("Y","X")) {u<-s[x==k,.N,by=gene][order(-N)]; cat(k,paste0(u$gene,"(",u$N,")",collapse=", "),"\n")}
A[,sex:=cromosoma%in%c("X","Y")]; cat("cromosoma ignoto tra i testati:",uniqueN(A[testato==TRUE&is.na(cromosoma),gene]),"\n")
print(A[testato==TRUE&sex==TRUE,.(testati_XY=.N,X=sum(cromosoma=="X"),Y=sum(cromosoma=="Y"),X_sig=sum(cromosoma=="X"&FDR<.05),Y_sig=sum(cromosoma=="Y"&FDR<.05)),by=.(insieme,studio)])
print(A[testato==TRUE&sex==FALSE,.(testati=.N,p05=sum(p<.05),alti_F=sum(p<.05&SMD>0),alti_M=sum(p<.05&SMD<0),pct=round(100*mean(p<.05),1),attesi_caso=round(.05*.N)),by=.(insieme,studio)])
