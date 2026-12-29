# 04 - Decisioni del responsabile dello studio (26 dicembre 2026)
set.seed(2026); x<-readRDS("matrici_5_studi.rds"); S<-x$campioni
t3<-S$campione%in%c("GSM585980","GSM586008","GSM586028"); stopifnot(sum(t3)==3)
S$sesso_genetico[t3]<-"M"; S$nota[t3]<-"segnale Y debole; M come da autori, decisione del responsabile"
x$campioni<-S; saveRDS(x,"matrici_5_studi.rds"); data.table::fwrite(S,"campioni_228.csv")
stopifnot(nrow(S)==228,!any(S$sesso_genetico=="incerto"),all(sapply(names(x$espressione),function(s) identical(colnames(x$espressione[[s]]),S$campione[S$studio==s]))))
print(table(S$studio,paste(S$gruppo,S$sesso_genetico)))
