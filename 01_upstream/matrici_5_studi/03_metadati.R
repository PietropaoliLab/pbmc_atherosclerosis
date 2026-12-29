# 03 - Metadati finali: informazioni degli autori (pagina GEO) e note
set.seed(2026); x<-readRDS("matrici_5_studi.rds"); S<-x$campioni
i<-S$studio=="GSE282042"; S$sesso_GEO[i]<-"M"   # GEO, descrizione della serie: tutti uomini
j<-S$campione=="GSM8634831"; S$sesso_genetico[j]<-"M"   # geni Y chiaramente espressi e autori: uomo
S$nota[i&S$sesso_genetico=="F"]<-"autori: uomo; geni: F"; S$nota[j]<-"geni Y presenti, XIST parziale; M per i geni Y; possibile RNA femminile contaminante"
k<-S$studio=="GSE229044"; S$nota[k&S$gruppo=="Malato"]<-"infarto >1 e <4 anni prima, eta <50 anni all evento, statine sospese 2 settimane"; S$nota[k&S$gruppo=="Controllo"]<-"coronarie sane alla TC, aspirina 2 settimane"
S$nota[S$studio=="GSE23746"&S$sesso_genetico=="incerto"]<-"autori: uomo; segnale Y debole"; S$nota[S$campione=="GSM902358"]<-"RNA degradato"; S$nota[S$campione=="GSM7976833"]<-"profilo anomalo, tenuto"; S$nota[j]<-paste0(S$nota[j],"; profilo anomalo, tenuto")
names(S)[names(S)=="coppia"]<-"coppia_da_nome_file"; x$campioni<-S; saveRDS(x,"matrici_5_studi.rds"); data.table::fwrite(S,"campioni_228.csv")
stopifnot(nrow(S)==228); print(table(S$sesso_GEO,S$sesso_genetico,useNA="ifany")); print(table(S$studio,paste(S$gruppo,S$sesso_genetico)))
