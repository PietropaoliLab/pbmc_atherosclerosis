# 01 - Dati: MESA, ImmVar e coorti piccole, stesse regole del manoscritto; solo autosomi. Copia il modello e gli elenchi dalla fase 8
O <- getwd(); WD <- Sys.getenv("PROJECT_ROOT"); C8 <- file.path(WD,"08_pathways_classifier/classifier"); stopifnot(file.copy(file.path(C8,c("04_geni_modello.csv","geniXY.tsv","paraloghi.tsv")),O,overwrite=TRUE))
setwd(file.path(WD,"04_sex_replication/script")); L5 <- readLines("01_replica.R"); L5 <- L5[1:(grep("^PM <- PP\\(MES\\)",L5)-1)]
eval(parse(text=L5)); I <- CO$ImmVar; ps <- m$plaque[mag==sx&!is.na(m$plaque)]
stopifnot(ncol(MES$E)==1071,sum(MES$f)==523,length(ps)==1071,all((ps>=1)==MES$C[,2]))
D <- list(MESA=list(E=MES$E,f=MES$f,eta=MES$C[,1],placca=MES$C[,2],chip=as.character(MES$b)),ImmVar=list(E=I$E,f=I$f,eta=I$C[,1],lotto=as.character(I$st)),cr=cr)
D$CO <- CO; D$S <- S; D$DON <- DON; saveRDS(D,file.path(O,"dati.rds")); d <- D$MESA; cat("\n== MESA\n"); print(table(placca=d$placca,F=d$f)); print(aggregate(d$eta,list(placca=d$placca,F=d$f),function(x) c(mean(x),sd(x))))
tc <- table(d$chip,d$f); cat("chip",nrow(tc),"campioni per chip",range(rowSums(tc)),"chip di un solo sesso",sum(rowSums(tc>0)==1),"\n"); print(summary(tc[,2]/rowSums(tc))); print(chisq.test(tc,simulate.p.value=TRUE)$p.value)
cat("geni MESA",nrow(d$E),"ImmVar",nrow(I$E),"comuni",length(intersect(rownames(d$E),rownames(I$E))),"NA",sum(is.na(d$E)),"\n"); print(tapply(D$ImmVar$eta,D$ImmVar$f,summary)); print(table(D$ImmVar$lotto,D$ImmVar$f))
r <- cor(d$E[1:4000,]); diag(r) <- 0; cat("correlazione massima tra persone",max(r),"\n")
