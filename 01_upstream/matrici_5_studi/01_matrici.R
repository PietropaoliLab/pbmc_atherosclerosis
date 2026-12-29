# 01 - Matrici gene x campione dei cinque studi, dai dati grezzi. Nessun confronto fra gruppi.
SEED <- 2026; set.seed(SEED)
suppressMessages({library(limma);library(edgeR);library(affy);library(AnnotationDbi);library(org.Hs.eg.db);library(hgu133plus2.db)})
P <- "../../data/"; K <- "../../data/annotation"  # percorsi relativi: lanciare da dentro matrici_5_studi/
FD <- read.delim(file.path(K,"GPL28098_annotation.tsv"),quote="",check.names=FALSE,colClasses="character")  # solo annotazione GPL28098 di GEO
pd <- function(s) read.csv(paste0(P,"metadata/",s,"_pdata.csv"), check.names=FALSE)
nv <- function(x) { x <- sub("\\..*","",trimws(as.character(x))); x[is.na(x)|x==""] <- "x"; x }
valid <- keys(org.Hs.eg.db,"ENTREZID"); mp <- function(k,t) unname(suppressMessages(mapIds(org.Hs.eg.db,k,"ENTREZID",t,multiVals="first")))
sym <- function(e) unname(suppressMessages(mapIds(org.Hs.eg.db,e,"SYMBOL","ENTREZID",multiVals="first")))
# una sonda per gene: la piu espressa in media su TUTTI i campioni (cieca a sesso e malattia)
coll <- function(E, ez) { ok <- !is.na(ez) & ez %in% valid; E <- E[ok,]; ez <- ez[ok]; o <- order(-rowMeans(E)); E <- E[o,]; ez <- ez[o]; k <- !duplicated(ez); pr <- rownames(E)[k]; E <- E[k,]; ez <- ez[k]; s <- sym(ez); j <- order(s); E <- E[j,]; rownames(E) <- s[j]
  stopifnot(!anyDuplicated(rownames(E)), !anyNA(E)); list(E=E, map=data.frame(gene=s[j],entrez=ez[j],sonda=pr[j])) }
sym2 <- function(e) { o <- rep(NA_character_,length(e)); k <- !is.na(e); o[k] <- sym(e[k]); o[is.na(o)] <- ""; o }
OUT <- list(); S <- list()
## GSE27034: CEL -> RMA
m <- pd("GSE27034"); f <- list.files(paste0(P,"raw/GSE27034/cel_files"),"\\.cel(\\.gz)?$",ignore.case=TRUE,full.names=TRUE); g <- sub("^(GSM[0-9]+).*","\\1",basename(f)); f <- f[match(m$geo_accession,g)]; stopifnot(!anyNA(f),length(f)==37)
a <- ReadAffy(filenames=f); sd1 <- tryCatch(as.character(protocolData(a)$ScanDate),error=function(e) rep(NA,37)); E <- exprs(affy::rma(a,verbose=FALSE)); colnames(E) <- m$geo_accession
q <- suppressMessages(AnnotationDbi::select(hgu133plus2.db,rownames(E),"ENTREZID","PROBEID")); q <- q[!is.na(q$ENTREZID),]; q <- q[!q$PROBEID %in% q$PROBEID[duplicated(q$PROBEID)],]
cat("GSE27034 sonde",nrow(E),"specifiche di un gene",nrow(q),"\n"); OUT$GSE27034 <- coll(E, q$ENTREZID[match(rownames(E),q$PROBEID)])
S$GSE27034 <- data.frame(studio="GSE27034",campione=m$geo_accession,titolo=m$title,gruppo=ifelse(grepl("PAD patients",m$source_name_ch1),"Malato","Controllo"),malattia="arteriopatia periferica",cellule="PBMC",sesso_GEO=NA,eta=NA,lotto=substr(sd1,1,8),set_originale=m$description)
## GSE250283: Illumina HT-12, valori depositati, gia normalizzati per quantili nonostante l etichetta GEO
m <- pd("GSE250283"); r <- read.delim(gzfile(paste0(P,"raw/GSE250283/GSE250283_non_normalized.txt.gz")),check.names=FALSE); id <- trimws(r[[1]]); dc <- grepl("Detection",names(r)); D <- as.matrix(r[,dc]); R <- as.matrix(r[,!dc][,-1]); rownames(R) <- rownames(D) <- id; stopifnot(ncol(R)==56,ncol(D)==56,all(colnames(R)%in%m$title)); j <- match(m$title,colnames(R)); R <- R[,j]; D <- D[,j]; colnames(R) <- colnames(D) <- m$geo_accession
cat("GSE250283 NA:",sum(is.na(R)),"minimo:",min(R),"negativi:",sum(R<=0),"cor(valore,detection)",round(cor(rank(R[,1]),D[,1]),2),"\n")
# I valori depositati hanno gia sfondo sottratto e quantili uguali; i Detection Pval non corrispondono ai valori (rho circa 0): non si usano
E <- log2(R)
fd <- FD[match(id,FD$ID),]; stopifnot(!anyNA(fd$ID)); ez <- mp(nv(fd$ACCESSION),"ACCNUM"); e2 <- as.character(fd$ENTREZ_GENE_ID); e2[!e2%in%valid] <- NA; ez[is.na(ez)] <- e2[is.na(ez)]; cf <- which(!is.na(ez)&!is.na(e2)&ez!=e2&sym2(e2)==fd$SYMBOL&sym2(ez)!=fd$SYMBOL); ez[cf] <- e2[cf]; cat("GSE250283 conflitti risolti col nome della piattaforma:",length(cf),"\n"); cat("GSE250283 sonde",length(id),"con gene",sum(!is.na(ez)),"\n"); OUT$GSE250283 <- coll(E,ez)
gp <- c(DMCAD="Malato",DMnoCAD="Controllo",Healthy="Sano senza diabete")[m$`sample group:ch1`]; S$GSE250283 <- data.frame(studio="GSE250283",campione=m$geo_accession,titolo=m$title,gruppo=unname(gp),malattia="coronaropatia con diabete 2",cellule="PBMC",sesso_GEO=substr(m$`Sex:ch1`,1,1),eta=m$`age:ch1`,lotto=sub("_.*","",m$description),set_originale=ifelse(grepl("^39",m$description),"chip serie 39","chip serie 20"))
## GSE23746: Illumina Ref-8, tabella ufficiale con identificativi GI
m <- pd("GSE23746"); n <- read.delim(gzfile(file.path(K,"GSE23746_non-normalized.txt.gz")),check.names=FALSE); R <- as.matrix(n[,-1]); rownames(R) <- n[[1]]; stopifnot(ncol(R)==95,all(colnames(R)%in%m$title)); R <- R[,match(m$title,colnames(R))]; colnames(R) <- m$geo_accession
E <- normalizeBetweenArrays(log2(backgroundCorrect.matrix(R,method="normexp",offset=16,verbose=FALSE)),method="quantile"); z <- readLines(file.path(K,"GPL2700.txt")); z <- do.call(rbind,strsplit(z[grepl("^GI_",z)],"\t"))[,1:3]; ac <- nv(z[match(rownames(R),z[,1]),3]); ez <- mp(ac,"ACCNUM"); cat("GSE23746 sonde",nrow(R),"con gene",sum(!is.na(ez)),"\n"); OUT$GSE23746 <- coll(E,ez)
S$GSE23746 <- data.frame(studio="GSE23746",campione=m$geo_accession,titolo=m$title,gruppo=ifelse(grepl("Control",m$source_name_ch1),"Controllo","Malato"),malattia="aterosclerosi carotidea",cellule="monociti",sesso_GEO=toupper(substr(m$`gender:ch1`,1,1)),eta=NA,lotto=sub("_.*","",m$description),set_originale=NA)
## RNA-seq: conteggi per ENSG -> somma per gene -> TMM logCPM
# ENSG -> gene: prima ENSG attuale; se ritirato, il nome che aveva nella versione di annotazione usata dallo studio (GENCODE 37 per GSE282042, Ensembl 95 per GSE229044)
al <- suppressMessages(AnnotationDbi::select(org.Hs.eg.db,valid,c("SYMBOL","ALIAS"),"ENTREZID")); ua <- unique(al[,c("ALIAS","ENTREZID")]); ua <- ua[!ua$ALIAS%in%ua$ALIAS[duplicated(ua$ALIAS)],]
rel <- list(GSE282042="v37.tsv",GSE229044="e95.tsv")
rn <- function(s,C) { ens <- nv(rownames(C)); stopifnot(!anyDuplicated(ens)); r <- read.delim(file.path(K,rel[[s]]),header=FALSE,quote="",stringsAsFactors=FALSE); nm <- r[[2]][match(ens,r[[1]])]
  # un ENSG con piu geni: vale quello il cui nome coincide con il nome nella versione dello studio; altrimenti nessuno
  cd <- suppressMessages(AnnotationDbi::select(org.Hs.eg.db,intersect(ens,keys(org.Hs.eg.db,"ENSEMBL")),c("ENTREZID","SYMBOL"),"ENSEMBL")); cd <- cd[!is.na(cd$ENTREZID),]; cd$n <- ave(seq_along(cd$ENSEMBL),cd$ENSEMBL,FUN=length); cd$nm <- nm[match(cd$ENSEMBL,ens)]; al1 <- ua$ENTREZID[match(cd$nm,ua$ALIAS)]
  keep <- cd$n==1 | (!is.na(cd$nm)&cd$SYMBOL==cd$nm) | (!is.na(al1)&al1==cd$ENTREZID); cat(s,"ENSG con piu geni:",length(unique(cd$ENSEMBL[cd$n>1])),"| non assegnabili:",length(setdiff(cd$ENSEMBL,cd$ENSEMBL[keep])),"\n"); amb <- setdiff(cd$ENSEMBL,cd$ENSEMBL[keep]); cd <- cd[keep,]; cd <- cd[!duplicated(cd$ENSEMBL),]; ez <- cd$ENTREZID[match(ens,cd$ENSEMBL)]
  # ENSG ritirato: nome ufficiale; un alias vale solo se il gene non ha gia un ENSG attuale nel file
  e2 <- al$ENTREZID[match(nm,al$SYMBOL)]; ea <- ua$ENTREZID[match(nm,ua$ALIAS)]; ea[ea%in%ez] <- NA; e2[is.na(e2)] <- ea[is.na(e2)]; q <- is.na(ez)&!is.na(e2)&!(ens%in%amb); ez[q] <- e2[q]
  cat(s,"ENSG nella versione di annotazione:",sum(ens%in%r[[1]]),"su",length(ens),"| recuperati per nome storico:",sum(q),"ENSG, reads",sum(C[q,]),"\n"); rr <- nm%in%c("MT-RNR1","MT-RNR2"); ez[rr] <- NA  # rRNA mitocondriale: residuo tecnico
  ok <- !is.na(ez); G <- rowsum(C[ok,],ez[ok]); sy <- sym(rownames(G)); mapd <- data.frame(gene=sy,entrez=rownames(G),sonda=unname(tapply(ens[ok],ez[ok],paste,collapse=";")[rownames(G)])); o <- order(sy); G <- G[o,]; rownames(G) <- sy[o]; stopifnot(!anyDuplicated(rownames(G)))
  y <- normLibSizes(DGEList(G)); cat(s,"ENSG",nrow(C),"geni",nrow(G),"quota reads conservata",round(sum(G)/sum(C),3),"\n"); list(E=cpm(y,log=TRUE,prior.count=2),counts=G,ensg=C,map=mapd[o,]) }
m <- pd("GSE282042"); z <- read.csv2(gzfile(paste0(P,"raw/GSE282042/GSE282042_gene_counts.csv.gz")),check.names=FALSE); C <- as.matrix(z[,-1]); mode(C) <- "numeric"; rownames(C) <- z[[1]]; h <- trimws(colnames(C)); stopifnot(setequal(h,trimws(m$title))); C <- C[,match(trimws(m$title),h)]; colnames(C) <- m$geo_accession; nna <- rowSums(is.na(C)); stopifnot(all(nna%in%c(0,ncol(C)))); cat("GSE282042 righe del tutto vuote tolte:",sum(nna>0),"di cui con gene noto:",sum(!is.na(mp(nv(rownames(C)[nna>0]),"ENSEMBL"))),"\n"); C <- C[nna==0,]; OUT$GSE282042 <- rn("GSE282042",C)
S$GSE282042 <- data.frame(studio="GSE282042",campione=m$geo_accession,titolo=trimws(m$title),gruppo=ifelse(grepl("^w\\.o\\.",m$title),"Controllo","Malato"),malattia="coronaropatia",cellule="monociti CD14+",sesso_GEO=NA,eta=NA,lotto=NA,set_originale=NA)
m <- pd("GSE229044"); f <- list.files(paste0(P,"raw/GSE229044/raw_counts"),"gz$",full.names=TRUE); g <- sub("_.*","",basename(f)); f <- f[match(m$geo_accession,g)]; stopifnot(!anyNA(f)); l <- lapply(f,read.delim,header=FALSE); stopifnot(all(sapply(l,function(x) identical(x[[1]],l[[1]][[1]])))); C <- sapply(l,"[[",2); rownames(C) <- l[[1]][[1]]; colnames(C) <- m$geo_accession; C <- C[!grepl("^__",rownames(C)),]; OUT$GSE229044 <- rn("GSE229044",C)
fm <- sub(".*P0?([0-9]+)(R.*)?$","\\1",sub("^GSM[0-9]+_(.*)\\.counts.*","\\1",basename(f))); fm[grepl("C01",f)] <- NA; m$fam <- ifelse(is.na(fm)|!(fm%in%fm[duplicated(fm)]),NA,paste0("coppia",fm)); print(data.frame(file=basename(f),titolo=m$title,fam=m$fam))
S$GSE229044 <- data.frame(studio="GSE229044",campione=m$geo_accession,titolo=m$title,gruppo=ifelse(grepl("^patient",m$title),"Malato","Controllo"),malattia="infarto pregresso (1-4 anni prima)",cellule="monociti CD14+",sesso_GEO=substr(m$`Sex:ch1`,1,1),eta=NA,lotto=NA,set_originale=NA)
S$GSE229044$coppia <- m$fam; for(n in setdiff(names(S),"GSE229044")) S[[n]]$coppia <- NA
S <- do.call(rbind,S); rownames(S) <- NULL; saveRDS(list(OUT=OUT,S=S),"stadio1.rds"); print(table(S$studio,S$gruppo)); print(sapply(OUT,function(x) dim(x$E))); writeLines(capture.output(sessionInfo()),"sessionInfo_01.txt")
