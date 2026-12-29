# 03 - Figura 4 (vie F contro M, classificatore del sesso, altre coorti) e Figura S9 (83 vie senza i 200 geni). Esplorativa, 28 dicembre 2026
# Uso: Rscript 03_figura_vie.R <cartella di uscita>
# Legge soltanto: "Vie F-M in MESA e ImmVar.xlsx" (script 03 e 04), msigdb.rds, elenchi dei geni di MESA e ImmVar. Non ricalcola nessuna SMD.
WD <- Sys.getenv("PROJECT_ROOT"); O <- commandArgs(TRUE)[1]; CR <- file.path(WD,"08_pathways_classifier/classifier/08_curve_roc.csv")
suppressMessages({library(readxl); library(data.table); library(ggplot2); library(patchwork); library(ggrepel); library(igraph); library(ggforce); library(ggbeeswarm)})
set.seed(2026)
LF <- "Higher in F"; LM <- "Higher in M"; FC <- "#F88B9D"; MC <- "#8ECEFD"

## ---- dati ----
fx <- file.path(WD,"08_pathways_classifier/pathways/Vie F-M in MESA e ImmVar.xlsx")
rd <- function(s) as.data.table(read_excel(fx,s,guess_max=7000))
RB <- rd("Robuste")[order(via)]; W0 <- rd("Senza correzione"); W1 <- rd("Con correzione")
for(w in list(W0,W1)) setnames(w,c("geni comuni","stessa direzione","FDR<0,05 in entrambe","regge al sesso permutato"),c("m","conc","ent","reg"))
setnames(RB,"geni comuni","m")
stopifnot(nrow(W0)==6387,nrow(W1)==6387,nrow(RB)==83,!anyNA(W0$ent),!anyNA(W1$reg))
A <- W0[ent==TRUE&reg==TRUE]; B <- W1[ent==TRUE&reg==TRUE]
ok <- merge(A[,.(via,s=sign(MESA))],B[,.(via,s1=sign(MESA))],by="via")[s==s1]; stopifnot(setequal(ok$via,RB$via),all(RB$MESA>0),all(RB$ImmVar>0))
# sovrapposizione dei geni: stessi geni e stessa regola dello script 03
gm <- intersect(fread(file.path(WD,"04_sex_replication/tabelle/01_MESA_FvsM.csv"))$gene,fread(file.path(WD,"04_sex_replication/tabelle/01_geni_coorti.csv.gz"))[coorte=="ImmVar",gene]); stopifnot(length(gm)==16111)
G <- as.data.table(readRDS(file.path(WD,"01_upstream/vie/msigdb.rds"))); G <- unique(G[gs_name%in%RB$via&gene_symbol%in%gm,.(via=gs_name,gene=gene_symbol)])
gl <- split(G$gene,G$via)[RB$via]; stopifnot(all(lengths(gl)==RB$m))
J <- outer(1:83,1:83,Vectorize(function(i,j) length(intersect(gl[[i]],gl[[j]]))/min(length(gl[[i]]),length(gl[[j]])))); dimnames(J) <- list(RB$via,RB$via)
stopifnot(all(cutree(hclust(as.dist(1-J),"average"),h=.6)==RB$gruppo))
ng <- RB[,.N,gruppo]; multi <- ng[N>1,gruppo]; ns <- sum(ng$N==1); stopifnot(length(multi)==13,ns==28,uniqueN(RB$gruppo)==41)
# una via per gruppo: la p piu bassa in ImmVar, senza correzione
RB[,p_I:=W0$ImmVar_p[match(via,W0$via)]]; RB[,p_M200:=W0$MESA_senza200_p[match(via,W0$via)]]; RB[,M200:=W0$MESA_senza200[match(via,W0$via)]]
rp <- RB[gruppo%in%multi][order(p_I)][!duplicated(gruppo)]
th200 <- RB[,sum(ImmVar_senza200>0&M200>0&ImmVar_senza200_p<.05&p_M200<.05)]; cat("vie con p < 0,05 in entrambe senza i 200 geni:",th200,"\n"); stopifnot(th200==55)

## ---- stile della versione 4 ----
th <- theme_classic(base_size=9,base_family="Arial")+theme(axis.text=element_text(size=7.5,colour="black"),plot.title=element_text(size=9.5,face="plain"),plot.subtitle=element_text(size=8,colour="grey35"),plot.tag=element_text(size=11,face="bold"),plot.title.position="plot",legend.position="bottom",legend.title=element_blank(),legend.text=element_text(size=7.5),legend.key.size=unit(3.5,"mm"),axis.line=element_line(linewidth=.35),axis.ticks=element_line(linewidth=.3))
V0 <- geom_vline(xintercept=0,colour="grey70",linewidth=.3); H0 <- geom_hline(yintercept=0,colour="grey70",linewidth=.3)

## ---- A: tutte le vie, MESA contro ImmVar ----
W0[,cl:=factor(fifelse(via%in%RB$via,"r",fifelse(ent,"e","n")),c("r","e","n"))]; stopifnot(W0[,sum(cl=="e")]==32)
la <- c(REACTOME_METALLOTHIONEINS_BIND_METALS="Metallothioneins",GOBP_T_CELL_MEDIATED_IMMUNITY="T cell mediated\nimmunity",GOBP_REGULATION_OF_DENDRITIC_CELL_DIFFERENTIATION="Dendritic cell\ndifferentiation",GOBP_NEGATIVE_REGULATION_OF_B_CELL_MEDIATED_IMMUNITY="Negative regulation of\nB cell mediated immunity")
W0[,lab:=unname(la[via])]
PA_L <- merge(W0[!is.na(lab),.(via,lab,MESA,ImmVar)],data.table(via=names(la),lx=c(-.09,.455,.56,.13),ly=c(.46,.345,.655,.66),tx=c(-.1,.465,.56,.12),ty=c(.46,.33,.71,.70),h=c(1,0,.5,1)),by="via")
labA <- c(r="Higher in F, robust (83)",e="Higher in F, FDR < 0.05 in both but not robust (32)",n="Other pathways (6,272)"); stopifnot(W0[,sum(cl=="n")]==6272)
pA <- ggplot(W0[order(-as.integer(cl))],aes(MESA,ImmVar))+H0+V0+geom_point(aes(fill=cl,shape=cl,colour=cl,size=cl),stroke=.2)+
  scale_fill_manual(values=c(r=FC,e="white",n="grey85"),labels=labA)+scale_colour_manual(values=c(r="grey25",e="#D4586E",n="grey72"),labels=labA)+scale_shape_manual(values=c(r=24,e=24,n=21),labels=labA)+scale_size_manual(values=c(r=1.7,e=1.4,n=.7),labels=labA)+
  geom_segment(data=PA_L,aes(x=lx,y=ly,xend=MESA,yend=ImmVar),linewidth=.2)+geom_text(data=PA_L,aes(tx,ty,label=lab,hjust=h),size=2.4,lineheight=.9,family="Arial")+
  annotate("text",x=.25,y=-.3,label="None higher in M with\nFDR < 0.05 in both cohorts",hjust=0,size=2.5,lineheight=.95,family="Arial",colour="grey20")+
  scale_x_continuous(breaks=seq(-.4,.6,.2),limits=c(-.46,.70))+scale_y_continuous(breaks=seq(-.4,.8,.2),limits=c(-.43,.80))+
  labs(title="Pathway scores in two monocyte cohorts",subtitle=sprintf("%s gene sets, not adjusted; 115 pass in both",format(nrow(W0),big.mark=",")),x="MESA, F vs M (SMD)",y="ImmVar, F vs M (SMD)")+th+guides(fill=guide_legend(nrow=3,override.aes=list(size=2)))

## ---- B: rete delle 83 vie ----
nmg <- c(`2`="Negative regulation of\nhumoral and adaptive\nimmunity",`4`="Negative regulation of\nlymphocyte activation",`5`="Extravasation",`6`="Metal ion response",`7`="Growth hormone response",`9`="Cytokines in\nimmune response",`11`="Dendritic cell\ndifferentiation",`17`="TNF and IL-1\nproduction",`23`="Restraint of cytokine signalling",`26`="Endocytosis and\nphagocytosis",`29`="Sarcoplasmic calcium release",`30`="T cell mediated\nimmunity",`31`="Postsynapse organization")
stopifnot(setequal(names(nmg),multi))
ed <- as.data.table(which(J>=.5&upper.tri(J),arr.ind=TRUE)); ed[,`:=`(w=J[cbind(row,col)],same=RB$gruppo[row]==RB$gruppo[col])]; cat("legami >= 50%:",nrow(ed),"di cui fra gruppi",sum(!ed$same),"\n")
gr <- graph_from_data_frame(ed[,.(row,col,weight=fifelse(same,w,w/4))],directed=FALSE,vertices=data.frame(name=1:83)); cc <- components(gr); big <- which.max(cc$csize); cat("componenti",cc$no,"la piu grande",max(cc$csize),"isolate",sum(cc$csize==1),"\n"); stopifnot(max(cc$csize)==29)
ND <- data.table(i=1:83,via=RB$via,gruppo=RB$gruppo,m=RB$m,I=RB$ImmVar,comp=cc$membership,x=NA_real_,y=NA_real_)
# disposizione fissa: un anello per gruppo, i legami mostrano i geni in comune
ce <- fread("g,cx,cy,r,lx,ly,h
4,1.6,7.55,.95,2.9,8.55,0
2,3.1,4.75,.95,4.3,5.0,0
30,.95,2.45,.68,.95,1.5,.5
9,3.9,2.2,.45,3.9,1.75,.5
11,.4,5.15,.45,.4,4.8,.5
6,8.1,7.85,.7,9.15,7.85,0
17,8.1,6.3,.44,9.15,6.3,0
26,8.1,5.05,.44,9.15,5.05,0
31,8.1,3.8,.38,9.15,3.85,0
5,8.1,2.95,.4,9.15,2.95,0
7,8.1,2.35,.4,9.15,2.35,0
23,8.1,1.75,.4,9.15,1.75,0
29,8.1,1.15,.4,9.15,1.15,0"); ce[,vj:=fifelse(cx==8.1,.5,1)]; stopifnot(setequal(ce$g,multi))
for(j in 1:nrow(ce)) { q <- ND[gruppo==ce$g[j]][order(-m),i]; n <- length(q); t <- 2*pi*(seq_len(n)-1)/n+(if(n==2) 0 else if(n==4) pi/4 else pi/2); ND[q,`:=`(x=ce$cx[j]+ce$r[j]*1.12*cos(t),y=ce$cy[j]+ce$r[j]*sin(t))] }
ND[gruppo==28,`:=`(x=4.35,y=6.75)]; ND[gruppo==1,`:=`(x=5.3,y=3.4)]
q <- ND[is.na(x)][order(-I),i]; stopifnot(length(q)==26,all(cc$csize[ND$comp[q]]==1)); ND[q,`:=`(x=.05+(seq_along(q)-1)*.49,y=.1)]
ed[,`:=`(x=ND$x[row],y=ND$y[row],xe=ND$x[col],ye=ND$y[col])]; ce[,l:=nmg[as.character(g)]]
pB <- ggplot(ND,aes(x,y))+geom_segment(data=ed[order(-same)],aes(xend=xe,yend=ye,linewidth=w),colour="grey72")+geom_point(aes(size=m,fill=I),shape=21,stroke=.25,colour="grey25")+
  scale_linewidth(range=c(.15,.55),guide="none")+scale_size_area(max_size=5.2,breaks=c(10,50,250),name="Genes in set")+scale_fill_gradient(low="#FDE9EC",high="#D23F5B",name="ImmVar SMD",breaks=c(.35,.45,.55))+
  geom_text(data=ce,aes(lx,ly,label=l,hjust=h,vjust=vj),size=2.35,lineheight=.9,family="Arial")+annotate("text",x=-.1,y=-.25,hjust=0,vjust=1,label="26 pathways with no such overlap",size=2.35,family="Arial")+
  coord_cartesian(xlim=c(-.5,13.3),ylim=c(-.65,8.75),expand=FALSE,clip="off")+labs(title="The 83 robust pathways overlap",subtitle="Lines: at least half of the smaller set shared; 29 form one immune cluster")+
  theme_void(base_size=9,base_family="Arial")+theme(plot.margin=margin(4.5,4.5,4.5,4.5),plot.title=element_text(size=9.5,margin=margin(0,0,4.5,0)),plot.subtitle=element_text(size=8,colour="grey35",margin=margin(0,0,6,0)),plot.tag=element_text(size=11,face="bold"),plot.title.position="plot",legend.position="bottom",legend.box="horizontal",legend.title=element_text(size=7.5,vjust=.8),legend.text=element_text(size=7),legend.key.height=unit(2.6,"mm"),legend.key.width=unit(4,"mm"),legend.key.spacing.x=unit(1,"mm"))+
  guides(fill=guide_colourbar(order=1,barwidth=unit(17,"mm"),barheight=unit(2.4,"mm")),size=guide_legend(order=2,override.aes=list(fill="white")))

## ---- C: una via per gruppo, con p e FDR ----
nmv <- c(`2`="Negative regulation of B cell mediated immunity",`4`="Negative regulation of B cell proliferation",`5`="Positive regulation of cellular extravasation",`6`="Cellular response to copper ion",`7`="Cellular response to growth hormone stimulus",`9`="T cell cytokine production",`11`="Regulation of dendritic cell differentiation",`17`="Positive regulation of TNF superfamily cytokines",`23`="Negative regulation of TNF-mediated signalling",`26`="Positive regulation of endocytosis",`29`="Cardiac contraction via sarcoplasmic calcium release",`30`="T cell mediated immunity",`31`="Regulation of postsynaptic density organization")
C <- merge(rp[,.(via,gruppo)],W0,by="via",sort=FALSE); C[,`:=`(l=nmv[as.character(gruppo)],k=ng$N[match(gruppo,ng$gruppo)])]; C <- C[order(ImmVar)]; C[,y:=.I]
CL <- rbind(C[,.(y,co="MESA",SMD=MESA,inf=MESA_inf,sup=MESA_sup,p=MESA_p,FDR=MESA_FDR)],C[,.(y,co="ImmVar",SMD=ImmVar,inf=ImmVar_inf,sup=ImmVar_sup,p=ImmVar_p,FDR=ImmVar_FDR)]); CL[,co:=factor(co,c("MESA","ImmVar"))]; CL[,yy:=y+fifelse(co=="MESA",.17,-.17)]
fp <- function(v) sapply(v,function(z) if(z>=.001) sprintf('"%s"',formatC(z,format="f",digits=if(z<.01) 4 else 3)) else { e <- floor(log10(z)); q <- sprintf("%.1f",z/10^e); if(q=="10.0") { q <- "1.0"; e <- e+1 }; sprintf('"%s\u00d710"^"%d"',q,e) })
X <- c(1.0,1.2,1.42,1.62); HD <- data.table(x=c(-.12,X),y=nrow(C)+.95,l=c("Pathways\nin group","P","FDR","P","FDR")); TX <- rbind(C[,.(x=X[1],y,t=fp(MESA_p))],C[,.(x=X[2],y,t=fp(MESA_FDR))],C[,.(x=X[3],y,t=fp(ImmVar_p))],C[,.(x=X[4],y,t=fp(ImmVar_FDR))])
pC <- ggplot(CL)+annotate("rect",xmin=-.2,xmax=1.72,ymin=seq(1,13,2)-.5,ymax=seq(1,13,2)+.5,fill="grey96")+annotate("segment",x=0,xend=0,y=.5,yend=13.5,colour="grey70",linewidth=.3)+geom_linerange(aes(y=yy,xmin=inf,xmax=sup,colour=co),linewidth=.45)+geom_point(aes(SMD,yy,shape=co,fill=co,colour=co),size=1.7)+
  scale_shape_manual(values=c(MESA=21,ImmVar=23))+scale_colour_manual(values=c(MESA="black",ImmVar="grey50"))+scale_fill_manual(values=c(MESA="black",ImmVar="white"))+
  geom_text(data=TX,aes(x,y,label=t),parse=TRUE,size=2.45,family="Arial")+geom_text(data=C,aes(-.12,y,label=k),size=2.45,family="Arial")+geom_text(data=HD,aes(x,y,label=l),size=2.45,lineheight=.88,vjust=0,family="Arial")+
  annotate("text",x=c(1.1,1.52),y=nrow(C)+1.75,label=c("MESA","ImmVar"),size=2.6,vjust=0,family="Arial")+annotate("segment",x=c(.92,1.34),xend=c(1.28,1.7),y=nrow(C)+1.62,yend=nrow(C)+1.62,linewidth=.3)+annotate("text",x=.02,y=nrow(C)+.95,label=LF,hjust=0,vjust=0,size=2.45,family="Arial",colour="#C2405A")+
  scale_x_continuous(breaks=seq(0,.8,.2),limits=c(-.2,1.72),expand=c(0,0))+scale_y_continuous(breaks=C$y,labels=sprintf("%s (%d)",C$l,C$m),limits=c(.5,nrow(C)+2.4),expand=c(0,0))+
  labs(title="Strongest pathway in each of the 13 groups of overlapping pathways",subtitle="Lowest ImmVar P in the group, not adjusted for cell fractions; number of genes in brackets",x="F vs M (SMD, 95% CI)",y=NULL)+th+theme(axis.line=element_blank(),axis.ticks.y=element_blank(),axis.title.x=element_text(hjust=.3))

## ---- D: quante vie passano ogni passo, per direzione ----
S <- rbind(W0[ent==TRUE,.(s="Not adjusted",f=MESA>0)],W1[ent==TRUE,.(s="Adjusted for\ncell fractions",f=MESA>0)],B[,.(s="Adjusted, beyond\npermuted sex",f=MESA>0)],RB[,.(s="All criteria\n(robust)",f=MESA>0)])
N <- CJ(s=unique(S$s),f=c(TRUE,FALSE)); N <- S[,.N,.(s,f)][N,on=c("s","f")]; N[is.na(N),N:=0L]; print(N); stopifnot(N[s=="All criteria\n(robust)"&f==TRUE,N]==83,N[s=="Not adjusted"&f==TRUE,N]==115); N[,`:=`(s=factor(s,rev(unique(S$s))),d=factor(fifelse(f,LF,LM),c(LF,LM)),v=fifelse(f,N,-N))]
pD <- ggplot(N,aes(v,s,fill=d))+geom_col(width=.6,colour="grey30",linewidth=.25)+V0+geom_text(aes(label=N,x=v+fifelse(f,25,-25),hjust=fifelse(f,0,1)),size=2.6,family="Arial")+scale_fill_manual(values=setNames(c(FC,MC),c(LF,LM)))+scale_x_continuous(breaks=c(-500,0,500),labels=c("500","0","500"),limits=c(-720,1200),expand=c(0,0))+labs(title="Pathways passing each step",subtitle="In M, only after adjustment",x="Pathways, FDR < 0.05 in both cohorts",y=NULL)+th

## ---- Figura S9: senza i 200 geni ----
E <- rbind(RB[,.(co="MESA",a=MESA,b=M200)],RB[,.(co="ImmVar",a=ImmVar,b=ImmVar_senza200)]); E <- rbind(E[,.(co,k="All\ngenes",v=a)],E[,.(co,k="Without\nthe 200",v=b)]); E[,`:=`(co=factor(co,c("MESA","ImmVar")),k=factor(k,c("All\ngenes","Without\nthe 200")))]; md <- E[,.(v=median(v)),.(co,k)]; print(md); cat("vie sotto zero senza i 200:",E[k!="All\ngenes"&v<0,.N],"\n")
pS <- ggplot(E,aes(k,v))+H0+geom_quasirandom(shape=24,fill=FC,colour="grey35",size=1.1,stroke=.15,width=.32)+geom_crossbar(data=md,aes(ymin=v,ymax=v),width=.7,linewidth=.35)+geom_text(data=md,aes(y=.63,label=sprintf("%.2f",v)),size=2.5,family="Arial")+facet_wrap(~co)+scale_x_discrete(expand=expansion(add=.55))+scale_y_continuous(breaks=seq(0,.6,.2))+labs(title="The 83 robust pathways without the 200 replicated genes",subtitle="55 of 83 keep P < 0.05 in both cohorts; medians on top",x=NULL,y="F vs M (SMD)")+th+theme(strip.background=element_blank(),strip.text=element_text(size=8),axis.text.x=element_text(size=7))

## ---- F: le altre coorti ----
fv <- file.path(dirname(fx),"Verifica 83 vie - meta-analisi e GSE90074.xlsx"); m1 <- as.data.table(read_excel(fv,"Punteggio complessivo meta")); m2 <- as.data.table(read_excel(fv,"Punteggio complessivo GSE90074"))
Fd <- rbind(m1[,.(coorte,SMD=random_SMD,inf=random_inf,sup=random_sup,p=random_p)],m2[,.(coorte,SMD,inf,sup,p=p_perm)]); nf <- c(`Meta-analisi, malati`="Patients",`Meta-analisi, controlli`="Controls",`GSE90074, malati`="Patients",`GSE90074, controlli`="Controls",`GSE90074, tutti`="All"); Fd[,`:=`(g=factor(fifelse(grepl("^Meta",coorte),"Pooled, 4 studies","GSE90074, PBMC"),c("Pooled, 4 studies","GSE90074, PBMC")),l=factor(nf[coorte],c("All","Controls","Patients")))]; stopifnot(!anyNA(Fd$l)); print(Fd)
pF <- ggplot(Fd,aes(SMD,l))+V0+geom_linerange(aes(xmin=inf,xmax=sup),linewidth=.5)+geom_point(aes(shape=g,size=g),fill="grey20")+scale_shape_manual(values=c(23,21),guide="none")+scale_size_manual(values=c(2.6,2),guide="none")+geom_text(aes(x=1.98,label=sprintf(fifelse(p<.1,"P = %.3f","P = %.2f"),p)),hjust=0,size=2.5,family="Arial")+facet_wrap(~g,ncol=1,scales="free_y",space="free_y")+scale_x_continuous(breaks=c(-1,0,1,2),limits=c(-1,3.05))+labs(title="Mean of the 83 in other cohorts",subtitle="Not confirmed in the pooled studies",x="F vs M (SMD, 95% CI)",y=NULL)+th+theme(strip.background=element_blank(),strip.text=element_text(size=8,hjust=0))

## ---- E: curve ROC del classificatore F contro M ----
RC <- fread(CR); stopifnot(nrow(RC[,.N,.(prova,modello)])==6); AU <- rbind(fread(file.path(dirname(CR),"02_auc.csv"))[t=="en",.(prova="MESA",modello=g,auc=AUC)],fread(file.path(dirname(CR),"04_esterna.csv"))[modello%in%c("placca","senza","tutti"),.(prova="ImmVar",modello,auc=AUC)]); lm3 <- c(placca="Participants with plaque",senza="Participants without plaque",tutti="All participants"); pc <- c("MESA, cross-validated","ImmVar, external test"); co3 <- setNames(c("#D9722E","#1B8A8F","black"),lm3)
f3 <- function(D) D[,`:=`(m=factor(lm3[modello],lm3),c=factor(pc[match(prova,c("MESA","ImmVar"))],pc))]; f3(RC); f3(AU); AU[,`:=`(y=.40-.11*as.integer(m),l=sprintf("AUC %.2f",auc))]; print(AU)
pE <- ggplot(RC,aes(fpr,tpr,colour=m))+geom_abline(slope=1,intercept=0,linetype="dotted",colour="grey60",linewidth=.35)+geom_step(aes(linetype=m),linewidth=.55)+geom_text(data=AU,aes(x=1,y=y,label=l),hjust=1,size=2.5,family="Arial",show.legend=FALSE)+facet_wrap(~c)+scale_colour_manual(values=co3)+scale_linetype_manual(values=setNames(c("solid","42","solid"),lm3))+scale_x_continuous(breaks=c(0,.5,1),labels=c("0","0.5","1"))+scale_y_continuous(breaks=c(0,.5,1),labels=c("0","0.5","1"),limits=c(0,1))+labs(title="Sex classifier trained in MESA",subtitle="Autosomal genes; colour: training set",x="1 - specificity",y="Sensitivity")+th+theme(strip.background=element_blank(),strip.text=element_text(size=7.5),panel.spacing=unit(4,"mm"),legend.key.width=unit(5,"mm"))+guides(colour=guide_legend(nrow=3))

## ---- unione e salvataggio ----
tg <- function(p,t) p+labs(tag=t); rw <- function(...) wrap_elements(full=wrap_plots(...))
FIG <- rw(tg(pA,"A"),tg(pB,"B"),widths=c(1,1.3))/wrap_elements(full=tg(pC,"C"))/rw(tg(pD,"D"),tg(pE,"E"),tg(pF,"F"),widths=c(.95,1.3,.95))+plot_layout(heights=c(1.4,1.12,.95))
ps <- postscriptFonts(); postscriptFonts(Arial=ps$ArialMT)
sv <- function(p,n,w,h) { n <- file.path(O,n); ggsave(paste0(n,".png"),p,width=w,height=h,dpi=400,bg="white"); ggsave(paste0(n,".pdf"),p,width=w,height=h,device=cairo_pdf); postscript(paste0(n,".eps"),width=w,height=h,family="ArialMT",fonts="Arial",onefile=FALSE,horizontal=FALSE,paper="special",useKerning=FALSE,encoding="ISOLatin1.enc",colormodel="srgb"); print(p); invisible(dev.off()) }
sv(FIG,"Figure 4",8.4,11); sv(pS,"Pathways without 200 genes",5.2,3.4); cat("FINE\n")
