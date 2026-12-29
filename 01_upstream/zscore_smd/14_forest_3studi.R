# 14 - Forest plot di tutti i geni autosomici con p cruda < 0,05 e stesso segno in almeno 3 studi, random effects e common effect
set.seed(2026); suppressMessages({library(data.table);library(ggplot2);library(patchwork)})
R <- readRDS("modelli.rds"); A <- readRDS("test.rds")$A[testato==TRUE&!cromosoma%in%c("X","Y")&!is.na(SMD)]; st <- c("GSE27034","GSE250283","GSE229044","GSE282042"); SexCols <- c("F"="#F88B9D","M"="#8ECEFD"); G <- c(controlli="Controls",malati="Patients with atherosclerosis"); MO <- c(REML="Random effects",EE="Common effect"); NG <- 45; LIM <- 4.5
n <- unique(A[,.(insieme,studio,n_F,n_M)])[,.(F=sum(n_F),M=sum(n_M)),by=insieme]
fm <- function(p) ifelse(p<.001,formatC(p,format="e",digits=1),formatC(p,format="f",digits=4)); ff <- function(q) ifelse(q>.99,">0.99",formatC(q,format="f",digits=2))
pag <- function(d,s,g,m,tit) { lv <- rev(d$gene); d[,y:=factor(gene,lv)]; s <- s[gene%in%d$gene]; s[,y:=factor(gene,lv)]; s[,xs:=pmax(-LIM,pmin(LIM,SMD))]; yl <- c(.4,NG+.6)-(NG-nrow(d)); u <- d[,.(y=rep(y,3),x=rep(1:3,each=.N),l=c(paste0(ns,"/",k),fm(p),ff(FDR)))]
  a <- ggplot(d,aes(SMD,y))+geom_vline(xintercept=0,colour="grey45",linewidth=.4)+geom_point(data=s,aes(x=xs,shape=studio),size=1.7,colour="grey50",stroke=.55,show.legend=c(fill=FALSE,shape=TRUE))+geom_errorbar(aes(xmin=IC_inf,xmax=IC_sup),orientation="y",width=0,linewidth=.65,colour="grey25")+geom_point(aes(fill=dir),shape=23,size=3,colour="grey15",stroke=.4,show.legend=c(fill=TRUE,shape=FALSE))+
   scale_fill_manual(values=SexCols,limits=c("F","M"),labels=c("Higher in F","Higher in M"),name="Pooled SMD",guide=guide_legend(order=1))+scale_shape_manual(values=c(1,0,2,4),limits=st,name="Single study",guide=guide_legend(order=2,override.aes=list(size=2.5)))+scale_x_continuous(breaks=-4:4)+coord_cartesian(xlim=c(-LIM,LIM),ylim=yl,expand=FALSE,clip="off")+
   labs(x=sprintf("SMD (F \u2212 M), %s pooled estimate, 95%% CI",tolower(MO[m])),y=NULL)+theme_classic(base_size=11)+theme(axis.text.y=element_text(face="italic",size=9,colour="black"),axis.text.x=element_text(size=10,colour="black"),panel.grid.major.y=element_line(colour="grey93",linewidth=.3))
  b <- ggplot(u,aes(x,y,label=l))+geom_text(size=3.1)+scale_x_continuous(limits=c(.5,3.5),breaks=1:3,labels=c("Same sign","p","FDR"),position="top")+coord_cartesian(ylim=yl,expand=FALSE)+theme_void()+theme(axis.text.x.top=element_text(face="bold",size=10,margin=margin(b=3)))
  a+b+plot_layout(widths=c(3,1.45),guides="collect")+plot_annotation(title=tit[1],subtitle=tit[2],caption="All non-sex-chromosome genes with crude p < 0.05 and the same direction in at least 3 studies, strongest effect first. None reaches FDR < 0.05.\nSame sign: studies agreeing with the pooled direction / studies measured. Single-study values beyond \u00b14.5 are drawn at the edge.")&theme(legend.position="bottom",legend.box="vertical",legend.spacing.y=unit(0,"pt"),plot.title=element_text(face="bold",size=13),plot.subtitle=element_text(size=10.5),plot.caption=element_text(size=8.5,hjust=0)) }
W <- dcast(A,insieme+gene~studio,value.var="SMD")
fig <- function(m) { out <- list(); for(g in names(G)) { e <- merge(R[[paste(g,m)]],W[insieme==g],by="gene"); X <- as.matrix(e[,..st]); e[,ns:=ifelse(SMD>0,rowSums(X>0,na.rm=TRUE),rowSums(X<0,na.rm=TRUE))]; e <- e[p<.05&ns>=3]; e[,dir:=ifelse(SMD>0,"F","M")]; stopifnot(all(e$FDR>=.05),all(e$IC_inf*e$IC_sup>0),all(abs(c(e$IC_inf,e$IC_sup))<LIM)); S <- A[insieme==g&gene%in%e$gene,.(gene,studio=factor(studio,st),SMD)]; cat(m,g,"geni",nrow(e),"valori di singolo studio oltre 4,5:",sum(abs(S$SMD)>LIM),"\n"); tot <- 0
  for(sx in c("F","M")) { d <- e[dir==sx][order(-abs(SMD))]; np <- ceiling(nrow(d)/NG); for(i in seq_len(np)) { q <- d[((i-1)*NG+1):min(i*NG,nrow(d))]; tot <- tot+nrow(q); out[[length(out)+1]] <- pag(copy(q),copy(S),g,m,c(sprintf("%s: higher in %s (page %d of %d)",G[g],sx,i,np),sprintf("%s model. %d F vs %d M, 4 studies. %d genes higher in %s out of %d selected",MO[m],n[insieme==g,F],n[insieme==g,M],nrow(d),sx,nrow(e)))) } }; stopifnot(tot==nrow(e)) }; out }
sal <- function(m,f) { o <- fig(m); cairo_pdf(f,width=8.27,height=11.69,onefile=TRUE); for(p in o) print(p); graphics.off(); cat(f,"pagine",length(o),"\n"); o }
# Shows: PBMC_forest_3studi_random.pdf: All F vs M genes with crude p below 0.05 and the same sign in 3 or more studies: forest plots, SMD across, random effects. 498 genes in controls, 287 in patients; none reaches FDR below 0.05.
# Methods: PBMC_forest_3studi_random.pdf
# 1. SMD F-M per gene from within-study z-scores, patients and controls kept apart, X and Y genes left out
# 2. Pooled with random effects (REML); bars are 95% confidence intervals; grey symbols are the single studies
# 3. Kept: crude p below 0.05 and same direction as the pooled estimate in at least 3 studies
# 4. FDR by Benjamini-Hochberg over all genes of the group, not only those shown
o <- sal("REML","../PBMC_forest_3studi_random.pdf")
# Shows: PBMC_forest_3studi_common.pdf: All F vs M genes with crude p below 0.05 and the same sign in 3 or more studies: forest plots, SMD across, common effect. 629 genes in controls, 361 in patients; none reaches FDR below 0.05.
# Methods: PBMC_forest_3studi_common.pdf
# 1. SMD F-M per gene from within-study z-scores, patients and controls kept apart, X and Y genes left out
# 2. Pooled with a common-effect inverse-variance model; bars are 95% confidence intervals; grey symbols are the single studies
# 3. Kept: crude p below 0.05 and same direction as the pooled estimate in at least 3 studies
# 4. FDR by Benjamini-Hochberg over all genes of the group, not only those shown
o2 <- sal("EE","../PBMC_forest_3studi_common.pdf")
png("pv1.png",width=8.27,height=11.69,units="in",res=130); print(o[[1]]); graphics.off(); png("pv2.png",width=8.27,height=11.69,units="in",res=130); print(o2[[length(o2)]]); graphics.off()
