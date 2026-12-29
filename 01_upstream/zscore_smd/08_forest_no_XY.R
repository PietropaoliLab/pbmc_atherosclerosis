# 08 - Stesso forest plot di 07, senza i geni dei cromosomi X e Y (stessi p e FDR)
set.seed(2026); suppressMessages({library(data.table);library(ggplot2);library(patchwork)})
r <- readRDS("test.rds"); A <- r$A; sig <- copy(r$sig); SexCols <- c("F"="#F88B9D","M"="#8ECEFD"); st <- c("GSE27034","GSE250283","GSE229044","GSE282042","GSE23746")
# controprova del p con lm() su Z e covariate
x <- readRDS("../matrici_5_studi/matrici_5_studi.rds"); S <- x$campioni; k <- S[S$studio=="GSE27034"&S$gruppo=="Malato",]; for(g in c("RPS4Y1","PUDP")) { q <- summary(lm(x$espressione$GSE27034[g,k$campione]~I(k$sesso_genetico=="F")+k$set_originale))$coefficients[2,4]; cat(g,"p lm",signif(q,4),"p tabella",signif(A[insieme=="malati"&studio=="GSE27034"&gene==g,p],4),"\n") }
stopifnot(!anyNA(sig$IC_inf),all(sig$IC_inf<sig$SMD&sig$IC_sup>sig$SMD),all(sign(sig$IC_inf)==sign(sig$IC_sup)))
n <- unique(rbind(as.data.table(S)[,.(nF=sum(sesso_genetico=="F"),nM=sum(sesso_genetico=="M")),by=.(insieme=ifelse(gruppo=="Malato","malati","controlli"),studio)]))
print(sig[is.na(cromosoma),gene]); sig <- sig[!cromosoma%in%c("X","Y")]; sig[,dir:=ifelse(SMD>0,"F","M")]
one <- function(g,tit) { d <- merge(sig[insieme==g],n,by=c("insieme","studio")); L <- n[insieme==g]; L[,lab:=sprintf("%s\n%d F vs %d M",studio,nF,nM)]; lv <- L$lab[match(st,L$studio)]; d[,pan:=factor(L$lab[match(studio,L$studio)],lv)]
  setorder(d,studio,SMD); d[,id:=factor(paste(studio,gene,sep="|"),unique(paste(studio,gene,sep="|")))]; vu <- setdiff(st,unique(d$studio)); e <- data.table(pan=factor(L$lab[match(vu,L$studio)],lv),id=paste0(vu,"| "),SMD=0,testo=ifelse(vu=="GSE23746","No female\nsubjects","No gene with\nFDR < 0.05")); e[,id:=factor(id,c(levels(d$id),id))]; d[,id:=factor(as.character(id),levels(e$id))]
  ggplot(d,aes(SMD,id))+geom_vline(xintercept=0,colour="grey45",linewidth=.4)+geom_errorbar(aes(xmin=IC_inf,xmax=IC_sup),orientation="y",width=0,linewidth=.55,colour="grey40")+geom_point(aes(fill=dir,shape=dir),size=2.7,colour="grey20",stroke=.4,show.legend=TRUE)+
  geom_blank(data=e,aes(SMD,id))+geom_label(data=e,aes(SMD,id,label=testo),size=3.3,colour="grey30",fill="white",border.colour=NA)+
  facet_wrap(~pan,nrow=1,scales="free",drop=FALSE)+scale_y_discrete(labels=function(v) sub(".*\\|","",v))+scale_x_continuous(expand=expansion(mult=.06),breaks=scales::breaks_extended(4))+
  scale_fill_manual(values=SexCols,limits=c("F","M"),labels=c("Higher in F","Higher in M"),name=NULL,drop=FALSE)+scale_shape_manual(values=c(F=21,M=22),limits=c("F","M"),labels=c("Higher in F","Higher in M"),name=NULL)+
  labs(title=tit,x="SMD (F \u2212 M), Hedges g on z-scores, 95% CI",y=NULL)+theme_classic(base_size=11)+theme(strip.background=element_blank(),strip.text=element_text(face="bold",size=10.5,hjust=0),axis.text.y=element_text(face="italic",size=9,colour="black"),axis.text.x=element_text(size=9,colour="black"),plot.title=element_text(face="bold",size=13),panel.grid.major.y=element_line(colour="grey93",linewidth=.3),legend.text=element_text(size=11),panel.spacing.x=unit(.9,"lines")) }
p <- one("controlli","Controls: F vs M")/one("malati","Patients with atherosclerosis: F vs M")+plot_layout(guides="collect",heights=c(12,6))&theme(legend.position="bottom")
ggsave("../PBMC_forest_FvsM_no_XY.png",p,width=13.3,height=6.6,dpi=300,bg="white")
B <- A[testato==TRUE&!cromosoma%in%c("X","Y")]; B[,FDR_autosomi:=p.adjust(p,"BH"),by=.(insieme,studio)]
print(merge(sig[,.(insieme,studio,gene,cromosoma,n_F,n_M,SMD,IC_inf=round(IC_inf,2),IC_sup=round(IC_sup,2),p=signif(p,3),FDR=signif(FDR,3))],B[,.(insieme,studio,gene,FDR_autosomi=signif(FDR_autosomi,3))],by=c("insieme","studio","gene")))
print(B[,.(autosomici=.N,FDR_ricalcolata=sum(FDR_autosomi<.05)),by=.(insieme,studio)])
