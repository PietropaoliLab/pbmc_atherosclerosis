# 07 - Forest plot F vs M per studio (controlli sopra, malati sotto) e tabella con p non corretta e FDR
set.seed(2026); suppressMessages({library(data.table);library(ggplot2);library(patchwork)})
r <- readRDS("test.rds"); A <- r$A; sig <- copy(r$sig); SexCols <- c("F"="#F88B9D","M"="#8ECEFD"); st <- c("GSE27034","GSE250283","GSE229044","GSE282042","GSE23746")
# controprova del p con lm() su Z e covariate
x <- readRDS("../matrici_5_studi/matrici_5_studi.rds"); S <- x$campioni; k <- S[S$studio=="GSE27034"&S$gruppo=="Malato",]; for(g in c("RPS4Y1","PUDP")) { q <- summary(lm(x$espressione$GSE27034[g,k$campione]~I(k$sesso_genetico=="F")+k$set_originale))$coefficients[2,4]; cat(g,"p lm",signif(q,4),"p tabella",signif(A[insieme=="malati"&studio=="GSE27034"&gene==g,p],4),"\n") }
stopifnot(!anyNA(sig$IC_inf),all(sig$IC_inf<sig$SMD&sig$IC_sup>sig$SMD),all(sign(sig$IC_inf)==sign(sig$IC_sup)))
n <- unique(rbind(as.data.table(S)[,.(nF=sum(sesso_genetico=="F"),nM=sum(sesso_genetico=="M")),by=.(insieme=ifelse(gruppo=="Malato","malati","controlli"),studio)]))
sig[,dir:=ifelse(SMD>0,"F","M")]
one <- function(g,tit) { d <- merge(sig[insieme==g],n,by=c("insieme","studio")); L <- n[insieme==g]; L[,lab:=sprintf("%s\n%d F vs %d M",studio,nF,nM)]; lv <- L$lab[match(st,L$studio)]; d[,pan:=factor(L$lab[match(studio,L$studio)],lv)]
  setorder(d,studio,SMD); d[,id:=factor(paste(studio,gene,sep="|"),unique(paste(studio,gene,sep="|")))]; e <- data.table(pan=factor(lv[5],lv),id=factor("GSE23746| ",c(levels(d$id),"GSE23746| ")),SMD=0); d[,id:=factor(as.character(id),levels(e$id))]
  ggplot(d,aes(SMD,id))+geom_vline(xintercept=0,colour="grey45",linewidth=.4)+geom_errorbar(aes(xmin=IC_inf,xmax=IC_sup),orientation="y",width=0,linewidth=.55,colour="grey40")+geom_point(aes(fill=dir,shape=dir),size=2.7,colour="grey20",stroke=.4)+
  geom_blank(data=e,aes(SMD,id))+geom_label(data=e,aes(SMD,id),label="No female\nsubjects",size=3.3,colour="grey30",fill="white",border.colour=NA)+
  facet_wrap(~pan,nrow=1,scales="free",drop=FALSE)+scale_y_discrete(labels=function(v) sub(".*\\|","",v))+scale_x_continuous(expand=expansion(mult=.06),breaks=scales::breaks_extended(4))+
  scale_fill_manual(values=SexCols,breaks=c("F","M"),labels=c("Higher in F","Higher in M"),name=NULL,drop=FALSE)+scale_shape_manual(values=c(F=21,M=22),breaks=c("F","M"),labels=c("Higher in F","Higher in M"),name=NULL)+
  labs(title=tit,x="SMD (F \u2212 M), Hedges g on z-scores, 95% CI",y=NULL)+theme_classic(base_size=11)+theme(strip.background=element_blank(),strip.text=element_text(face="bold",size=10.5,hjust=0),axis.text.y=element_text(face="italic",size=9,colour="black"),axis.text.x=element_text(size=9,colour="black"),plot.title=element_text(face="bold",size=13),panel.grid.major.y=element_line(colour="grey93",linewidth=.3),legend.text=element_text(size=11),panel.spacing.x=unit(.9,"lines")) }
p <- one("controlli","Controls: F vs M")/one("malati","Patients with atherosclerosis: F vs M")+plot_layout(guides="collect",heights=c(21,17))&theme(legend.position="bottom")
ggsave("../PBMC_forest_FvsM.png",p,width=13.3,height=9.6,dpi=300,bg="white")
A[testato==FALSE,c("p","FDR"):=NA]; al <- merge(A,sig[,.(insieme,studio,gene,IC_inf,IC_sup)],by=c("insieme","studio","gene"),all.x=TRUE)
o <- al[,.(gruppo=insieme,studio,gene,entrez,cromosoma,n_F,n_M,SMD,SE,IC95_inf=round(IC_inf,3),IC95_sup=round(IC_sup,3),p,FDR,direzione=ifelse(SMD>0,"Higher in F","Higher in M"),testato)]; setorder(o,gruppo,studio,p,na.last=TRUE)
rs <- A[testato==TRUE,.(geni_testati=.N,p_minore_0.05=sum(p<.05),FDR_minore_0.05=sum(FDR<.05),di_cui_X_o_Y=sum(FDR<.05&cromosoma%in%c("X","Y")),altri_cromosomi=sum(FDR<.05&!cromosoma%in%c("X","Y"))),by=.(gruppo=insieme,studio,n_F,n_M)]; print(rs)
print(o[!is.na(FDR)&FDR<.05&!cromosoma%in%c("X","Y"),.(gruppo,studio,gene,cromosoma,n_F,SMD,p=signif(p,2),FDR=signif(FDR,2))])
s2 <- o[!is.na(FDR)&FDR<.05,!"testato"]; writexl::write_xlsx(list(Riepilogo=rs,Significativi_FDR=s2,Controlli_p_minore_0.05=o[gruppo=="controlli"&testato&p<.05,!"testato"],Malati_p_minore_0.05=o[gruppo=="malati"&testato&p<.05,!"testato"]),"../PBMC_FvsM_p_e_FDR.xlsx")
for(g in c("controlli","malati")) fwrite(o[gruppo==g],paste0("test_completo_",g,".csv.gz"))
