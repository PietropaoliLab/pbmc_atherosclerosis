# 00b - Hartung-Knapp and prediction intervals with metafor: independent check of metaT() in 00_funzioni.R (read by script 02)
set.seed(2026); suppressMessages({library(data.table);library(metafor);library(parallel)}); options(width=210)
g <- readRDS("../../01_upstream/malattia/geni.rds"); RES <- list()
for(l in c("tutti","uomini","donne")){ q <- g$OUT[[l]]$q[auto==TRUE]
 a <- g$OUT[[l]]$A[gene%in%q$gene]; sp <- split(a[,.(gene,SMD,v)],by="gene")
 r <- rbindlist(mclapply(sp,function(d){ f <- function(test) tryCatch(rma.uni(d$SMD,d$v,method="REML",test=test,control=list(maxiter=1000,stepadj=.5)),error=function(e) NULL); z <- f("z"); h <- f("adhoc"); if(is.null(z)|is.null(h)) return(data.table(gene=d$gene[1],k=nrow(d))); pr <- if(nrow(d)>2) predict(h) else NULL; data.table(gene=d$gene[1],k=nrow(d),b=z$b[1],p=z$pval,I2=z$I2,tau2=z$tau2,p_hk=h$pval,hk_lo=h$ci.lb,hk_hi=h$ci.ub,pi_lo=if(is.null(pr)) NA_real_ else pr$pi.lb,pi_hi=if(is.null(pr)) NA_real_ else pr$pi.ub) },mc.cores=12),fill=TRUE)
 cat(l,"metafor: failed",sum(is.na(r$p)),"\n"); RES[[l]] <- r }
saveRDS(RES,"../hk.rds")
