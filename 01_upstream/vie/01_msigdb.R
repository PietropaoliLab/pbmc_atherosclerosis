# 01 - Hallmark, Reactome and GO BP gene sets from MSigDB (2025.1.Hs through msigdbr, which downloads them)
if(file.exists("msigdb.rds")) quit("no")
x <- as.data.frame(msigdbr::msigdbr(species="Homo sapiens")); print(unique(x$db_version)); x <- x[x$gs_collection=="H"|x$gs_subcollection%in%c("CP:REACTOME","GO:BP"),]
saveRDS(x[,c("gs_collection","gs_subcollection","gs_name","gs_exact_source","gene_symbol","ncbi_gene","ensembl_gene")],"msigdb.rds")
