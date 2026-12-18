suppressMessages({library(org.Mm.eg.db); library(AnnotationDbi); library(dplyr); library(readr)})
r <- ""
gm <- read_csv(paste0(r,"meta_analysis/results/gene_map.csv"), show_col_types=FALSE)
a <- gm$SYMBOL[gm$dataset=="GSE178812" & gm$map_status=="alias"]
tab <- suppressMessages(AnnotationDbi::select(org.Mm.eg.db, keys=a, keytype="ALIAS", columns=c("ENTREZID","ENSEMBL","SYMBOL")))
n <- tab %>% group_by(ALIAS) %>% summarise(ne=n_distinct(ENTREZID), syms=paste(unique(SYMBOL),collapse="/"))
cat("alias-mapped genes:", length(a), "| alias shared by >1 Entrez gene:", sum(n$ne>1), "\n")
print(head(as.data.frame(n[n$ne>1,]),20))
# symbols unmapped for enrichment (current-symbol only) and recoverable by alias
for (p in c("GSE178812","GSE216146")) {
  tt <- read_csv(paste0(r,"analysis_from_geo_data/",p,"/results/top_table.csv"), show_col_types=FALSE)
  un <- tt$gene_id[!tt$gene_id %in% keys(org.Mm.eg.db,"SYMBOL")]
  al <- un[un %in% keys(org.Mm.eg.db,"ALIAS")]
  crit <- tt$padj<0.05 & abs(tt$log2FoldChange)>0.5
  cat(p,"unmapped symbols:",length(un),"recoverable as alias:",length(al),"| among DEGs unmapped:",sum(crit & tt$gene_id %in% un, na.rm=TRUE),
      "| unmapped in top 500 |stat|:", sum(un %in% tt$gene_id[order(-abs(tt$stat))][1:500]), "\n")
}
