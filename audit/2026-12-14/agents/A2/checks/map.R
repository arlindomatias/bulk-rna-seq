suppressPackageStartupMessages(library(org.Mm.eg.db))
cur <- keys(org.Mm.eg.db,"SYMBOL")
for (a in c("GSE178812","GSE216146")) {
  t <- read.csv(file.path("analysis_from_geo_data",a,"results/top_table.csv"), colClasses=c(gene_id="character"))
  miss <- t[!t$gene_id %in% cur,]
  al <- suppressMessages(AnnotationDbi::select(org.Mm.eg.db, keys=intersect(miss$gene_id, keys(org.Mm.eg.db,"ALIAS")), keytype="ALIAS", columns=c("SYMBOL","ENTREZID")))
  n <- table(al$ALIAS); al <- al[al$ALIAS %in% names(n)[n==1] & !al$SYMBOL %in% t$gene_id,]
  rec <- miss[miss$gene_id %in% al$ALIAS,]
  s <- read.delim(file.path("analysis_from_geo_data",a,"results/de_summary.tsv"))
  deg <- rec[!is.na(rec$padj) & rec$padj<0.05 & abs(rec$log2FoldChange)>0.5,]
  cat(a,"tested",nrow(t),"unmapped symbols",nrow(miss),"recoverable by unique alias",nrow(rec),"; of which DEGs",nrow(deg),"\n")
  print(head(paste(deg$gene_id, al$SYMBOL[match(deg$gene_id,al$ALIAS)], round(deg$log2FoldChange,2)),25))
  d <- t[!is.na(t$padj)&t$padj<0.05&abs(t$log2FoldChange)>0.5,]; cat("all DEGs",nrow(d),"DEGs unmapped",sum(!d$gene_id%in%cur),"\n")
  cat("suffix -1 tested:",sum(grepl("-1$",t$gene_id) & sub("-1$","",t$gene_id)%in% t$gene_id),"\n")
}
