suppressPackageStartupMessages({library(fgsea); library(org.Mm.eg.db); library(readr)})
gm <- read.csv("meta_analysis/results/gene_map.csv")
ds <- c(GSE295281="bulk_rna_seq_tximport", GSE178812="analysis_from_geo_data/GSE178812", GSE236404="analysis_from_geo_data/GSE236404",
        GSE267844="analysis_from_geo_data/GSE267844", GSE325554="analysis_from_geo_data/GSE325554", GSE216146="analysis_from_geo_data/GSE216146")
st <- lapply(names(ds), function(n){ t <- read.csv(file.path(ds[n],"results/top_table.csv"))
  key <- if (n=="GSE216146") unname(suppressMessages(mapIds(org.Mm.eg.db, as.character(t$gene_id),"ENSEMBL","SYMBOL"))) else { g <- gm[gm$dataset==n,]; g$key[match(t$gene_id,g$gene_id)] }
  v <- setNames(t$stat, key); v <- v[!is.na(v) & !is.na(names(v)) & names(v)!=""]; v[!duplicated(names(v))] }); names(st) <- names(ds)
u <- Reduce(union, lapply(st,names))
go <- suppressMessages(AnnotationDbi::select(org.Mm.eg.db, keys=u, keytype="ENSEMBL", columns=c("GOALL","ONTOLOGYALL")))
go <- go[!is.na(go$GOALL) & go$ONTOLOGYALL=="BP",]; sets <- lapply(split(go$ENSEMBL, go$GOALL), unique)
set.seed(1)
nes <- lapply(st, function(v){ r <- fgsea(sets, sort(v,decreasing=TRUE), minSize=15, maxSize=500, eps=1e-10, nproc=1); as.data.frame(r)[,c("pathway","NES","padj")] })
P <- Reduce(function(a,b) merge(a,b,by="pathway",all=TRUE), lapply(names(nes), function(n) setNames(nes[[n]], c("pathway",paste0("NES_",n),paste0("padj_",n)))))
write.csv(P, file.path("audit/2026-12-14/agents/statistics-reviewer-raw-meta","gobp_nes.csv"), row.names=FALSE)
M <- as.matrix(P[,paste0("NES_",names(ds))]); colnames(M) <- names(ds)
cat("GO BP NES spearman\n"); print(round(cor(M,use="pairwise",method="spearman"),2))
G <- sapply(st, function(v) v[u]); cat("gene stat spearman\n"); print(round(cor(G,use="pairwise",method="spearman"),2))
sig <- sapply(names(ds), function(n) sign(P[[paste0("NES_",n)]]) * (P[[paste0("padj_",n)]]<0.05)); sig[is.na(sig)] <- 0
up <- rowSums(sig>0); dn <- rowSums(sig<0)
cat("sig sets per dataset", colSums(sig!=0), "\n"); cat("same-direction in >=4:", sum((up>=4&dn==0)|(dn>=4&up==0)), " conflicting (>=2 each way):", sum(up>=2&dn>=2), " sig in >=4:", sum(up+dn>=4), "\n")
n <- suppressMessages(AnnotationDbi::select(GO.db::GO.db, keys=P$pathway, keytype="GOID", columns="TERM"))$TERM
for (i in order(-pmax(up-dn,dn-up))[1:25]) cat(n[i], paste(sig[i,], collapse=" "), "\n")
