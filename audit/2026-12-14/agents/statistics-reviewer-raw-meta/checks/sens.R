suppressPackageStartupMessages(library(DESeq2))
S <- "audit/2026-12-14/agents"
txi <- readRDS("raw_reads_processing/data/txi_gene.rds"); s <- read.delim("raw_reads_processing/data/samples.tsv")
s <- s[match(colnames(txi$counts), s$run),]; s$group <- factor(ifelse(s$condition=="AC-T","ACT","Saline"), c("Saline","ACT"))
run <- function(keep){ t2 <- txi; for(m in c("counts","abundance","length")) t2[[m]] <- txi[[m]][,keep]
 d <- DESeqDataSetFromTximport(t2, s[keep,], ~group); d <- d[rowSums(counts(d)>=10)>=min(table(s$group[keep])),]
 d <- DESeq(d, fitType="local", quiet=TRUE); as.data.frame(results(d, contrast=c("group","ACT","Saline"), alpha=.05)) }
deg <- function(r) rownames(r)[!is.na(r$padj) & r$padj<.05 & abs(r$log2FoldChange)>.5]
all <- run(rep(TRUE,nrow(s))); ex <- run(s$run!="SRR33247678")
cat("full", length(deg(all)), "excl XO", length(deg(ex)), "shared", length(intersect(deg(all),deg(ex))), "\n")
cm <- intersect(rownames(all),rownames(ex)); cat("stat cor", cor(all[cm,"stat"], ex[cm,"stat"], use="c"), "\n")
# comparison with the authors' deposited count matrix
a <- read.csv(gzfile(file.path(S,"data-auditor/dl/authors.csv.gz")), check.names=FALSE)
cat(names(a), sep="\n")
m <- as.matrix(a[,-(1:2)]); rownames(m) <- a[["Ensembl Gene ID"]]; m <- m[!duplicated(rownames(m)),]
mine <- txi$counts; rownames(mine) <- sub("\\..*","",rownames(mine)); com <- intersect(rownames(m), rownames(mine))
k <- rowMeans(mine[com,])>50; C <- cor(log2(mine[com,][k,]+1), log2(m[com,][k,]+1)); map <- colnames(C)[rank(as.integer(s$mouse_id))]
print(data.frame(run=rownames(C), author=map, r=round(apply(C,1,max),4), mouse=s$mouse_id))
m <- m[, map]; colnames(m) <- s$run; storage.mode(m) <- "integer"
d <- DESeqDataSetFromMatrix(m, s, ~group); d <- d[rowSums(counts(d)>=10)>=5,]; d <- DESeq(d, fitType="local", quiet=TRUE)
au <- as.data.frame(results(d, contrast=c("group","ACT","Saline"), alpha=.05))
rownames(all) <- sub("\\..*","",rownames(all))
cm <- intersect(rownames(au), rownames(all))
cat("common", length(cm), "lfc pearson", cor(au[cm,"log2FoldChange"], all[cm,"log2FoldChange"], use="c"), "stat spearman", cor(au[cm,"stat"], all[cm,"stat"], use="c", method="spearman"), "\n")
x <- deg(au); y <- deg(all); cat("authors-matrix DEGs", length(x), "ours", length(y), "shared", length(intersect(x,y)), "sign agree", mean(sign(au[intersect(x,y),"log2FoldChange"])==sign(all[intersect(x,y),"log2FoldChange"])), "\n")
mm <- round(mine[, s$run]); storage.mode(mm) <- "integer"
d <- DESeqDataSetFromMatrix(mm, s, ~group); d <- d[rowSums(counts(d)>=10)>=5,]; d <- DESeq(d, fitType="local", quiet=TRUE)
nf <- as.data.frame(results(d, contrast=c("group","ACT","Saline"), alpha=.05)); cat("ours, no length offset DEGs", length(deg(nf)), "shared with authors", length(intersect(deg(nf),x)), "\n")
k2 <- cm[au[cm,"baseMean"]>50 & all[cm,"baseMean"]>50]; cat("lfc pearson baseMean>50", cor(au[k2,"log2FoldChange"], all[k2,"log2FoldChange"]), length(k2), "\n")
