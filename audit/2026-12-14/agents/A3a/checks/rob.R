suppressMessages({library(limma);library(fgsea);library(org.Mm.eg.db);library(org.Rn.eg.db);library(DESeq2)})
set.seed(1)
R <- "."
P <- list(tx="bulk_rna_seq_tximport",g178="analysis_from_geo_data/GSE178812",g216="analysis_from_geo_data/GSE216146",
          g236="analysis_from_geo_data/GSE236404",g267="analysis_from_geo_data/GSE267844",g325="analysis_from_geo_data/GSE325554")
for (nm in commandArgs(TRUE)) {
  d <- file.path(R,P[[nm]]); rat <- nm %in% c("g236","g267")
  db <- if (rat) org.Rn.eg.db else org.Mm.eg.db
  tt <- read.csv(file.path(d,"results/top_table.csv"))
  cd <- read.csv(file.path(d,"data/colData.csv"),check.names=FALSE)
  if (rat) { m <- read.csv(file.path(d,"results/log2_normalized_counts.csv"),check.names=FALSE)
    y <- as.matrix(m[,-(1:2)]); rownames(y) <- m$gene_id
  } else { dds <- readRDS(file.path(d,"data/dds.rds")); y <- assay(vst(dds, blind=TRUE, fitType="local")); cd <- as.data.frame(colData(dds)) 
    colnames(y)<-colnames(dds)}
  if (rat) { id <- intersect(c("sample_id","sample","Sample name"),names(cd))[1]; cd <- cd[match(colnames(y),cd[[id]]),] }
  g <- factor(cd$group); g <- relevel(g, ref=intersect(c("Saline","VEH","PBS","NC","Ctrl"),levels(g)))
  id <- rownames(y)
  key <- if (grepl("^ENS",id[1])) "ENSEMBL" else "SYMBOL"
  ez <- suppressMessages(mapIds(db, keys=sub("\\..*","",id), keytype=key, column="ENTREZID", multiVals="first"))
  keep <- !is.na(ez) & !duplicated(ez); y <- y[keep,]; ez <- unname(ez[keep])
  f <- list.files(file.path(d,"cache/kegg"),"link_pathway",full.names=TRUE)
  k <- read.delim(f,header=FALSE); k$p <- sub("path:","",k$V1); k$g <- sub(".*:","",k$V2)
  sets <- split(k$g,k$p); sets <- lapply(sets,intersect,ez); sets <- sets[lengths(sets)>=10 & lengths(sets)<=800]
  rownames(y) <- ez
  res <- read.csv(file.path(d,"results/GSEA_KEGG_full.csv"))
  X <- if ("batch" %in% names(cd) && nm=="g216") model.matrix(~cd$batch+g) else model.matrix(~g)
  co <- ncol(X)
  idx <- ids2indices(sets, rownames(y))
  tstat <- function(X,co) { fit <- eBayes(lmFit(y,X),trend=TRUE,robust=TRUE); fit$t[,co] }
  runfg <- function(t) as.data.frame(fgsea(sets,sort(t,decreasing=TRUE),eps=0,minSize=10,maxSize=800,nproc=1))
  obs <- runfg(tstat(X,co))
  c0 <- camera(y,idx,X,contrast=co,inter.gene.cor=NA)
  c1 <- camera(y,idx,X,contrast=co)
  fr <- fry(y,idx,X,contrast=co)
  sig <- obs$pathway[obs$padj<0.05]
  cat("\n=====",nm," n:",paste(table(g),collapse="+")," KEGG sets:",length(sets),"\n")
  cat("pipeline KEGG sig:",nrow(res)," re-run fgsea(limma t) sig:",length(sig),"\n")
  cat("camera (estimated cor) FDR<0.05:",sum(c0$FDR<0.05)," camera(cor=0.01):",sum(c1$FDR<0.05)," fry:",sum(fr$FDR<0.05),"\n")
  if (sum(c0$FDR<0.05)) print(head(c0[c0$FDR<0.05,],8))
  cc <- c0[grep("03010|00190|03040|04510|04512|03050|04110",rownames(c0)),]; print(cc)
  # label permutations (all distinct relabelings preserving group sizes; sampled if large)
  n <- length(g); n1 <- sum(g==levels(g)[2]); all <- choose(n,n1)
  combs <- if (all<=60) combn(n,n1,simplify=FALSE) else replicate(100, sort(sample(n,n1)), simplify=FALSE)
  obs_set <- sort(which(g==levels(g)[2]))
  nsig <- c()
  for (cb in combs) {
    if (identical(as.integer(cb),obs_set) || (n1*2==n && identical(as.integer(setdiff(seq_len(n),cb)),obs_set))) next
    gp <- factor(ifelse(seq_len(n) %in% cb,"b","a"))
    Xp <- if (nm=="g216") model.matrix(~cd$batch+gp) else model.matrix(~gp)
    o <- runfg(tstat(Xp,ncol(Xp))); nsig <- c(nsig,sum(o$padj<0.05,na.rm=TRUE))
  }
  cat("permuted labels: n perms",length(nsig)," sig sets median",median(nsig)," IQR",quantile(nsig,.25),quantile(nsig,.75),
      " max",max(nsig)," frac>= observed",mean(nsig>=length(sig))," frac with any",mean(nsig>0),"\n")
}
