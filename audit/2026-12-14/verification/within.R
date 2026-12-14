suppressMessages(library(DESeq2))
R <- "bulk_rna_seq_tximport"
dds <- readRDS(file.path(R, "data/dds.rds")); tt <- read.csv(file.path(R, "results/top_table.csv"))
sym <- setNames(tt$SYMBOL, tt$gene_id)
v <- assay(vst(dds, blind = TRUE, fitType = "local")); g <- as.character(dds$group)
score <- function(mk) { ids <- names(sym)[sym %in% mk]; colMeans(t(scale(t(v[ids, , drop = FALSE])))) }
thal <- c("Tcf7l2","Shox2","Gbx2","Prkcd","Lef1","Slc17a6","Synpo2","Zic1")
hipp <- c("Prox1","C1ql2","Dsp","Spink8","Fibcd1","Zbtb20","Hpca","Neurod6")
s_th <- score(thal); s_hi <- score(hipp)
cat("hippocampal score by group:", round(tapply(s_hi, g, mean), 2), " t-test p", signif(t.test(s_hi ~ g)$p.value, 2), "\n")
cat("thalamic score by group:   ", round(tapply(s_th, g, mean), 2), " t-test p", signif(t.test(s_th ~ g)$p.value, 2), "\n\n")
deg <- tt[which(tt$padj < 0.05 & abs(tt$log2FoldChange) > 0.5 & !tt$SYMBOL %in% c(thal, hipp)), ]
down <- deg$gene_id[deg$log2FoldChange < 0]; up <- deg$gene_id[deg$log2FoldChange > 0]
# expression-matched random genes (same baseMean decile distribution as the down DEGs)
bm <- setNames(tt$baseMean, tt$gene_id); dec <- cut(bm, quantile(bm, 0:10/10, na.rm = TRUE), include.lowest = TRUE)
names(dec) <- names(bm); set.seed(1)
matched <- unlist(lapply(split(down, dec[down]), function(x) {
  pool <- setdiff(names(dec)[dec == dec[x[1]]], c(deg$gene_id)); sample(pool, min(length(pool), 5 * length(x))) }))
for (grp in c("Saline", "ACT")) {
  k <- g == grp
  r <- function(sc, ids) { x <- cor(t(v[ids, k]), sc[k]); x[is.finite(x)] }
  cat(sprintf("Within %s only (n = %d), correlation with the THALAMIC score:\n", grp, sum(k)))
  for (nm in c("down", "up", "matched")) { x <- r(s_th, get(nm))
    cat(sprintf("  %-8s n=%4d  median r = %5.2f   frac r>0.5 = %.2f   frac r<-0.5 = %.2f\n", nm, length(x), median(x), mean(x > .5), mean(x < -.5))) }
  x <- r(s_hi, down); cat(sprintf("  down DEGs vs HIPPOCAMPAL score: median r = %5.2f\n\n", median(x)))
}
