# ============================================================
# SCRIPT 02: RNA-SEQ QUALITY CONTROL AND DIFFERENTIAL ANALYSIS
# ============================================================
source(file.path(snakemake@scriptdir, "00_common.R"))
suppressPackageStartupMessages({
  library(DESeq2)
  library(pheatmap)
  library(EnhancedVolcano)
  library(qqman)
})
out <- snakemake@output

dds <- readRDS(snakemake@input$dds)
padj_cut <- cfg$de$padj
lfc_cut  <- cfg$de$lfc

### 1. Filter and fit --------------------------------------------------------
# tximport gives estimated (fractional) counts; the filter uses the rounded counts of the dds.
min_samples <- cfg$filter$min_samples %||% min(table(dds$group))
keep <- rowSums(counts(dds) >= cfg$filter$min_count) >= min_samples
message("Filter: >= ", cfg$filter$min_count, " counts in >= ", min_samples,
        " samples -> ", sum(keep), " of ", nrow(dds), " genes")
dds <- dds[keep, ]
dds <- DESeq(dds, fitType = cfg$de$fit_type)
saveRDS(dds, out$dds)

coef_name <- paste0("group_", trt_level, "_vs_", ref_level)
message("Coefficients: ", paste(resultsNames(dds), collapse = ", "))
stopifnot(coef_name %in% resultsNames(dds))

res     <- results(dds, contrast = c("group", trt_level, ref_level), alpha = padj_cut)
res_shr <- lfcShrink(dds, coef = coef_name, res = res, type = "apeglm")
summary(res)

ann <- as.data.frame(mcols(dds)[, c("gene_id", "SYMBOL")])
tt <- data.frame(ann, as.data.frame(res), log2FoldChange_shrunk = res_shr$log2FoldChange,
                 row.names = NULL, check.names = FALSE)
tt$label <- gene_label(tt$SYMBOL, tt$gene_id)
tt <- tt[order(tt$padj, tt$pvalue), ]
deg_rule <- deg_criterion(tt)
sig_col <- deg_rule$col
sig_cut <- deg_rule$cut
lfc_col <- deg_rule$lfc_col
tt_filtered <- tt[is_deg(tt, deg_rule), ]
if (!nrow(tt_filtered)) message("No gene with padj < ", padj_cut, " and |", lfc_col, "| > ", lfc_cut,
                                ": no DEGs")

write_csv(tt, out$top_table)

de_summary <- tibble(
  contrast   = paste(trt_level, "vs", ref_level),
  design     = deparse(design(dds)),
  samples    = ncol(dds),
  genes_tested = nrow(tt),
  padj_cutoff  = padj_cut,
  deg_criterion = sig_col,
  deg_cutoff    = sig_cut,
  lfc_cutoff   = lfc_cut,
  lfc_column   = lfc_col,
  deg_up   = sum(tt_filtered[[lfc_col]] > 0),
  deg_down = sum(tt_filtered[[lfc_col]] < 0),
  padj_only = sum(tt$padj < padj_cut, na.rm = TRUE)
)
write_tsv(de_summary, out$summary)
print(as.data.frame(de_summary))

norm_counts <- counts(dds, normalized = TRUE)
write_csv(data.frame(gene_id = rownames(norm_counts), SYMBOL = mcols(dds)$SYMBOL,
                     round(norm_counts, 3), check.names = FALSE),
          out$norm_counts)

### 2. QC plots ---------------------------------------------------------------
message("Creating QC and DEG plots")
sample_labels <- setNames(dds$label, colnames(dds))
vsd <- vst(dds, blind = TRUE)

# <figure name="pca_vst">
# PCA
pca_data   <- plotPCA(vsd, intgroup = "group", returnData = TRUE)
percentVar <- round(100 * attr(pca_data, "percentVar"))
pca_data$label <- sample_labels[pca_data$name]

# Model covariates (e.g. batch): the first one is the point shape, all of them annotate the heatmaps.
covariates <- unlist(cfg$covariates)
if (length(covariates)) pca_data$covariate <- factor(colData(dds)[pca_data$name, covariates[1]])

pca <- ggplot(pca_data, aes(x = PC1, y = PC2, color = group, label = label)) +
  (if (length(covariates)) geom_point(aes(shape = covariate), size = 4) else geom_point(size = 4)) +
  ggrepel::geom_text_repel(size = 3, show.legend = FALSE) +
  scale_color_manual(values = group_colors) +
  labs(x = paste0("PC1: ", percentVar[1], "% variance"),
       y = paste0("PC2: ", percentVar[2], "% variance"),
       color = "Group", shape = covariates[1]) +
  coord_fixed() +
  theme_bw(base_size = 12)
ggsave(out$pca, plot = pca, width = 6, height = 5, dpi = 300)
# </figure>

# <figure name="sample_distances">
# Sample-to-sample distances (VST)
annot_col  <- data.frame(Group = dds$group, row.names = colnames(dds))
for (cv in covariates) annot_col[[cv]] <- factor(colData(dds)[rownames(annot_col), cv])
annot_cols <- list(Group = group_colors)
dist_mat <- as.matrix(dist(t(assay(vsd))))
dimnames(dist_mat) <- list(sample_labels[rownames(dist_mat)], sample_labels[colnames(dist_mat)])
rownames(annot_col) <- sample_labels[rownames(annot_col)]
pheatmap(dist_mat,
         clustering_distance_rows = as.dist(dist_mat),
         clustering_distance_cols = as.dist(dist_mat),
         annotation_col = annot_col, annotation_colors = annot_cols,
         color = colorRampPalette(c("#08306B", "#F7FBFF"))(100),
         main = "Euclidean distance between samples (VST)",
         filename = out$sample_dist, width = 7, height = 6)
# </figure>

# <figure name="marker_genes">
# Marker genes (e.g. sex and cell type markers) per sample
markers <- unlist(cfg$plots$marker_genes)
# Output declared by the Snakefile only when plots.marker_genes lists genes.
if (length(markers)) {
  mk_idx  <- which(mcols(dds)$SYMBOL %in% markers)
  mk_df <- as.data.frame(norm_counts[mk_idx, , drop = FALSE])
  mk_df$SYMBOL <- mcols(dds)$SYMBOL[mk_idx]
  mk_df <- mk_df |>
    pivot_longer(-SYMBOL, names_to = "sample", values_to = "count") |>
    mutate(label = factor(sample_labels[sample], levels = sample_labels),
           group = dds$group[match(sample, colnames(dds))])
  not_found <- setdiff(markers, mk_df$SYMBOL)
  if (length(not_found)) message("Marker genes absent after filtering: ",
                                 paste(not_found, collapse = ", "))
  p_mk <- ggplot(mk_df, aes(x = label, y = log2(count + 1), fill = group)) +
    geom_col() +
    facet_wrap(~ SYMBOL, scales = "free_y") +
    scale_fill_manual(values = group_colors) +
    labs(x = NULL, y = "log2(normalized counts + 1)", fill = "Group",
         title = "Marker genes",
         caption = if (length(not_found)) paste("Filtered out / absent:",
                                                paste(not_found, collapse = ", "))) +
    theme_bw(base_size = 10) +
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1))
  ggsave(out$markers, plot = p_mk, width = 9, height = 6, dpi = 300)
}
# </figure>

# <figure name="volcano">
# Volcano plot
# Colors = the DEG set; x = the fold change used by the DEG rule, so the dashed lines match it.
deg_v <- is_deg(tt, deg_rule)
keyvals <- ifelse(deg_v & tt[[lfc_col]] > 0, "#CC0000", ifelse(deg_v & tt[[lfc_col]] < 0, "#3399FF", "gray"))
names(keyvals) <- ifelse(keyvals == "#CC0000", "Up",
                         ifelse(keyvals == "#3399FF", "Down", "NS"))

vp <- EnhancedVolcano(tt,
                      lab = tt$label,
                      x = lfc_col,
                      y = sig_col,
                      xlab = bquote(~Log[2]~ "fold change (apeglm)"),
                      ylab = bquote(~-Log[10]~ "FDR"),
                      # Long titles are wrapped so they are not cut at the figure edge.
                      title = paste(strwrap(cfg$title, width = 55), collapse = "\n"),
                      subtitle = sprintf("%s vs %s%s: %d up, %d down (padj < %s, |log2FC| > %s)", trt_level, ref_level,
                                         if (identical(cfg$de$method, "limma")) " (limma-trend)" else "",
                                         sum(keyvals == "#CC0000"), sum(keyvals == "#3399FF"), padj_cut, lfc_cut),
                      titleLabSize = 15,
                      subtitleLabSize = 11,
                      caption = paste("Total genes:", nrow(tt)),
                      pCutoff = sig_cut,
                      FCcutoff = lfc_cut,
                      pointSize = 1.0,
                      labSize = 3,
                      colCustom = keyvals,
                      colAlpha = 0.5,
                      legendLabSize = 7,
                      legendIconSize = 7,
                      drawConnectors = TRUE,
                      widthConnectors = 0.3,
                      max.overlaps = 15)
ggsave(out$volcano, plot = vp, width = 8, height = 7, units = "in", dpi = 300)
# </figure>

# <figure name="heatmap">
# Heatmap: top genes by FDR (DEGs first; capped so the plot stays legible)
n_max <- cfg$plots$heatmap_max_genes
hm_genes <- head(tt_filtered$gene_id, n_max)
hm_title <- paste0("Top ", length(hm_genes), " of ", nrow(tt_filtered), " DEGs")
if (length(hm_genes) < 2) {
  # Fewer than 2 DEGs: show the top-ranked genes by p-value for orientation only.
  hm_genes <- head(tt$gene_id[order(tt$pvalue, na.last = NA)], n_max)
  hm_title <- paste0(nrow(tt_filtered), " DEG", if (nrow(tt_filtered) != 1) "s", " at FDR < ", padj_cut,
                     ": top ", length(hm_genes), " genes by p-value (not all significant)")
}
hm_mat <- assay(vsd)[hm_genes, , drop = FALSE]
rownames(hm_mat) <- tt$label[match(hm_genes, tt$gene_id)]
colnames(hm_mat) <- sample_labels[colnames(hm_mat)]
pheatmap(hm_mat,
         annotation_col    = annot_col,
         annotation_colors = annot_cols,
         show_rownames = TRUE,
         cluster_rows  = TRUE,
         cluster_cols  = TRUE,
         scale         = "row",
         fontsize      = 8,
         main          = paste0(hm_title, "\nColor: row z-score of VST counts"),
         filename = out$heatmap, width = 6,
         height = min(4 + 0.13 * length(hm_genes), 14))
# </figure>

# <figure name="pvalue_histogram">
# Histogram of the raw (unadjusted) p-values: flat under the null, with a peak near 0 for true effects.
histo <- ggplot(tt, aes(x = pvalue)) +
  geom_histogram(binwidth = 0.025, fill = "skyblue", color = "black",
                 boundary = 0, na.rm = TRUE) +
  geom_hline(yintercept = sum(!is.na(tt$pvalue)) * 0.025, linetype = "dashed") +
  labs(title = "Distribution of unadjusted p-values",
       subtitle = "Dashed line: expected count per bin if no gene were differentially expressed",
       x = "p-value (unadjusted)", y = "Number of genes") +
  theme_classic()
ggsave(out$pvalue_hist, plot = histo, width = 8, height = 5, units = "in", dpi = 300)
# </figure>

# <figure name="boxplot">
# Box plot of normalized counts, colored by group
meta <- data.frame(sample = colnames(dds), group = dds$group,
                   label = factor(sample_labels, levels = sample_labels))
df_long <- as.data.frame(norm_counts) |>
  rownames_to_column("gene_id") |>
  pivot_longer(-gene_id, names_to = "sample", values_to = "expression") |>
  left_join(meta, by = "sample")

bp <- ggplot(df_long, aes(x = label, y = log2(expression + 1), fill = group)) +
  geom_boxplot(width = 0.6, outlier.shape = NA) +
  scale_fill_manual(values = group_colors) +
  labs(title = "Normalized expression",
       x = NULL, y = "log2(normalized counts + 1)", fill = "Group") +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1))
ggsave(out$boxplot, plot = bp, width = 8, height = 5, units = "in", dpi = 300)
# </figure>

# <figure name="QQPlot">
# QQ-Plot
png(out$qqplot, width = 6, height = 6, units = "in", res = 300)
qqman::qq(tt$pvalue[!is.na(tt$pvalue)])
dev.off()
# </figure>

# <figure name="MAplot">
# MA plot (shrunken log2FC); colors = the DEG set (same rule as the DEG table and the volcano).
ma_df <- tt[tt$baseMean > 0, ]
deg_ma <- is_deg(ma_df, deg_rule)
ma_df$sig <- factor(ifelse(!deg_ma, "ns", ifelse(ma_df[[lfc_col]] > 0, "Up", "Down")),
                    levels = c("Up", "Down", "ns"))
ma_df <- ma_df[order(ma_df$sig != "ns"), ]   # DEGs drawn on top
n_out <- sum(abs(ma_df$log2FoldChange_shrunk) > 3, na.rm = TRUE)

p_ma <- ggplot(ma_df, aes(x = baseMean, y = log2FoldChange_shrunk, color = sig)) +
  geom_point(size = 0.8, alpha = 0.6, na.rm = TRUE) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_hline(yintercept = c(-lfc_cut, lfc_cut), linetype = "dotted", colour = "grey40") +
  scale_x_log10() +
  scale_y_continuous(limits = c(-3, 3), oob = scales::squish) +
  scale_color_manual(values = c("Up" = "#CC0000", "Down" = "#3399FF", "ns" = "grey70"), drop = FALSE) +
  labs(x = "Mean of normalized counts (log10)",
       y = "log2 fold change (apeglm)",
       color = NULL,
       title = "MA plot",
       caption = if (n_out) paste(n_out, "genes with |log2FC| > 3 drawn at the plot edge")) +
  theme_classic(base_size = 12)
ggsave(out$ma, plot = p_ma, width = 6, height = 5, dpi = 300)
# </figure>

# <figure name="dispersion_plot">
# Dispersion plot
png(out$dispersion, width = 6, height = 5, units = "in", res = 300)
plotDispEsts(dds, main = "Dispersion estimates")
dev.off()
# </figure>

# <figure name="density_counts">
# Normalized counts density
df_dens <- df_long |> mutate(log2_expr = log2(expression + 1))
p_dens <- ggplot(df_dens, aes(x = log2_expr, color = label, linetype = group)) +
  geom_density(linewidth = 0.7) +
  labs(x = "log2(normalized counts + 1)", y = "Density", color = "Sample",
       title = "Density of normalized counts") +
  theme_classic(base_size = 12)
ggsave(out$density, plot = p_dens, width = 7, height = 5, dpi = 300)
# </figure>

# <figure name="cooks_distance">
# Cook's distance
cooks <- assays(dds)[["cooks"]]
colnames(cooks) <- sample_labels[colnames(cooks)]
png(out$cooks, width = 7, height = 5, units = "in", res = 300)
par(mar = c(8, 4.5, 3, 1))
boxplot(log10(cooks), range = 0, las = 2,
        ylab = "log10(Cook's distance)", main = "Cook's distance")
dev.off()
# </figure>
