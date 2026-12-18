# ============================================================
# SCRIPT 06: per-project summary panel (PCA, volcano, heatmap, GO BP and KEGG GSEA)
# One 180 mm wide figure drawn with patchwork from the result tables (no stitched PNGs), so it can be
# used as the first figure of a project report or a manuscript.
#   inputs : top_table, expression (normalized counts for DESeq2, log2 normalized counts for limma),
#            coldata, go (GSEA_GO_all_full.csv), kegg (GSEA_KEGG_full.csv),
#            camera_kegg (camera_KEGG.csv), marker_tests (marker_tests.tsv)
#   output : plot (plots/summary_panel.png)
# ============================================================
source(file.path(snakemake@scriptdir, "00_common.R"))
suppressPackageStartupMessages({
  library(patchwork)
  library(ggrepel)
})
inp <- snakemake@input
out <- snakemake@output

padj_cut <- cfg$de$padj
lfc_cut  <- cfg$de$lfc
is_limma <- identical(cfg$de$method, "limma")
n_heat_max <- 30     # genes in the heatmap
n_pca_genes <- 500   # most variable genes used for the PCA
n_terms <- 6         # GSEA terms per direction
col_up   <- "#CC0000"
col_down <- "#3399FF"
col_ns   <- "grey75"

### 1. Data -------------------------------------------------------------------
tt <- read_csv(inp$top_table, show_col_types = FALSE)
coldata <- read_csv(inp$coldata, show_col_types = FALSE) |>
  mutate(sample_id = as.character(sample_id), label = as.character(label),
         group = factor(group, levels = c(ref_level, trt_level)))
expr <- read_csv(inp$expression, show_col_types = FALSE)
stopifnot(all(coldata$sample_id %in% names(expr)))
mat <- as.matrix(expr[, coldata$sample_id])
rownames(mat) <- expr$gene_id
if (!is_limma) mat <- log2(mat + 1)   # limma tables are already log2(normalized + 1)
sample_label <- setNames(coldata$label, coldata$sample_id)

tt$deg <- is_deg(tt)
tt$dir <- ifelse(!tt$deg, "NS", ifelse(tt[[deg_lfc_col]] > 0, "Up", "Down"))
n_up <- sum(tt$dir == "Up")
n_down <- sum(tt$dir == "Down")
n_deg <- n_up + n_down
contrast <- paste(trt_level, "vs", ref_level)
message("DEGs: ", n_up, " up, ", n_down, " down")

# <figure name="summary_panel">
panel_theme <- theme_bw(base_size = 7) +
  theme(plot.title = element_text(size = 7.5, face = "bold", lineheight = 0.95),
        plot.subtitle = element_text(size = 6.5, lineheight = 0.95),
        axis.text = element_text(size = 6), axis.title = element_text(size = 7),
        legend.text = element_text(size = 6), legend.title = element_text(size = 6.5),
        legend.key.size = unit(3, "mm"), legend.margin = margin(0, 0, 0, 0),
        panel.grid.minor = element_blank(), plot.tag = element_text(size = 11, face = "bold"),
        plot.title.position = "plot")

wrap <- function(x, width) vapply(strwrap(x, width = width, simplify = FALSE),
                                  paste, character(1), collapse = "\n")

# Message panel used when a table is empty.
blank_panel <- function(title, msg) {
  ggplot() + annotate("text", x = 0, y = 0, label = msg, size = 2.4, colour = "grey30") +
    labs(title = title) + theme_void(base_size = 7) +
    theme(plot.title = element_text(size = 7.5, face = "bold"), plot.title.position = "plot")
}

## A. PCA -----------------------------------------------------------------------
top_var <- head(order(apply(mat, 1, var), decreasing = TRUE), n_pca_genes)
pca <- prcomp(t(mat[top_var, ]), center = TRUE, scale. = FALSE)
pct <- round(100 * pca$sdev^2 / sum(pca$sdev^2))
pca_df <- data.frame(PC1 = pca$x[, 1], PC2 = pca$x[, 2], sample_id = rownames(pca$x)) |>
  left_join(coldata[, c("sample_id", "label", "group")], by = "sample_id")
covariates <- unlist(cfg$covariates)   # the first model covariate (e.g. batch) is the point shape
if (length(covariates)) {
  pca_df$covariate <- factor(coldata[[covariates[1]]][match(pca_df$sample_id, coldata$sample_id)])
}
p_pca <- ggplot(pca_df, aes(PC1, PC2, colour = group, label = label)) +
  (if (length(covariates)) geom_point(aes(shape = covariate), size = 1.8) else geom_point(size = 1.8)) +
  geom_text_repel(size = 2, show.legend = FALSE, min.segment.length = 0.2, segment.size = 0.2,
                  max.overlaps = Inf, box.padding = 0.25) +
  scale_colour_manual(values = group_colors) +
  scale_x_continuous(expand = expansion(mult = 0.15)) +
  scale_y_continuous(expand = expansion(mult = 0.15)) +
  labs(title = "PCA", subtitle = wrap(paste0("log2(expr + 1), ", min(n_pca_genes, nrow(mat)), " most variable genes"), 30),
       x = paste0("PC1 (", pct[1], "%)"), y = paste0("PC2 (", pct[2], "%)"), colour = NULL, shape = covariates[1]) +
  panel_theme + theme(legend.position = "bottom", legend.box.margin = margin(-4, 0, 0, 0))

## B. Volcano -------------------------------------------------------------------
vd <- tt[!is.na(tt$padj) & !is.na(tt[[deg_lfc_col]]), ]
vd$x <- vd[[deg_lfc_col]]
vd$y <- -log10(pmax(vd$padj, 1e-300))
vd$dir <- factor(vd$dir, levels = c("NS", "Down", "Up"))
vd <- vd[order(vd$dir), ]   # DEGs drawn on top
lab_df <- head(vd[vd$deg, ][order(vd[vd$deg, ]$padj), ], 6)
vol_title <- wrap(sprintf("%s: %d up / %d down", contrast, n_up, n_down), 38)
vol_sub <- if (n_deg == 0) sprintf("no DEG at FDR < %s", padj_cut) else
  sprintf("padj < %s, |log2FC| > %s", padj_cut, lfc_cut)
p_vol <- ggplot(vd, aes(x, y, colour = dir)) +
  geom_hline(yintercept = -log10(padj_cut), linetype = "dashed", linewidth = 0.25, colour = "grey40") +
  geom_vline(xintercept = c(-lfc_cut, lfc_cut), linetype = "dashed", linewidth = 0.25, colour = "grey40") +
  geom_point(aes(size = dir != "NS"), alpha = 0.6, stroke = 0) +
  scale_size_manual(values = c(`TRUE` = 0.7, `FALSE` = 0.3), guide = "none") +
  geom_text_repel(data = lab_df, aes(label = label), size = 2, colour = "black", fontface = "italic",
                  min.segment.length = 0.1, segment.size = 0.2, max.overlaps = Inf, box.padding = 0.2) +
  scale_colour_manual(values = c(NS = col_ns, Down = col_down, Up = col_up), guide = "none") +
  # keep the FDR line in view even when no gene reaches it
  expand_limits(y = -log10(padj_cut) * 1.15) +
  labs(title = vol_title, subtitle = vol_sub,
       x = paste0("log2FC (", trt_level, " vs ", ref_level, if (!is_limma) ", apeglm", ")"),
       y = expression(-log[10]~"padj")) +
  panel_theme

## C. Heatmap -------------------------------------------------------------------
if (n_deg >= 2) {
  hm_ids <- head(tt$gene_id[tt$deg][order(tt$padj[tt$deg])], n_heat_max)
  hm_title <- if (n_deg > length(hm_ids)) sprintf("Top %d of %d DEGs", length(hm_ids), n_deg) else
    sprintf("All %d DEGs", n_deg)
  hm_sub <- sprintf("padj < %s, |log2FC| > %s", padj_cut, lfc_cut)
} else {
  hm_ids <- head(tt$gene_id[order(tt$pvalue, na.last = NA)], n_heat_max)
  hm_title <- sprintf("Top %d genes by p-value", length(hm_ids))
  hm_sub <- sprintf("%d DEG%s at FDR < %s: genes shown are NOT significant", n_deg,
                    if (n_deg != 1) "s" else "", padj_cut)
}
hm_ids <- intersect(hm_ids, rownames(mat))
z <- t(scale(t(mat[hm_ids, , drop = FALSE])))
z <- z[!apply(z, 1, function(r) any(is.na(r))), , drop = FALSE]   # constant genes
if (nrow(z) >= 2) {
  gene_order <- hclust(dist(z))$order
  samp_order <- hclust(dist(t(z)))$order
  rn <- make.unique(tt$label[match(rownames(z), tt$gene_id)])
  hm_df <- data.frame(gene = factor(rep(rn, ncol(z)), levels = rev(rn[gene_order])),
                      sample = factor(rep(colnames(z), each = nrow(z)), levels = colnames(z)[samp_order]),
                      z = as.vector(z))
  x_lab <- unname(sample_label[levels(hm_df$sample)])
  x_col <- unname(group_colors[as.character(coldata$group[match(levels(hm_df$sample), coldata$sample_id)])])
  p_hm <- ggplot(hm_df, aes(sample, gene, fill = pmax(pmin(z, 2), -2))) +
    geom_tile() +
    scale_fill_gradient2(low = col_down, mid = "white", high = col_up, midpoint = 0, limits = c(-2, 2),
                         name = "row z-score") +
    scale_x_discrete(labels = x_lab, expand = c(0, 0)) +
    scale_y_discrete(expand = c(0, 0)) +
    labs(title = hm_title, subtitle = wrap(hm_sub, 32), x = NULL, y = NULL) +
    panel_theme +
    theme(axis.text.y = element_text(size = if (nrow(z) > 20) 4.5 else 5.5, face = "italic"),
          axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, colour = x_col,
                                     size = if (ncol(z) > 12) 4.8 else 5.5),
          axis.ticks = element_blank(), panel.grid = element_blank(), panel.border = element_blank(),
          legend.position = "bottom", legend.key.width = unit(5, "mm"), legend.key.height = unit(2.5, "mm"),
          legend.title.position = "top", legend.title = element_text(size = 6.5, hjust = 0.5),
          legend.box.margin = margin(-4, 0, 0, 0))
} else {
  p_hm <- blank_panel(hm_title, "Not enough variable genes for a heatmap")
}

## D, E. GSEA lollipops ---------------------------------------------------------
gsea_panel <- function(df, title) {
  if (is.null(df) || !nrow(df)) return(blank_panel(title, "No GSEA result"))
  df <- df[!is.na(df$NES) & !is.na(df$p.adjust), ]
  df$Description <- sub(" - [A-Z][a-z]+ [a-z]+( \\(.*\\))?$", "", df$Description)   # KEGG species suffix
  sel <- bind_rows(df[df$NES > 0, ] |> arrange(p.adjust) |> head(n_terms),
                   df[df$NES < 0, ] |> arrange(p.adjust) |> head(n_terms))
  if (!nrow(sel)) return(blank_panel(title, "No GSEA result"))
  sel$dir <- ifelse(sel$NES > 0, "Up", "Down")
  desc <- ifelse(nchar(sel$Description) > 75, paste0(substr(sel$Description, 1, 72), "..."), sel$Description)
  sel$term <- wrap(desc, 34)
  sel <- sel[order(sel$NES), ]
  sel$term <- factor(make.unique(sel$term), levels = make.unique(sel$term))
  ggplot(sel, aes(NES, term, colour = dir)) +
    geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey40") +
    geom_segment(aes(x = 0, xend = NES, yend = term), linewidth = 0.5) +
    geom_point(aes(size = -log10(p.adjust))) +
    scale_colour_manual(values = c(Up = col_up, Down = col_down), guide = "none") +
    scale_size_continuous(range = c(1, 3), name = expression(-log[10]~"FDR")) +
    scale_x_continuous(expand = expansion(mult = 0.1)) +
    labs(title = title,
         x = paste0("NES (<- ", ref_level, " | ", trt_level, " ->)"), y = NULL) +
    panel_theme +
    theme(axis.text.y = element_text(size = 5.5, lineheight = 0.85), legend.position = "bottom",
          legend.box.margin = margin(-4, 0, 0, 0), panel.grid.major.y = element_blank())
}
read_or_null <- function(f) tryCatch(read_csv(f, show_col_types = FALSE), error = function(e) NULL)
go <- read_or_null(inp$go)
if (!is.null(go) && nrow(go)) go <- go[go$ONTOLOGY == "BP", ]
p_go   <- gsea_panel(go, paste0("GO BP, top ", n_terms, " per direction (GSEA)"))
p_kegg <- gsea_panel(read_or_null(inp$kegg), paste0("KEGG, top ", n_terms, " per direction (GSEA)"))

## Caption under D/E: camera cross-check and composition warning ----------------
cam <- read_or_null(inp$camera_kegg)
cap <- if (!is.null(cam) && nrow(cam)) {
  sprintf("Preranked GSEA is descriptive: camera (accounts for inter-gene correlation) finds %d of %d KEGG sets at FDR < 0.05.",
          sum(cam$FDR < 0.05, na.rm = TRUE), nrow(cam))
} else "Preranked GSEA is descriptive; no camera result available for KEGG."
mk <- tryCatch(read_tsv(inp$marker_tests, show_col_types = FALSE), error = function(e) NULL)
if (!is.null(mk) && nrow(mk) && "flag" %in% names(mk)) {
  flagged <- mk$marker_set[as.character(mk$flag) %in% c("TRUE", "True", "true")]
  if (length(flagged)) cap <- paste0(cap, "\nComposition warning: ", paste(flagged, collapse = ", "))
}
message("Caption: ", cap)

## Assemble ---------------------------------------------------------------------
# Two nested rows so the panel areas of the top and bottom row are not aligned to each other;
# the tags are set per panel (nested patchworks would restart the lettering).
top <- wrap_plots(p_pca + labs(tag = "A"), p_vol + labs(tag = "B"), p_hm + labs(tag = "C"),
                  nrow = 1, widths = c(1, 1.1, 1.1))
# wrap_elements(full =) keeps the long term labels of D/E from widening the left gutter of panel A.
bottom <- wrap_plots(wrap_elements(full = p_go + labs(tag = "D")),
                     wrap_elements(full = p_kegg + labs(tag = "E")), nrow = 1)
fig <- (top / bottom) + plot_layout(heights = c(1.05, 1)) +
  plot_annotation(caption = cap, title = cfg$title,
                  theme = theme(plot.caption = element_text(size = 6.5, hjust = 0, lineheight = 1.1),
                                plot.title = element_text(size = 9, face = "bold"))) &
  theme(plot.background = element_rect(fill = "white", colour = NA))
ggsave(out$plot, plot = fig, width = 7.1, height = 7.6, units = "in", dpi = 300, bg = "white")
# </figure>
message("Wrote ", out$plot)
