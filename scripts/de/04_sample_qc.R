# ============================================================
# SCRIPT 04: SAMPLE COMPOSITION QC (rule sample_qc)
# Checks whether the samples of the two groups contain comparable tissue before the DE results are read
# as expression changes. For every marker set of config qc.marker_sets (regions next to the hippocampus,
# meninges, choroid plexus, blood, ...) it scores each sample as the mean z-score of the log expression of
# the set's genes, and tests the group difference (Welch t test). It also records per-sample covariates
# that the sensitivity models (05_robustness.R) can use: mitochondrial read fraction, PC1/PC2 of the 500
# most variable genes and, for single-cell pseudobulk projects, cell-type fractions.
# Outputs: results/sample_qc.tsv (one row per sample), results/marker_tests.tsv (one row per marker set),
# plots/marker_scores.png.
# ============================================================
source(file.path(snakemake@scriptdir, "00_common.R"))
out <- snakemake@output
limma_project <- identical(cfg$de$method, "limma")
suppressPackageStartupMessages({
  library(SummarizedExperiment)
  if (!limma_project) library(DESeq2)
})

### 1. Expression -----------------------------------------------------------------
# DE genes and log values: DESeq2 projects use log2(normalized counts + 1) of the tested genes; limma projects
# use the log2 table of the limma step. Mitochondrial fraction: all genes of the unfiltered input.
if (limma_project) {
  le <- read_csv(snakemake@input$expression, show_col_types = FALSE)
  logexpr <- as.matrix(le[, -(1:2)])
  rownames(logexpr) <- le$gene_id
  symbols <- setNames(le$SYMBOL, le$gene_id)
  raw <- readRDS(snakemake@input$raw)
  all_values <- assay(raw, "normalized")
  all_symbols <- rowData(raw)$SYMBOL
} else {
  nc <- read_csv(snakemake@input$expression, show_col_types = FALSE)
  logexpr <- log2(as.matrix(nc[, -(1:2)]) + 1)
  rownames(logexpr) <- nc$gene_id
  symbols <- setNames(nc$SYMBOL, nc$gene_id)
  raw <- readRDS(snakemake@input$raw)
  all_values <- counts(raw)
  all_symbols <- mcols(raw)$SYMBOL
}
coldata <- read_csv(snakemake@input$coldata, show_col_types = FALSE) |> as.data.frame()
coldata$group <- factor(coldata$group, levels = c(ref_level, trt_level))
stopifnot(setequal(colnames(logexpr), coldata$sample_id))
logexpr <- logexpr[, coldata$sample_id, drop = FALSE]
all_values <- all_values[, coldata$sample_id, drop = FALSE]

### 2. Per-sample covariates ----------------------------------------------------------
qc <- data.frame(sample_id = coldata$sample_id, label = coldata$label, group = coldata$group)

# Mitochondrially encoded genes (symbols mt-*/Mt-*): fraction of all counts / normalized values.
mito <- grepl(cfg$qc$mito_pattern %||% "^mt-", all_symbols, ignore.case = TRUE)
qc$mito_fraction <- if (any(mito)) colSums(all_values[mito, , drop = FALSE]) / colSums(all_values) else NA_real_
message("Mitochondrial genes: ", sum(mito), if (!any(mito)) " (none in the table: mito_fraction is NA)")

# PCA of the 500 most variable genes (the same view as the PCA plot of the DE step).
top_var <- head(order(apply(logexpr, 1, var), decreasing = TRUE), 500)
pc <- prcomp(t(logexpr[top_var, ]))
qc$pc1 <- pc$x[, 1]
qc$pc2 <- pc$x[, 2]

# Cell-type fractions of single-cell pseudobulk projects (results/cell_composition.csv of the prepare step).
comp_file <- snakemake@input$composition %||% ""
if (length(comp_file) && nzchar(comp_file)) {
  comp <- read_csv(comp_file, show_col_types = FALSE) |>
    filter(!excluded) |>
    group_by(sample) |>
    mutate(fraction = cells / sum(cells)) |>
    ungroup()
  frac <- comp |>
    mutate(sample_id = sample, cell_type = paste0("frac_", make.names(cell_type))) |>
    dplyr::select(sample_id, cell_type, fraction) |>
    pivot_wider(names_from = cell_type, values_from = fraction, values_fill = 0)
  qc <- left_join(qc, frac, by = "sample_id")
}

### 3. Marker-set scores ---------------------------------------------------------------
sets <- lapply(cfg$qc$marker_sets, unlist)
by_symbol <- split(names(symbols), toupper(symbols))
z <- t(scale(t(logexpr)))
tests <- list()
for (s in names(sets)) {
  ids <- unlist(by_symbol[toupper(sets[[s]])], use.names = FALSE)
  ids <- ids[ids %in% rownames(z) & is.finite(rowSums(z[ids, , drop = FALSE]))]
  found <- unique(symbols[ids])
  if (length(ids) < 2) {
    message("Marker set ", s, ": fewer than 2 genes tested (", length(ids), "); skipped")
    next
  }
  score <- colMeans(z[ids, , drop = FALSE])
  qc[[paste0("score_", s)]] <- score
  a <- score[coldata$group == ref_level]
  b <- score[coldata$group == trt_level]
  p <- if (length(a) > 1 && length(b) > 1) t.test(b, a)$p.value else NA_real_
  lfc <- median(rowMeans(logexpr[ids, coldata$group == trt_level, drop = FALSE]) -
                  rowMeans(logexpr[ids, coldata$group == ref_level, drop = FALSE]))
  tests[[s]] <- data.frame(
    marker_set = s, genes_found = length(found), genes = paste(sort(found), collapse = ", "),
    mean_score_reference = mean(a), mean_score_treated = mean(b), difference = mean(b) - mean(a),
    median_log2FC = lfc, welch_p = p,
    groups_separated = max(a) < min(b) || max(b) < min(a))
}
tests <- bind_rows(tests)
# BH over the marker sets. A set is flagged when it differs after BH and has at least 3 genes. Complete
# separation of the groups alone is not a flag: with 3 + 3 samples it happens by chance for 1 set in 10, with
# 2 + 2 for 1 in 3; it is reported in `groups_separated`.
tests$welch_padj <- p.adjust(tests$welch_p, method = "BH")
tests$flag <- !is.na(tests$welch_padj) & tests$welch_padj < 0.05 & tests$genes_found >= 3
write_tsv(qc, out$qc)
write_tsv(tests, out$tests)
print(tests[, c("marker_set", "genes_found", "difference", "median_log2FC", "welch_p", "groups_separated")])

### 4. Plot ---------------------------------------------------------------------------------
# <figure name="marker_scores">
score_cols <- grep("^score_", names(qc), value = TRUE)
long <- qc |>
  dplyr::select(sample_id, label, group, all_of(score_cols)) |>
  pivot_longer(all_of(score_cols), names_to = "marker_set", values_to = "score") |>
  mutate(marker_set = sub("^score_", "", marker_set))
facet_lab <- setNames(sprintf("%s (p = %s, BH %s)%s%s", tests$marker_set, signif(tests$welch_p, 2),
                              signif(tests$welch_padj, 2), ifelse(tests$flag, " *", ""),
                              ifelse(tests$groups_separated, " \u2020", "")),
                      tests$marker_set)
long$marker_set <- factor(long$marker_set, levels = tests$marker_set)   # config order, as in the table
p_mk <- ggplot(long, aes(x = group, y = score, colour = group)) +
  geom_hline(yintercept = 0, colour = "grey70") +
  geom_jitter(width = 0.12, height = 0, size = 2.5, alpha = 0.85) +
  stat_summary(fun = mean, geom = "crossbar", width = 0.45, colour = "black", linewidth = 0.3) +
  facet_wrap(~ marker_set, scales = "free_y", labeller = as_labeller(facet_lab)) +
  scale_colour_manual(values = group_colors) +
  labs(x = NULL, y = "Marker score (mean z-score of log expression)", colour = "Group",
       title = "Tissue and contamination marker scores per sample",
       subtitle = "Welch t test, BH over the marker sets; * = BH < 0.05 with >= 3 genes; \u2020 = the groups do not overlap") +
  theme_bw(base_size = 11) +
  theme(legend.position = "bottom")
n_sets <- length(unique(long$marker_set))
ggsave(out$plot, plot = p_mk, width = 10, height = 2.6 * ceiling(n_sets / 3) + 1.2, dpi = 300)
# </figure>
