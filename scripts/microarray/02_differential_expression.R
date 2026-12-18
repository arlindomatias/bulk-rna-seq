# ============================================================
# SCRIPT 02: normalization, QC and differential expression (limma, two-colour common-reference design)
# 1. Background correction (normexp + offset), print-tip loess within arrays, scaling between arrays.
# 2. Probe filter: Entrez ID + A above the empty-spot level in >= filter.min_samples arrays.
# 3. M = log2(sample / common reference); lmFit(~ 0 + group) with the duplicate spots of each probe handled
#    by duplicateCorrelation (ndups), contrasts.fit for every config `contrasts:`, eBayes, plus an F-test of
#    any difference between groups.
# Every DE table has the bulk-rna-seq columns (gene_id, SYMBOL, log2FoldChange, lfcSE, stat, pvalue, padj)
# so the enrichment and report steps read them the same way; gene_id = Entrez ID, rows = probes.
# ============================================================
source(file.path(snakemake@scriptdir, "00_common.R"))
suppressPackageStartupMessages({
  library(limma)
  library(pheatmap)
  library(EnhancedVolcano)
  library(patchwork)
})
out  <- snakemake@output
acfg <- cfg$arrays
lfc_cut <- cfg$de$lfc

RG <- readRDS(snakemake@input$rg)
coldata <- read_csv(snakemake@input$coldata, show_col_types = FALSE) |>
  filter(sample_id %in% colnames(RG)) |>
  mutate(group = factor(group, levels = group_levels))
coldata <- coldata[match(colnames(RG), coldata$sample_id), ]
labels <- setNames(coldata$label, coldata$sample_id)
ndups <- acfg$ndups %||% 1

### 1. Normalization -------------------------------------------------------------
RGb <- backgroundCorrect(RG, method = acfg$background %||% "normexp", offset = acfg$background_offset %||% 0,
                         verbose = FALSE)
MA_raw <- normalizeWithinArrays(RGb, method = "none")
MA <- normalizeWithinArrays(RGb, method = acfg$within %||% "printtiploess")
if ((acfg$between %||% "none") != "none") MA <- normalizeBetweenArrays(MA, method = acfg$between)
message("Normalization: background ", acfg$background, " (offset ", acfg$background_offset, "), within ",
        acfg$within, ", between ", acfg$between)

genes <- MA$genes
is_gene <- !genes$control & !is.na(genes$platform_id)

# <figure name="ma_arrays">
# M vs A of every array before (raw, background-corrected) and after normalization, gene spots only.
ma_long <- function(obj, step) {
  bind_rows(lapply(seq_len(ncol(obj)), function(j)
    tibble(array = labels[colnames(obj)[j]], A = obj$A[is_gene, j], M = obj$M[is_gene, j],
           w = obj$weights[is_gene, j])))  |>
    filter(w > 0, is.finite(A), is.finite(M)) |>
    mutate(step = step)
}
ma_df <- bind_rows(ma_long(MA_raw, "1. background-corrected"), ma_long(MA, "2. normalized")) |>
  mutate(array = factor(array, levels = coldata$label))
p_ma_arr <- ggplot(ma_df, aes(A, M)) +
  geom_point(size = 0.05, alpha = 0.15, colour = "grey30") +
  geom_smooth(aes(colour = step), method = "loess", span = 0.4, se = FALSE, linewidth = 0.6,
              data = ma_df |> group_by(array, step) |> slice_sample(n = 4000) |> ungroup()) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  facet_grid(step ~ array) +
  scale_colour_manual(values = c("#CC0000", "#0066CC"), guide = "none") +
  coord_cartesian(ylim = c(-4, 4)) +
  labs(x = "A = average log2 intensity", y = "M = log2(sample / reference)") +
  theme_bw(base_size = 8)
save_plot(out$ma_arrays, p_ma_arr, width = 18, height = 4.5)
# </figure>

# <figure name="boxplot_M">
# Distribution of M per array before and after normalization
p_box <- ggplot(ma_df, aes(x = array, y = M, fill = step)) +
  geom_boxplot(outlier.shape = NA, width = 0.7) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  coord_cartesian(ylim = c(-3, 3)) +
  scale_fill_manual(values = c("#F4A582", "#92C5DE")) +
  labs(x = NULL, y = "M", fill = NULL) +
  theme_classic(base_size = 11) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1), legend.position = "top")
save_plot(out$boxplot, p_box, width = 9, height = 5)
# </figure>

### 2. Probe filter ---------------------------------------------------------------
empty <- genes$empty
empty_A <- MA$A[empty, , drop = FALSE]
min_A <- quantile(empty_A[MA$weights[empty, ] >= 0 & is.finite(empty_A)], cfg$filter$empty_quantile %||% 0.95,
                  na.rm = TRUE)
message("Empty spots: ", sum(empty), " | A threshold (", cfg$filter$empty_quantile, " quantile): ", round(min_A, 2))

# Probe-level summaries over the duplicate spots (weights 0 count as missing)
pid <- genes$platform_id
spot_A <- MA$A; spot_A[MA$weights == 0] <- NA
probe_A <- rowsum(ifelse(is.na(spot_A), 0, spot_A), ifelse(is.na(pid), "_none", pid), reorder = FALSE) /
  pmax(rowsum((!is.na(spot_A)) * 1, ifelse(is.na(pid), "_none", pid), reorder = FALSE), 1)
probe_A[rowsum((!is.na(spot_A)) * 1, ifelse(is.na(pid), "_none", pid), reorder = FALSE) == 0] <- NA

spots_per_probe <- table(pid[is_gene])
probe_ok <- data.frame(platform_id = names(spots_per_probe), n_spots = as.integer(spots_per_probe)) |>
  mutate(entrez = !is.na(genes$ENTREZID[match(platform_id, pid)]),
         expressed = rowSums(probe_A[platform_id, , drop = FALSE] > min_A, na.rm = TRUE) >= cfg$filter$min_samples,
         keep = n_spots == ndups & entrez & expressed)
filter_summary <- tibble(
  step = c("gene probes on the array", paste0("spotted ", ndups, " times"), "with an Entrez ID",
           paste0("A > empty-spot level in >= ", cfg$filter$min_samples, " arrays"), "kept"),
  probes = c(nrow(probe_ok), sum(probe_ok$n_spots == ndups), sum(probe_ok$n_spots == ndups & probe_ok$entrez),
             sum(probe_ok$n_spots == ndups & probe_ok$expressed), sum(probe_ok$keep)))
write_tsv(filter_summary, out$filter_summary)
print(as.data.frame(filter_summary))

# <figure name="intensity_filter">
# Density of A for gene spots and empty spots, with the filter threshold
dens_df <- bind_rows(
  tibble(A = as.vector(MA$A[is_gene, ]), spot = "gene probes"),
  tibble(A = as.vector(empty_A), spot = "empty spots")) |> filter(is.finite(A))
p_dens <- ggplot(dens_df, aes(A, colour = spot)) +
  geom_density(linewidth = 0.8) +
  geom_vline(xintercept = min_A, linetype = "dashed") +
  annotate("text", x = min_A, y = Inf, vjust = 1.5, hjust = -0.05,
           label = paste0("threshold A = ", round(min_A, 2))) +
  scale_colour_manual(values = c("gene probes" = "#2a78d6", "empty spots" = "grey50")) +
  labs(x = "A = average log2 intensity (all arrays)", y = "Density", colour = NULL) +
  theme_classic(base_size = 12)
save_plot(out$intensity_filter, p_dens, width = 7, height = 4.5)
# </figure>

# Spots of the kept probes, ordered so the duplicates of a probe are adjacent (ndups, spacing = 1)
sel <- which(is_gene & pid %in% probe_ok$platform_id[probe_ok$keep])
sel <- sel[order(pid[sel], sel)]
M <- MA$M[sel, , drop = FALSE]
W <- MA$weights[sel, , drop = FALSE]
G <- genes[sel, ]
message("Spots in the model: ", length(sel), " (", length(sel) / ndups, " probes)")

# Probe-level M (weighted mean of the duplicates) for the QC plots and the output table
Mw <- M; Mw[W == 0] <- NA
probe_M <- Reduce(`+`, lapply(seq_len(ndups), function(k) {
  x <- Mw[seq(k, nrow(Mw), by = ndups), , drop = FALSE]; ifelse(is.na(x), 0, x)
})) / pmax(Reduce(`+`, lapply(seq_len(ndups), function(k) !is.na(Mw[seq(k, nrow(Mw), by = ndups), , drop = FALSE]))), 1)
probe_ann <- G[seq(1, nrow(G), by = ndups), c("platform_id", "ENTREZID", "SYMBOL", "gene_name", "refseq")]
rownames(probe_M) <- probe_ann$platform_id
write_csv(data.frame(probe_ann, round(probe_M, 4), check.names = FALSE) |>
            rename_with(~ labels[.x], any_of(names(labels))),
          out$normalized)

### 3. Check against the authors' normalized values (GEO VALUE) ---------------------
gv <- read_csv(snakemake@input$geo_values, show_col_types = FALSE)
gv <- gv[match(rownames(probe_M), gv$platform_id), ]
geo_check <- bind_rows(lapply(seq_len(nrow(coldata)), function(j) {
  s <- coldata$sample_id[j]
  partner <- strsplit(coldata$partner_gsm[j], ";")[[1]]
  geo <- rowMeans(as.matrix(gv[, c(s, partner)]), na.rm = TRUE)
  ok <- is.finite(geo) & is.finite(probe_M[, s])
  tibble(sample_id = s, label = labels[s], probes = sum(ok),
         pearson = cor(geo[ok], probe_M[ok, s]), spearman = cor(geo[ok], probe_M[ok, s], method = "spearman"),
         spot_replicates_pearson = cor(gv[[s]], gv[[partner[1]]], use = "complete.obs"))
}))
write_tsv(geo_check, out$geo_check)
print(as.data.frame(geo_check))

### 4. Model ------------------------------------------------------------------------
design <- model.matrix(~ 0 + group, data = coldata)
colnames(design) <- levels(coldata$group)
rownames(design) <- coldata$sample_id
cmat <- makeContrasts(contrasts = contrasts, levels = design)
colnames(cmat) <- names(contrasts)

dupcor <- if (ndups > 1) duplicateCorrelation(M, design, ndups = ndups, spacing = 1, weights = W) else
  list(consensus.correlation = NA, atanh.correlations = NULL)
message("Duplicate-spot consensus correlation: ", round(dupcor$consensus.correlation, 3))
fit <- lmFit(M, design, ndups = ndups, spacing = 1, weights = W,
             correlation = if (ndups > 1) dupcor$consensus.correlation else NULL)
fit$genes <- G[seq(1, nrow(G), by = ndups), ]   # lmFit takes no annotation for a matrix: one row per probe
stopifnot(nrow(fit$genes) == nrow(fit))
# A matrix fit sets Amean to the mean of M; the intensity is A (mean over arrays of the probe-level A).
# The residual variance falls with A, so it drives the eBayes trend (de.trend) and the MA plots.
fit$Amean <- unname(rowMeans(probe_A[fit$genes$platform_id, , drop = FALSE], na.rm = TRUE))
message("Correlation of residual SD with A: ", round(cor(fit$Amean, sqrt(fit$sigma), use = "complete.obs"), 2))
fit2 <- eBayes(contrasts.fit(fit, cmat), robust = isTRUE(cfg$de$robust %||% TRUE),
               trend = isTRUE(cfg$de$trend %||% TRUE))
saveRDS(list(fit = fit, fit2 = fit2, design = design, contrasts = cmat,
             duplicate_correlation = dupcor$consensus.correlation, min_A = min_A), out$fit)
message("Residual df: ", unique(fit$df.residual)[1], " | prior df (median): ", signif(median(fit2$df.prior), 3))

de_table <- function(coef) {
  tt <- topTable(fit2, coef = coef, number = Inf, sort.by = "none", confint = FALSE)
  out_tt <- tibble(probe_id = tt$platform_id, gene_id = tt$ENTREZID, SYMBOL = tt$SYMBOL,
                   gene_name = tt$gene_name, AveExpr = tt$AveExpr, log2FoldChange = tt$logFC,
                   lfcSE = fit2$stdev.unscaled[, coef] * sqrt(fit2$s2.post),
                   stat = tt$t, pvalue = tt$P.Value, padj = tt$adj.P.Val, B = tt$B)
  out_tt$label <- ifelse(is.na(out_tt$SYMBOL), out_tt$probe_id, out_tt$SYMBOL)
  arrange(out_tt, padj, pvalue)
}
tables <- setNames(lapply(names(contrasts), de_table), names(contrasts))
for (k in names(contrasts)) write_csv(tables[[k]], out$tables[[match(k, names(contrasts))]])

# F-test: any difference between the groups (all contrasts together)
ft <- topTable(fit2, coef = names(contrasts), number = Inf, sort.by = "none")
f_tab <- tibble(probe_id = ft$platform_id, gene_id = ft$ENTREZID, SYMBOL = ft$SYMBOL, AveExpr = ft$AveExpr,
                F = ft$F, pvalue = ft$P.Value, padj = ft$adj.P.Val)
for (k in names(contrasts)) f_tab[[paste0("log2FC_", k)]] <- ft[[k]]
f_tab <- arrange(f_tab, padj, pvalue)
write_csv(f_tab, out$f_test)

summary_tab <- bind_rows(lapply(names(contrasts), function(k) {
  tt <- tables[[k]]; rule <- deg_criterion(tt); h <- de_hits(tt)
  tibble(contrast = k, comparison = contrasts[[k]], arrays = sum(abs(cmat[, k]) > 0 & TRUE),
         probes_tested = nrow(tt), genes_tested = n_distinct(tt$gene_id),
         padj_cutoff = cfg$de$padj, deg_criterion = rule$col, deg_cutoff = rule$cut, lfc_cutoff = lfc_cut,
         deg_up = sum(h$log2FoldChange > 0), deg_down = sum(h$log2FoldChange < 0),
         genes_up = n_distinct(h$gene_id[h$log2FoldChange > 0]),
         genes_down = n_distinct(h$gene_id[h$log2FoldChange < 0]),
         padj_only = sum(tt$padj < cfg$de$padj, na.rm = TRUE),
         duplicate_correlation = round(dupcor$consensus.correlation, 4))
}))
summary_tab$arrays <- vapply(names(contrasts), function(k)
  sum(coldata$group %in% rownames(cmat)[cmat[, k] != 0]), integer(1))
summary_tab <- bind_rows(summary_tab, tibble(
  contrast = "any", comparison = "F-test, all contrasts", arrays = nrow(coldata),
  probes_tested = nrow(f_tab), genes_tested = n_distinct(f_tab$gene_id), padj_cutoff = cfg$de$padj,
  deg_criterion = "padj", deg_cutoff = cfg$de$padj, padj_only = sum(f_tab$padj < cfg$de$padj, na.rm = TRUE),
  duplicate_correlation = round(dupcor$consensus.correlation, 4)))
write_tsv(summary_tab, out$summary)
print(as.data.frame(summary_tab))

### 5. QC and DE plots ------------------------------------------------------------
annot_col  <- data.frame(Group = coldata$group, row.names = coldata$label)
annot_cols <- list(Group = group_colors)
probe_M_l <- probe_M; colnames(probe_M_l) <- labels[colnames(probe_M)]

# <figure name="pca">
# PCA of probe-level M (500 most variable probes)
top_var <- head(order(apply(probe_M_l, 1, var, na.rm = TRUE), decreasing = TRUE), 500)
pc <- prcomp(t(probe_M_l[top_var, ]))
pv <- round(100 * pc$sdev^2 / sum(pc$sdev^2))
pca_df <- data.frame(pc$x[, 1:2], label = rownames(pc$x), group = coldata$group)
p_pca <- ggplot(pca_df, aes(PC1, PC2, colour = group, label = label)) +
  geom_point(size = 4) +
  ggrepel::geom_text_repel(size = 3, show.legend = FALSE) +
  scale_colour_manual(values = group_colors) +
  labs(x = paste0("PC1: ", pv[1], "% variance"), y = paste0("PC2: ", pv[2], "% variance"), colour = "Group") +
  coord_fixed() +
  theme_bw(base_size = 12)
save_plot(out$pca, p_pca, width = 7, height = 5.5)
# </figure>

# <figure name="sample_distances">
# Euclidean distances between arrays (probe-level M)
dmat <- as.matrix(dist(t(probe_M_l)))
pheatmap(dmat, clustering_distance_rows = as.dist(dmat), clustering_distance_cols = as.dist(dmat),
         annotation_col = annot_col, annotation_colors = annot_cols,
         color = colorRampPalette(c("#08306B", "#F7FBFF"))(100),
         main = "Euclidean distance between arrays (M)", filename = out$sample_dist, width = 7.5, height = 6.5)
# </figure>

# <figure name="mean_variance">
# Residual standard deviation vs average intensity (limma plotSA)
save_base_plot(out$mean_variance, plotSA(fit2, main = "Residual SD vs average log2 intensity (A)",
                                         xlab = "A = average log2 intensity"))
# </figure>

# <figure name="duplicate_spots">
# Agreement of the two spots of each probe (array 1 of each group), after normalization
dup_df <- bind_rows(lapply(seq_len(ncol(M)), function(j) tibble(
  array = labels[colnames(M)[j]],
  spot1 = Mw[seq(1, nrow(Mw), by = ndups), j], spot2 = Mw[seq(min(2, ndups), nrow(Mw), by = ndups), j]))) |>
  filter(is.finite(spot1), is.finite(spot2)) |>
  mutate(array = factor(array, levels = coldata$label))
dup_r <- dup_df |> group_by(array) |> summarise(r = cor(spot1, spot2), .groups = "drop")
p_dup <- ggplot(dup_df, aes(spot1, spot2)) +
  geom_point(size = 0.1, alpha = 0.2) +
  geom_abline(colour = "#CC0000") +
  geom_text(data = dup_r, aes(x = -Inf, y = Inf, label = sprintf("r = %.2f", r)), hjust = -0.1, vjust = 1.3,
            size = 3) +
  facet_wrap(~ array, nrow = 3) +
  coord_cartesian(xlim = c(-4, 4), ylim = c(-4, 4)) +
  labs(x = "M, spot 1", y = "M, spot 2",
       title = sprintf("Duplicate spots (consensus correlation in the model: %.2f)", dupcor$consensus.correlation)) +
  theme_bw(base_size = 9)
save_plot(out$duplicate_spots, p_dup, width = 11, height = 7)
# </figure>

# <figure name="volcano">
# Volcano plot per contrast
for (k in names(contrasts)) {
  tt <- tables[[k]]; rule <- deg_criterion(tt)
  kv <- ifelse(tt[[rule$col]] < rule$cut & tt$log2FoldChange > lfc_cut, "#CC0000",
               ifelse(tt[[rule$col]] < rule$cut & tt$log2FoldChange < -lfc_cut, "#3399FF", "grey"))
  kv[is.na(kv)] <- "grey"
  names(kv) <- ifelse(kv == "#CC0000", "Up", ifelse(kv == "#3399FF", "Down", "NS"))
  vp <- EnhancedVolcano(tt, lab = tt$label, x = "log2FoldChange", y = rule$col,
                        xlab = bquote(~Log[2]~ "fold change"),
                        ylab = if (rule$col == "padj") bquote(~-Log[10]~ "FDR") else
                          bquote(~-Log[10]~ "p-value (unadjusted)"),
                        title = paste(k, "vs", ref_level), subtitle = contrasts[[k]],
                        caption = paste("Probes:", nrow(tt)), pCutoff = rule$cut, FCcutoff = lfc_cut,
                        pointSize = 1, labSize = 3, colCustom = kv, colAlpha = 0.5, legendLabSize = 8,
                        legendIconSize = 8, drawConnectors = TRUE, widthConnectors = 0.3, max.overlaps = 15)
  save_plot(out$volcano[[match(k, names(contrasts))]], vp, width = 8, height = 7)
}
# </figure>

# <figure name="MAplot">
# MA plot of every contrast: average intensity vs log2FC, DEGs coloured
ma_c <- bind_rows(lapply(names(contrasts), function(k) {
  tt <- tables[[k]]; rule <- deg_criterion(tt)
  tt |> mutate(contrast = k,
               sig = case_when(.data[[rule$col]] < rule$cut & log2FoldChange >  lfc_cut ~ "Up",
                               .data[[rule$col]] < rule$cut & log2FoldChange < -lfc_cut ~ "Down",
                               TRUE ~ "ns"))
})) |> mutate(sig = factor(sig, levels = c("Up", "Down", "ns")), contrast = factor(contrast, names(contrasts)))
p_mac <- ggplot(ma_c, aes(AveExpr, log2FoldChange, colour = sig)) +
  geom_point(size = 0.6, alpha = 0.6) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  facet_wrap(~ contrast, nrow = 1) +
  scale_colour_manual(values = c(Up = "#CC0000", Down = "#0066CC", ns = "grey75")) +
  labs(x = "A = average log2 intensity", y = "log2 fold change vs control", colour = NULL) +
  theme_bw(base_size = 11)
save_plot(out$ma, p_mac, width = 12, height = 4.5)
# </figure>

# <figure name="pvalue_histogram">
# Unadjusted p-value distribution per contrast (uniform = no signal; peak near 0 = signal)
p_hist <- bind_rows(lapply(names(contrasts), function(k) tibble(contrast = k, pvalue = tables[[k]]$pvalue))) |>
  mutate(contrast = factor(contrast, names(contrasts))) |>
  ggplot(aes(pvalue)) +
  geom_histogram(binwidth = 0.025, boundary = 0, fill = "skyblue", colour = "black") +
  facet_wrap(~ contrast, nrow = 1) +
  labs(x = "p-value", y = "Probes") +
  theme_classic(base_size = 11)
save_plot(out$pvalues, p_hist, width = 11, height = 3.8)
# </figure>

# <figure name="deg_counts">
# Number of DE probes per contrast and direction
cnt <- summary_tab |> filter(contrast != "any") |>
  dplyr::select(contrast, Up = deg_up, Down = deg_down) |>
  pivot_longer(-contrast, names_to = "direction", values_to = "n") |>
  mutate(contrast = factor(contrast, names(contrasts)), n_signed = ifelse(direction == "Up", n, -n))
p_cnt <- ggplot(cnt, aes(contrast, n_signed, fill = direction)) +
  geom_col(width = 0.6) +
  geom_text(aes(label = n, vjust = ifelse(n_signed >= 0, -0.3, 1.3)), size = 3.5) +
  geom_hline(yintercept = 0) +
  scale_fill_manual(values = c(Up = "#CC0000", Down = "#0066CC")) +
  scale_y_continuous(labels = abs, expand = expansion(mult = 0.15)) +
  labs(x = NULL, y = "DE probes (down | up)", fill = NULL) +
  theme_classic(base_size = 12)
save_plot(out$deg_counts, p_cnt, width = 6, height = 4.5)
# </figure>

# <figure name="deg_overlap">
# Overlap of the DE probes between contrasts (each bar = one combination of contrasts)
hits <- lapply(tables, function(tt) de_hits(tt)$probe_id)
all_hits <- unique(unlist(hits))
if (length(all_hits)) {
  memb <- sapply(hits, function(h) all_hits %in% h)
  combo <- apply(memb, 1, function(r) paste(names(contrasts)[r], collapse = " + "))
  ov <- as.data.frame(table(combination = combo)) |> arrange(desc(Freq))
  p_ov <- ggplot(ov, aes(x = reorder(combination, Freq), y = Freq)) +
    geom_col(fill = "#2a78d6") +
    geom_text(aes(label = Freq), hjust = -0.2, size = 3.5) +
    coord_flip() +
    scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
    labs(x = NULL, y = "DE probes", title = "DE probes shared between contrasts") +
    theme_classic(base_size = 12)
} else {
  p_ov <- ggplot() + annotate("text", 0, 0, label = "No DE probes") + theme_void()
}
save_plot(out$deg_overlap, p_ov, width = 7, height = 4.5)
# </figure>

# <figure name="heatmap">
# Heatmap: top probes of the F-test (any change between groups), M centred per probe
n_max <- cfg$plots$heatmap_max_genes %||% 60
hm_ids <- head(f_tab$probe_id[f_tab$padj < cfg$de$padj], n_max)
hm_title <- paste0("Top ", length(hm_ids), " probes of the F-test (FDR < ", cfg$de$padj, ")")
if (length(hm_ids) < 2) {
  hm_ids <- head(f_tab$probe_id, n_max)
  hm_title <- paste0("Top ", length(hm_ids), " probes of the F-test (none at FDR < ", cfg$de$padj, ")")
}
hm <- probe_M_l[hm_ids, , drop = FALSE]
rownames(hm) <- make.unique(coalesce(f_tab$SYMBOL[match(hm_ids, f_tab$probe_id)], hm_ids))
pheatmap(hm - rowMeans(hm, na.rm = TRUE), annotation_col = annot_col, annotation_colors = annot_cols,
         cluster_cols = FALSE, color = colorRampPalette(c("#0066CC", "white", "#CC0000"))(100),
         breaks = seq(-3, 3, length.out = 101), fontsize = 8, main = hm_title,
         filename = out$heatmap, width = 8, height = min(4 + 0.13 * length(hm_ids), 14))
# </figure>

# <figure name="logfc_heatmap">
# log2FC of every probe DE in at least one contrast, across the time points
lfc_ids <- head(f_tab$probe_id[f_tab$probe_id %in% all_hits], n_max)
if (length(lfc_ids) >= 2) {
  lm_ <- as.matrix(f_tab[match(lfc_ids, f_tab$probe_id), paste0("log2FC_", names(contrasts))])
  colnames(lm_) <- names(contrasts)
  rownames(lm_) <- make.unique(coalesce(f_tab$SYMBOL[match(lfc_ids, f_tab$probe_id)], lfc_ids))
  pheatmap(lm_, cluster_cols = FALSE, color = colorRampPalette(c("#0066CC", "white", "#CC0000"))(100),
           breaks = seq(-4, 4, length.out = 101), fontsize = 8,
           main = paste0("log2FC vs ", ref_level, ": ", length(lfc_ids), " DE probes (top by F-test)"),
           filename = out$logfc_heatmap, width = 5.5, height = min(4 + 0.13 * length(lfc_ids), 14))
} else {
  placeholder_plot(out$logfc_heatmap, "Fewer than 2 DE probes")
}
# </figure>

# <figure name="marker_genes">
# Genes highlighted by the paper: M per array and group (one panel per probe)
mk <- unlist(cfg$plots$marker_genes)
mk_ids <- probe_ann$platform_id[probe_ann$SYMBOL %in% mk]
if (length(mk_ids)) {
  mk_df <- as.data.frame(probe_M_l[mk_ids, , drop = FALSE]) |>
    mutate(probe = paste0(probe_ann$SYMBOL[match(mk_ids, probe_ann$platform_id)], " (", mk_ids, ")")) |>
    pivot_longer(-probe, names_to = "label", values_to = "M") |>
    mutate(group = factor(coldata$group[match(label, coldata$label)], levels = group_levels))
  missing_mk <- setdiff(mk, probe_ann$SYMBOL)
  p_mk <- ggplot(mk_df, aes(group, M, colour = group)) +
    geom_boxplot(outlier.shape = NA, width = 0.6) +
    geom_jitter(width = 0.15, size = 1.5) +
    facet_wrap(~ probe, scales = "free_y") +
    scale_colour_manual(values = group_colors, guide = "none") +
    labs(x = NULL, y = "M = log2(sample / reference)",
         caption = if (length(missing_mk)) paste("Not on the array or filtered out:", paste(missing_mk, collapse = ", "))) +
    theme_bw(base_size = 10) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  save_plot(out$markers, p_mk, width = 10, height = 2 + 2.2 * ceiling(length(mk_ids) / 4))
} else {
  placeholder_plot(out$markers, "No marker gene passed the filter")
}
# </figure>

message("Done")
