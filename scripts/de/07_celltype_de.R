# ============================================================
# SCRIPT 07 (single-cell projects): cell-type-resolved pseudobulk -> DESeq2 per cell type, and a composition test
# Separates a change in cell composition from a cell-intrinsic expression change (audit 2026-12-14,
# AUD-15): the whole-tissue pseudobulk (01/02) mixes both.
#
# Reads the same raw files as 01_prepare_scrna.R (cell table, genes, MatrixMarket triplets), selects the same
# cells (samples of data/colData.csv, cell types not in scrna.exclude_cell_types) and updates the symbols the
# same way. The counts are summed per sample AND cell type (one sparse product, the dense matrix is only
# built per cell type). Per cell type of celltype_de.cell_types analysed only if every sample of both
# groups has >= min_cells cells:
#   DESeq2 `~ covariates + group`, the project filter, results + apeglm, DEGs with the repository rule.
# Composition: quasi-binomial GLM of the cell counts per sample (cells of the type vs the other cells used),
# `~ covariates + group`, for every cell type kept in the pseudobulk.
# Outputs: results/celltype/<type>_top_table.csv, results/celltype_summary.tsv,
# results/celltype_composition_test.tsv, plots/celltype_de.png
# ============================================================
source(file.path(snakemake@scriptdir, "00_common.R"))
suppressPackageStartupMessages({
  library(DESeq2)
  library(Matrix)
  library(patchwork)
})
icfg <- cfg$input
scfg <- cfg$scrna
ccfg <- cfg$celltype_de
out <- snakemake@output
min_cells <- ccfg$min_cells %||% 20
types_cfg <- unlist(ccfg$cell_types)
dir.create("results/celltype", showWarnings = FALSE)

data_root <- Sys.getenv("DATA")
if (!nzchar(data_root)) stop("Set the DATA environment variable (heavy files live in $DATA/<dataset>/)")
raw_file <- function(f) {
  p <- file.path(data_root, icfg$raw_dir, f)
  if (!file.exists(p)) stop("Missing input file: ", p)
  p
}

### 1. Cells and counts (same reading as 01_prepare_scrna.R) ----------------------------
cells <- read_tsv(raw_file(icfg$cells_file), show_col_types = FALSE, progress = FALSE,
                  name_repair = "unique_quiet")
names(cells)[1] <- "barcode"
genes <- read_tsv(raw_file(icfg$genes_file), show_col_types = FALSE, progress = FALSE,
                  name_repair = "unique_quiet")[[1]]
hdr <- readLines(gzfile(raw_file(icfg$matrix_file)), n = 30)
dims_line <- hdr[!startsWith(hdr, "%")][1]
dims <- as.integer(strsplit(trimws(dims_line), "\\s+")[[1]])
tr <- read_delim(raw_file(icfg$matrix_file), delim = " ", skip = which(hdr == dims_line),
                 col_names = c("i", "j", "x"), col_types = "iid", progress = FALSE)
stopifnot(nrow(tr) == dims[3], all(tr$x == round(tr$x)))
if (dims[1] == nrow(cells) && dims[2] == length(genes)) {
  m <- sparseMatrix(i = tr$j, j = tr$i, x = tr$x, dims = dims[2:1])        # genes × cells
} else if (dims[1] == length(genes) && dims[2] == nrow(cells)) {
  m <- sparseMatrix(i = tr$i, j = tr$j, x = tr$x, dims = dims)
} else stop("Matrix dimensions do not match the cell table and gene list")
rm(tr); invisible(gc())
if ("n_genes_by_counts" %in% names(cells)) {
  r <- cor(colSums(m > 0), cells$n_genes_by_counts)
  message("Correlation of detected genes per cell with n_genes_by_counts: ", signif(r, 6))
  if (r < 0.99) stop("Cell order of the matrix does not match the cell table")
}

coldata <- read_csv(snakemake@input$coldata, show_col_types = FALSE) |> as.data.frame()
rownames(coldata) <- coldata$sample_id
coldata$group <- factor(coldata$group, levels = c(ref_level, trt_level))
for (cv in unlist(cfg$covariates)) coldata[[cv]] <- factor(coldata[[cv]])
sample_of <- cells[[scfg$sample_column]]
type_of   <- cells[[scfg$cell_type_column]]
drop_types <- unlist(scfg$exclude_cell_types)
use <- sample_of %in% coldata$sample_id & !type_of %in% drop_types
stopifnot(all(types_cfg %in% type_of[use]))
message("Cells used: ", sum(use), " (types excluded as in the whole-tissue pseudobulk: ",
        paste(drop_types, collapse = ", "), ")")

# Symbols as in 01 (update over the full gene list).
upd <- update_symbols(genes, project_orgdb())
rownames(m) <- upd$symbols
stopifnot(!anyDuplicated(rownames(m)))

### 2. Pseudobulk per sample and cell type ---------------------------------------------
cell_n <- tibble(sample = sample_of[use], cell_type = type_of[use]) |>
  dplyr::count(sample, cell_type, name = "cells") |>
  complete(sample = coldata$sample_id, cell_type = unique(type_of[use]), fill = list(cells = 0L))
totals <- cell_n |> group_by(sample) |> summarise(total = sum(cells), .groups = "drop")

key <- paste(sample_of[use], type_of[use], sep = "||")
keep_key <- paste(rep(coldata$sample_id, each = length(types_cfg)), rep(types_cfg, nrow(coldata)), sep = "||")
fk <- factor(key, levels = keep_key)                       # cells of other types -> NA (dropped from agg)
ok <- !is.na(fk)
agg <- sparseMatrix(i = which(ok), j = as.integer(fk[ok]), x = 1,
                    dims = c(length(fk), length(keep_key)), dimnames = list(NULL, keep_key))
pb <- m[, use] %*% agg                                      # genes × (sample, type), sparse
rm(m); invisible(gc())

### 3. DESeq2 per cell type --------------------------------------------------------------
tt_whole <- read_csv("results/top_table.csv", show_col_types = FALSE)
wt_deg <- tt_whole[is_deg(tt_whole), ]
min_samples <- cfg$filter$min_samples %||% min(table(coldata$group))
design <- build_design()
coef_name <- paste0("group_", trt_level, "_vs_", ref_level)

fit_type <- function(dds) {
  tryCatch(DESeq(dds, fitType = cfg$de$fit_type, quiet = TRUE),
           error = function(e) {
             message("  fitType '", cfg$de$fit_type, "' failed (", conditionMessage(e), "); using 'mean'")
             DESeq(dds, fitType = "mean", quiet = TRUE)
           })
}

tables <- list()
summary_rows <- list()
for (ct in types_cfg) {
  n_ct <- cell_n |> filter(cell_type == ct) |> arrange(match(sample, coldata$sample_id))
  base <- tibble(cell_type = ct, cells_min = min(n_ct$cells), cells_max = max(n_ct$cells),
                 cells_per_sample = paste(range(n_ct$cells), collapse = "–"))
  message("== ", ct, ": cells per sample ", paste(n_ct$cells, collapse = ", "))
  if (min(n_ct$cells) < min_cells) {
    message("  skipped: a sample has < ", min_cells, " cells")
    summary_rows[[ct]] <- base |> mutate(analysed = FALSE)
    next
  }
  cols <- paste(rep(coldata$sample_id, each = 1), ct, sep = "||")
  counts <- as.matrix(pb[, cols]); colnames(counts) <- coldata$sample_id
  storage.mode(counts) <- "integer"
  dds <- DESeqDataSetFromMatrix(countData = counts, colData = coldata, design = design)
  keep <- rowSums(counts(dds) >= cfg$filter$min_count) >= min_samples
  dds <- dds[keep, ]
  message("  filter: ", sum(keep), " of ", length(keep), " genes kept")
  dds <- fit_type(dds)
  stopifnot(coef_name %in% resultsNames(dds))
  res <- results(dds, contrast = c("group", trt_level, ref_level), alpha = cfg$de$padj)
  shr <- lfcShrink(dds, coef = coef_name, res = res, type = "apeglm", quiet = TRUE)
  tt <- data.frame(gene_id = rownames(dds), SYMBOL = rownames(dds), as.data.frame(res),
                   log2FoldChange_shrunk = shr$log2FoldChange, row.names = NULL, check.names = FALSE)
  tt <- tt[order(tt$padj, tt$pvalue), ]
  write_csv(tt, file.path("results/celltype", paste0(gsub("[^A-Za-z0-9]+", "_", ct), "_top_table.csv")))
  tables[[ct]] <- tt

  deg <- is_deg(tt)
  w <- inner_join(wt_deg[, c("gene_id", "log2FoldChange_shrunk")],
                  tt[, c("gene_id", "log2FoldChange_shrunk", "padj")], by = "gene_id",
                  suffix = c("_whole", "_ct"))
  w_ok <- w[!is.na(w$log2FoldChange_shrunk_ct), ]
  summary_rows[[ct]] <- base |> mutate(
    analysed = TRUE, genes_tested = sum(!is.na(tt$padj)), genes_filtered = nrow(tt),
    deg_up = sum(deg & deg_up(tt)), deg_down = sum(deg & !deg_up(tt)),
    padj_lt_0.05 = sum(!is.na(tt$padj) & tt$padj < 0.05),
    wt_degs = nrow(wt_deg), wt_degs_in_filtered = nrow(w_ok),
    wt_degs_tested = sum(!is.na(w$padj)),
    wt_degs_deg_same_direction = sum(!is.na(w$padj) & w$padj < cfg$de$padj &
                                       abs(w$log2FoldChange_shrunk_ct) > cfg$de$lfc &
                                       sign(w$log2FoldChange_shrunk_ct) == sign(w$log2FoldChange_shrunk_whole)),
    spearman_wt_vs_ct = if (nrow(w_ok) >= 5) unname(cor(w_ok$log2FoldChange_shrunk_whole,
                                                        w_ok$log2FoldChange_shrunk_ct, method = "spearman")) else NA_real_)
  print(as.data.frame(summary_rows[[ct]]))
  rm(dds, counts); invisible(gc())
}
summary_tab <- bind_rows(summary_rows) |>
  mutate(across(where(is.double), ~ signif(.x, 4)))
write_tsv(summary_tab, out$summary)

### 4. Composition test -------------------------------------------------------------------
comp <- lapply(sort(unique(cell_n$cell_type)), function(ct) {
  d <- cell_n |> filter(cell_type == ct) |> left_join(totals, by = "sample") |>
    left_join(coldata[, c("sample_id", "group", unlist(cfg$covariates))], by = c("sample" = "sample_id")) |>
    mutate(frac = cells / total)
  f <- as.formula(paste("cbind(cells, total - cells) ~", paste(c(unlist(cfg$covariates), "group"), collapse = " + ")))
  fit <- tryCatch(glm(f, data = d, family = quasibinomial()), error = function(e) NULL)
  co <- if (is.null(fit)) NULL else summary(fit)$coefficients[paste0("group", trt_level), ]
  tibble(cell_type = ct, analysed_de = ct %in% names(tables),
         mean_fraction_ref = mean(d$frac[d$group == ref_level]), mean_fraction_trt = mean(d$frac[d$group == trt_level]),
         fraction_ratio = mean(d$frac[d$group == trt_level]) / mean(d$frac[d$group == ref_level]),
         log_odds_ratio = if (is.null(co)) NA else co[["Estimate"]], se = if (is.null(co)) NA else co[["Std. Error"]],
         pvalue = if (is.null(co)) NA else co[["Pr(>|t|)"]])
}) |> bind_rows() |>
  mutate(padj = p.adjust(pvalue, "BH")) |>
  arrange(pvalue)
write_tsv(comp |> mutate(across(where(is.double), ~ signif(.x, 4))), out$composition_test)
print(as.data.frame(comp))

### 5. Figure -------------------------------------------------------------------------------
analysed <- names(tables)
lab_sample <- setNames(coldata$label, coldata$sample_id)

# <figure name="celltype_de">
frac <- cell_n |> left_join(totals, by = "sample") |> mutate(frac = cells / total) |>
  filter(cell_type %in% analysed) |>
  mutate(group = coldata[sample, "group"], batch = coldata[sample, "batch"],
         cell_type = factor(cell_type, levels = analysed))
pa <- ggplot(frac, aes(group, frac, colour = group, shape = batch)) +
  geom_point(size = 2.6) +
  stat_summary(aes(group = group), fun = mean, geom = "crossbar", width = 0.5, linewidth = 0.3, colour = "grey30") +
  facet_wrap(~ cell_type, scales = "free_y", nrow = 1) +
  scale_colour_manual(values = group_colors, guide = "none") +
  scale_y_continuous(labels = scales::percent) +
  labs(x = NULL, y = "Share of cells used", shape = "Batch", title = "A  Cell composition (quasi-binomial test in results/celltype_composition_test.tsv)") +
  theme_bw(base_size = 10) + theme(strip.background = element_blank(), plot.title = element_text(face = "bold", size = 10))

deg_long <- summary_tab |> filter(analysed) |>
  transmute(cell_type, Up = deg_up, Down = -deg_down) |>
  pivot_longer(c(Up, Down), names_to = "direction", values_to = "n") |>
  mutate(cell_type = factor(cell_type, levels = rev(analysed)))
pb_plot <- ggplot(deg_long, aes(n, cell_type, fill = direction)) +
  geom_col() + geom_vline(xintercept = 0) +
  geom_text(data = ~ filter(.x, n != 0), aes(label = abs(n), hjust = ifelse(n >= 0, -0.2, 1.2)), size = 3) +
  scale_fill_manual(values = c(Up = "#CC0000", Down = "#0066CC")) +
  scale_x_continuous(expand = expansion(mult = 0.2), labels = abs) +
  labs(x = paste0("DEGs (padj < ", cfg$de$padj, ", |log2FC| > ", cfg$de$lfc, ")"), y = NULL, fill = NULL,
       title = paste0("B  DEGs per cell type (", trt_level, " vs ", ref_level, ")")) +
  theme_bw(base_size = 10) + theme(plot.title = element_text(face = "bold", size = 10))

hm_genes <- unique(c(unlist(ccfg$heatmap_genes), head(wt_deg$gene_id, ccfg$heatmap_top_n %||% 15)))
hm_genes <- hm_genes[hm_genes %in% tt_whole$gene_id]
hm <- bind_rows(
  tt_whole |> filter(gene_id %in% hm_genes) |>
    transmute(gene_id, column = "Whole tissue", lfc = log2FoldChange_shrunk, padj),
  lapply(analysed, function(ct) tables[[ct]] |> filter(gene_id %in% hm_genes) |>
           transmute(gene_id, column = ct, lfc = log2FoldChange_shrunk, padj))
) |>
  complete(gene_id = hm_genes, column = c("Whole tissue", analysed)) |>
  mutate(gene_id = factor(gene_id, levels = rev(hm_genes)),
         column = factor(column, levels = c("Whole tissue", analysed)),
         star = ifelse(!is.na(padj) & padj < cfg$de$padj, "*", ""))
lim <- max(1, quantile(abs(hm$lfc), 0.98, na.rm = TRUE))
pc <- ggplot(hm, aes(column, gene_id, fill = pmax(pmin(lfc, lim), -lim))) +
  geom_tile(colour = "white") +
  geom_text(aes(label = ifelse(is.na(lfc), "", paste0(sprintf("%.1f", lfc), star))), size = 2.8) +
  scale_fill_gradient2(low = "#0066CC", mid = "white", high = "#CC0000", midpoint = 0, na.value = "grey85",
                       name = "shrunk\nlog2FC") +
  labs(x = NULL, y = NULL, title = "C  Whole-tissue DEGs: log2FC in each cell type",
       subtitle = "grey = not tested or filtered out; * padj < 0.05") +
  theme_bw(base_size = 10) + theme(panel.grid = element_blank(), plot.title = element_text(face = "bold", size = 10))
fig <- pa / (pb_plot + pc + plot_layout(widths = c(1, 2))) + plot_layout(heights = c(1, 1.9))
ggsave(out$plot, fig, width = 13, height = 9.5, dpi = 300)
# </figure>
message("Done")
