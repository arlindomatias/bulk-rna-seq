# ============================================================
# Minimum detectable log2FC per dataset (rule `power`): how large a change could each dataset detect?
# A dataset with 0 DEGs (or n = 2 per group) does not show "no effect"; it shows that effects smaller than
# its minimum detectable effect (MDE) would have gone unseen.
#
# Method (simple, per-gene, post hoc on the observed precision; no new model is fitted):
#   * SE of the log2FC of every tested gene, from results/top_table.csv:
#       - DESeq2 projects: lfcSE (Wald SE of the MLE log2FoldChange).
#       - limma projects: the SE implied by the moderated-t p-value, |log2FC| / qnorm(1 - p/2), when finite
#         and > 0 (limma's t has few residual df, so a normal-scale SE that reproduces the p-value is the
#         honest one; same rescaling as meta_random_effects.R). Otherwise lfcSE is used.
#   * MDE at power 0.8 of a two-sided z test at level alpha:
#         MDE = (qnorm(1 - alpha/2) + qnorm(0.8)) * SE
#   * Two alphas: nominal (0.05) and "strict", the per-gene level that corresponds to calling a DEG:
#       - the largest raw p-value with padj < 0.05 in that dataset, when the dataset has DEGs by padj;
#       - 0.05 / genes_tested (Bonferroni, a conservative bound) otherwise.
#     The one used is recorded in alpha_strict and alpha_strict_source.
#   * Summaries: dataset-wide ("all") and per expression decile (baseMean for DESeq2, AveExpr for limma;
#     decile 1 = lowest expression): number of genes, median SE, median MDE (both alphas) and the
#     fraction of genes whose strict MDE is below the repository's |log2FC| cutoff (de_summary.tsv).
#   * n_per_group: sample counts per group from the project's data/colData.csv (`group` column).
# ============================================================
if (!exists("snakemake")) {
  stop("Run this script through Snakemake (`snakemake --use-conda --cores 1`).")
}

log_con <- file(snakemake@log[[1]], open = "wt")
sink(log_con)
sink(log_con, type = "message")

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(ggplot2)
})

cfg <- snakemake@config
datasets <- names(cfg$datasets)
alpha_nominal <- 0.05
power_target <- 0.8
padj_cut <- 0.05
z_power <- qnorm(power_target)
mde_factor <- function(alpha) qnorm(1 - alpha / 2) + z_power

rows <- list()
for (gse in datasets) {
  d <- cfg$datasets[[gse]]
  tt_file <- file.path(d$project, "results", "top_table.csv")
  sm_file <- file.path(d$project, "results", "de_summary.tsv")
  if (!file.exists(tt_file) || !file.exists(sm_file)) {
    message(gse, ": top_table.csv or de_summary.tsv missing; skipped")
    next
  }
  tt <- read_csv(tt_file, show_col_types = FALSE)
  sm <- read_tsv(sm_file, show_col_types = FALSE)
  lfc_cutoff <- sm$lfc_cutoff[1]
  is_limma <- startsWith(d$method, "limma")

  # Genes with a usable log2FC, SE and p-value (DESeq2 outlier genes have p = NA).
  tt <- tt %>% filter(!is.na(log2FoldChange), !is.na(lfcSE), lfcSE > 0, !is.na(pvalue))
  genes <- nrow(tt)
  tt$expr <- if (is_limma && "AveExpr" %in% names(tt)) tt$AveExpr else tt$baseMean
  tt <- tt %>% filter(!is.na(expr))

  tt$se <- tt$lfcSE
  if (is_limma) {
    se_t <- abs(tt$log2FoldChange) / qnorm(tt$pvalue / 2, lower.tail = FALSE)
    ok <- is.finite(se_t) & se_t > 0
    tt$se[ok] <- se_t[ok]
    message(gse, ": limma SE from the moderated-t p-value for ", sum(ok), " of ", nrow(tt), " genes")
  }

  # Strict alpha: largest p among genes with padj < 0.05, else Bonferroni.
  sig <- !is.na(tt$padj) & tt$padj < padj_cut
  if (any(sig)) {
    alpha_strict <- max(tt$pvalue[sig])
    alpha_source <- "max raw p with padj < 0.05"
  } else {
    alpha_strict <- 0.05 / genes
    alpha_source <- "Bonferroni 0.05 / genes_tested (no DEG by padj)"
  }
  message(gse, ": genes = ", genes, ", alpha_strict = ", signif(alpha_strict, 3), " (", alpha_source, ")")

  tt$mde_nominal <- mde_factor(alpha_nominal) * tt$se
  tt$mde_strict <- mde_factor(alpha_strict) * tt$se
  tt$decile <- ntile(tt$expr, 10)

  cd <- read_csv(file.path(d$project, "data", "colData.csv"), show_col_types = FALSE)
  n_group <- sort(table(cd$group), decreasing = TRUE)
  n_per_group <- paste(as.integer(n_group), collapse = " vs ")

  summ <- function(x, label) {
    tibble(
      dataset = gse, expression_decile = label, genes = nrow(x),
      median_SE = median(x$se),
      median_MDE_nominal = median(x$mde_nominal),
      median_MDE_strict = median(x$mde_strict),
      frac_MDE_strict_below_lfc_cutoff = mean(x$mde_strict < lfc_cutoff),
      lfc_cutoff = lfc_cutoff, alpha_strict = alpha_strict,
      alpha_strict_source = alpha_source, n_per_group = n_per_group
    )
  }
  rows[[gse]] <- bind_rows(
    summ(tt, "all"),
    bind_rows(lapply(1:10, function(k) summ(tt[tt$decile == k, ], as.character(k))))
  )
}
power <- bind_rows(rows)
stopifnot(nrow(power) > 0)
write_tsv(power, snakemake@output$table, na = "")
print(as.data.frame(power %>% filter(expression_decile == "all")))

# Figure: median strict MDE by expression decile, one line per dataset.
lab <- power %>% filter(expression_decile == "all") %>%
  transmute(dataset, legend = paste0(dataset, " (n = ", n_per_group, ")"))
pd <- power %>% filter(expression_decile != "all") %>%
  left_join(lab, by = "dataset") %>%
  mutate(decile = as.integer(expression_decile))
lfc_cutoff <- unique(power$lfc_cutoff)[1]

# <figure name="power">
p <- ggplot(pd, aes(decile, median_MDE_strict, colour = legend, group = legend)) +
  geom_hline(yintercept = lfc_cutoff, linetype = "dashed", colour = "grey30") +
  annotate("text", x = 10, y = lfc_cutoff, label = paste0("|log2FC| cutoff = ", lfc_cutoff),
           hjust = 1, vjust = -0.5, size = 3, colour = "grey30") +
  geom_line(linewidth = 0.8) +
  geom_point(size = 2) +
  scale_x_continuous(breaks = 1:10) +
  scale_y_continuous(trans = "log2", breaks = c(0.125, 0.25, 0.5, 1, 2, 4, 8, 16)) +
  labs(x = "Expression decile (1 = lowest; baseMean or AveExpr)",
       y = "Median minimum detectable |log2FC| (80% power, strict alpha)",
       colour = "Dataset (samples per group)",
       title = "Minimum detectable effect per dataset",
       subtitle = "Strict alpha = largest p with padj < 0.05, or 0.05 / genes tested when there is no DEG") +
  theme_bw(base_size = 12) +
  theme(legend.position = "right")
ggsave(snakemake@output$plot, p, width = 9, height = 5.5, dpi = 150)
# </figure>
