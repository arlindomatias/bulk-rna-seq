# ============================================================
# SCRIPT 00: shared setup (sourced by every R step of the microarray projects)
# All dataset-specific values come from the project's config.yaml (`snakemake@config`).
# Scripts run through the Snakemake `script:` directive, which creates the `snakemake` object.
# ============================================================
if (!exists("snakemake")) {
  stop("Run this script through Snakemake (`snakemake --use-conda --cores 1`).")
}

# R messages and output go to the rule log.
log_con <- file(snakemake@log[[1]], open = "wt")
sink(log_con)
sink(log_con, type = "message")

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(ggplot2)
})

cfg <- snakemake@config

for (d in c("results", "plots", "data", "cache")) dir.create(d, showWarnings = FALSE)

options(timeout = 600, lifecycle_verbosity = "quiet")
set.seed(cfg$seed %||% 123)
if (!interactive()) pdf(NULL)

ref_level    <- cfg$groups$reference
group_levels <- unlist(cfg$groups$levels)
group_colors <- unlist(cfg$groups$colors)
contrasts    <- unlist(cfg$contrasts)          # name -> limma contrast expression

# DE criterion per contrast: FDR < de$padj; when no probe reaches it, the unadjusted p-value with the stricter
# cutoff de$pvalue_fallback is used instead (exploratory; same rule as bulk-rna-seq, mirrored in report.py).
deg_criterion <- function(tt) {
  if (any(tt$padj < cfg$de$padj, na.rm = TRUE)) {
    list(col = "padj", cut = cfg$de$padj)
  } else {
    list(col = "pvalue", cut = cfg$de$pvalue_fallback %||% 0.01)
  }
}

# Rows of a DE table that pass the criterion and the fold-change cutoff.
de_hits <- function(tt) {
  rule <- deg_criterion(tt)
  tt[!is.na(tt[[rule$col]]) & tt[[rule$col]] < rule$cut & abs(tt$log2FoldChange) > cfg$de$lfc, ]
}

# Saves a ggplot without stopping the pipeline when one figure fails; a placeholder keeps the declared output.
save_plot <- function(path, expr, width = 7, height = 5, dpi = 300, ...) {
  ok <- tryCatch({
    p <- expr
    ggsave(path, plot = p, width = width, height = height, dpi = dpi, bg = "white", ...)
    TRUE
  }, error = function(e) {
    message("Plot failed (", path, "): ", conditionMessage(e))
    FALSE
  })
  if (!ok) placeholder_plot(path, "Plot not available (see the rule log)")
  invisible(ok)
}

# Same for base-graphics plots (limma plotMA, plotSA, ...): `expr` draws on an open png device.
save_base_plot <- function(path, expr, width = 6.5, height = 4.5, res = 300) {
  png(path, width = width, height = height, units = "in", res = res)
  ok <- tryCatch({ expr; TRUE }, error = function(e) {
    message("Plot failed (", path, "): ", conditionMessage(e))
    FALSE
  })
  dev.off()
  if (!ok) placeholder_plot(path, "Plot not available (see the rule log)")
  invisible(ok)
}

placeholder_plot <- function(path, text) {
  p <- ggplot() + annotate("text", x = 0, y = 0, label = text, size = 5) + theme_void()
  ggsave(path, plot = p, width = 6, height = 2, dpi = 100, bg = "white")
}

# Writes a table with the given columns and no rows (keeps declared outputs when a step has no results).
write_empty <- function(path, columns = character(), what = "results") {
  message("No ", what, ": writing an empty table to ", path)
  write_csv(as_tibble(setNames(replicate(length(columns), character(), simplify = FALSE), columns)), path)
}

# Heavy files live under $DATA (never hard-coded).
data_dir <- function(subdir) {
  root <- Sys.getenv("DATA")
  if (!nzchar(root)) stop("Set the DATA environment variable (folder for raw data).")
  file.path(root, subdir)
}
