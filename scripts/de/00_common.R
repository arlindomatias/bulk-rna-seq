# ============================================================
# SCRIPT 00: shared setup (sourced by every step)
# Shared by every DE project (bulk_rna_seq_tximport, GSE178812); all dataset-specific
# values come from the project's config.yaml (`snakemake@config`).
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

for (d in c("results", "plots")) dir.create(d, showWarnings = FALSE)

options(timeout = 600, lifecycle_verbosity = "quiet")
set.seed(cfg$seed %||% 123)
if (!interactive()) pdf(NULL)

ref_level <- cfg$groups$reference
trt_level <- cfg$groups$treatment
group_colors <- unlist(cfg$groups$colors)

# Gene identifier type of the count table: ENSEMBL (tximport) or SYMBOL (GEO symbol tables).
gene_id_type <- cfg$gene_id_type %||% "ENSEMBL"
stopifnot(gene_id_type %in% c("ENSEMBL", "SYMBOL"))

# DEG criterion, the same for every project (user decision 2026-12-14): padj < de$padj and
# |log2FC| > de$lfc. The fold change is the apeglm-shrunken one for DESeq2 (the MLE inflates low-count
# genes) and the limma logFC for limma. The |log2FC| cut is a magnitude filter, not a tested hypothesis.
# There is no fallback: a dataset without any gene at padj < de$padj has no DEGs.
# report.py and scripts/meta/collect_degs.R (through de_summary.tsv) apply the same rule.
deg_lfc_col <- if (identical(cfg$de$method, "limma")) "log2FoldChange" else "log2FoldChange_shrunk"

deg_criterion <- function(tt) {
  list(col = "padj", cut = cfg$de$padj, lfc_col = deg_lfc_col)
}

# TRUE for the DEGs of a results table (used by every DEG list, plot mask and STRING input).
is_deg <- function(tt, rule = deg_criterion(tt)) {
  !is.na(tt[[rule$col]]) & tt[[rule$col]] < rule$cut &
    !is.na(tt[[rule$lfc_col]]) & abs(tt[[rule$lfc_col]]) > cfg$de$lfc
}

# Direction of a DEG, from the same fold change as the cut.
deg_up <- function(tt, rule = deg_criterion(tt)) tt[[rule$lfc_col]] > 0

# Statistic used to rank genes for GSEA (the `stat` column of top_table.csv).
rank_stat_label <- if (identical(cfg$de$method, "limma")) "moderated t statistic" else "Wald statistic"

# log2 fold-change colour scale shared by the gene-level plots: red = higher in the treated group.
lfc_colour_scale <- function(name = paste0("log2FC (", trt_level, " vs ", ref_level, ")")) {
  scale_colour_gradient2(low = "#0066CC", mid = "grey90", high = "#CC0000", midpoint = 0, name = name)
}

# Readable gene label: symbol, or the Ensembl ID when there is no symbol.
gene_label <- function(symbol, gene_id) {
  ifelse(is.na(symbol) | symbol == "", gene_id, symbol)
}

# Sample metadata -> colData used by DESeq2 (shared by the prepare scripts).
# samples: one row per sample; ids: sample ids present in the count data.
build_coldata <- function(samples, ids) {
  id_col    <- cfg$samples$id_column
  cond_col  <- cfg$samples$condition_column
  label_col <- cfg$samples$label_column %||% id_col
  labels    <- unlist(cfg$groups$labels)

  missing_in_counts <- setdiff(samples[[id_col]], ids)
  missing_in_table  <- setdiff(ids, samples[[id_col]])
  if (length(missing_in_counts) || length(missing_in_table)) {
    stop("Samples differ between the sample table and the counts. Only in table: ",
         paste(missing_in_counts, collapse = ", "), " | only in counts: ",
         paste(missing_in_table, collapse = ", "))
  }

  unknown <- setdiff(unique(samples[[cond_col]]), names(labels))
  if (length(unknown)) stop("Conditions without a label in config groups$labels: ",
                            paste(unknown, collapse = ", "))
  bad_labels <- labels[make.names(labels) != labels]
  if (length(bad_labels)) stop("Group labels must be syntactic R names: ",
                               paste(bad_labels, collapse = ", "))
  stopifnot(ref_level %in% labels, trt_level %in% labels)

  exclude <- unlist(cfg$exclude_samples)
  if (length(exclude)) {
    stopifnot(all(exclude %in% samples[[id_col]]))
    message("Excluding samples: ", paste(exclude, collapse = ", "))
  }

  coldata <- samples |>
    filter(!.data[[id_col]] %in% exclude) |>
    dplyr::select(!matches("fastq|md5|ftp|url", ignore.case = TRUE)) |>
    mutate(
      sample_id = .data[[id_col]],
      label     = as.character(.data[[label_col]]),
      group     = factor(labels[.data[[cond_col]]], levels = c(ref_level, trt_level))
    ) |>
    filter(!is.na(group)) |>          # conditions outside the contrast
    arrange(group, sample_id) |>
    as.data.frame()
  rownames(coldata) <- coldata$sample_id

  covariates <- unlist(cfg$covariates)
  stopifnot(all(covariates %in% names(coldata)))
  for (cv in covariates) if (is.character(coldata[[cv]])) coldata[[cv]] <- factor(coldata[[cv]])

  message("Samples per group:")
  print(table(coldata$group))
  coldata
}

# Design formula: covariates from the config, then the group.
build_design <- function() {
  design <- as.formula(paste("~", paste(c(unlist(cfg$covariates), "group"), collapse = " + ")))
  message("Design: ", deparse(design))
  design
}
