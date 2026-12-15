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

# ---- Gene symbols of SYMBOL-identified tables (GEO count tables, scRNA gene lists) -----------------
# The OrgDb of the project (config enrichment.orgdb), loaded on demand by the prepare scripts.
project_orgdb <- function() {
  suppressPackageStartupMessages(library(cfg$enrichment$orgdb, character.only = TRUE))
  get(cfg$enrichment$orgdb)
}

# Excel turns symbols such as Sept3, March5 or Sep15 into dates, stored as day serial numbers ("44442").
# Each serial is turned back into a gene when its candidate old names (Sept<d>/Sep<d> for September,
# March<d>/Marc<d> for March, Dec<d> for December) all lead to one current symbol of the OrgDb (directly or
# as an alias) and the date occurs once; the current symbol is used. A gene already present in the table
# under its own symbol is not a candidate (Sep2 is an alias of Apoa1, which the table has). Dates shared by
# two rows (March1 and Marc1 both became 1-Mar) or leading to different genes cannot be resolved: those rows
# are dropped.
# Returns the new symbols, a logical `drop` and a table of the changes.
restore_excel_dates <- function(symbols, orgdb) {
  prefixes <- list("09" = c("Sept", "Sep"), "03" = c("March", "Marc"), "12" = "Dec")
  serial <- suppressWarnings(as.numeric(ifelse(grepl("^[0-9]{5}$", symbols), symbols, NA)))
  month <- format(as.Date(serial, origin = "1899-12-30"), "%m")
  # Only serials that fall in a month of these gene families; any other number is left as it is.
  idx <- which(!is.na(serial) & month %in% names(prefixes))
  if (!length(idx)) return(list(symbols = symbols, drop = rep(FALSE, length(symbols)), changes = NULL))
  date <- as.Date(serial[idx], origin = "1899-12-30")
  current <- AnnotationDbi::keys(orgdb, keytype = "SYMBOL")
  aliases <- AnnotationDbi::keys(orgdb, keytype = "ALIAS")
  to_current <- function(name) {
    if (name %in% current) return(name)
    if (!name %in% aliases) return(character(0))
    s <- suppressMessages(AnnotationDbi::select(orgdb, keys = name, keytype = "ALIAS", columns = "SYMBOL"))$SYMBOL
    unique(s[!is.na(s)])
  }
  target <- Map(function(m, d) setdiff(unique(unlist(lapply(paste0(prefixes[[m]], d), to_current))), symbols),
                format(date, "%m"), as.integer(format(date, "%d")))
  label <- paste0(as.integer(format(date, "%d")), "-", month.abb[as.integer(format(date, "%m"))])
  shared <- symbols[idx] %in% symbols[idx][duplicated(symbols[idx])]
  ok <- lengths(target) == 1 & !shared
  out <- symbols
  out[idx[ok]] <- unlist(target[ok])
  drop <- rep(FALSE, length(symbols))
  drop[idx[!ok]] <- TRUE
  changes <- data.frame(original = symbols[idx], new = ifelse(ok, vapply(target, `[`, "", 1), NA),
                        reason = ifelse(ok, paste("Excel date", label, "-> gene symbol"),
                                        paste("Excel date", label,
                                              "shared by several genes or not resolvable: row dropped")))
  list(symbols = out, drop = drop, changes = changes)
}

# Outdated symbols -> current official symbols, through the OrgDb ALIAS table. Only unambiguous updates:
# the alias maps to one symbol, that symbol is not already in the table, and no other alias maps to it.
update_symbols <- function(symbols, orgdb) {
  current <- AnnotationDbi::keys(orgdb, keytype = "SYMBOL")
  old <- intersect(unique(symbols[!is.na(symbols) & !symbols %in% current]),
                   AnnotationDbi::keys(orgdb, keytype = "ALIAS"))
  al <- suppressMessages(AnnotationDbi::select(orgdb, keys = old, keytype = "ALIAS", columns = "SYMBOL"))
  al <- al[!is.na(al$SYMBOL), ]
  al <- al[!al$ALIAS %in% al$ALIAS[duplicated(al$ALIAS)], ]
  al <- al[!al$SYMBOL %in% symbols & !al$SYMBOL %in% al$SYMBOL[duplicated(al$SYMBOL)], ]
  map <- setNames(al$SYMBOL, al$ALIAS)
  out <- ifelse(symbols %in% names(map), map[symbols], symbols)
  message("Symbols not current in ", cfg$enrichment$orgdb, ": ",
          sum(!is.na(symbols) & !symbols %in% current), "; updated through a unique alias: ", length(map))
  list(symbols = unname(out),
       changes = data.frame(original = names(map), new = unname(map),
                            reason = rep("outdated symbol -> current symbol (unique alias)", length(map))))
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
