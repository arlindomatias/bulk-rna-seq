# ============================================================
# SCRIPT 05: ROBUSTNESS (rule robustness)
# 1. Correlation-aware gene-set tests. Preranked GSEA (step 03) permutes genes, so it treats genes as
#    independent; with correlated genes and few samples it reports many sets even under random sample labels
#    (audit 2026-12-14, AUD-02). limma::camera estimates the inter-gene correlation of each set and tests the
#    group coefficient of the same design as the DE model. Sets: KEGG (cached annotation of step 03) and GO
#    biological process (OrgDb), same size bounds as the GSEA.
# 2. Sensitivity models (config `sensitivity`): the DE model refitted with extra covariates (marker scores,
#    mitochondrial fraction, PCs or cell-type fractions from results/sample_qc.tsv, or colData columns) and/or
#    without some samples, summarised against the main model, with camera on KEGG for each model.
# Outputs: results/camera_KEGG.csv, results/camera_GO_BP.csv, results/sensitivity.tsv,
#          results/sensitivity_camera_KEGG.csv, results/sensitivity_genes.csv.
# ============================================================
source(file.path(snakemake@scriptdir, "00_common.R"))
out <- snakemake@output
limma_project <- identical(cfg$de$method, "limma")
suppressPackageStartupMessages({
  library(SummarizedExperiment)
  library(limma)
  library(AnnotationDbi)
  library(GO.db)
  if (!limma_project) library(DESeq2)
})
orgdb <- project_orgdb()
ecfg <- cfg$enrichment
min_gs <- ecfg$min_gs_size
max_gs <- ecfg$max_gs_size

raw <- readRDS(snakemake@input$raw)
qc <- read_tsv(snakemake@input$qc, show_col_types = FALSE) |> as.data.frame()
main_tt <- read_csv(snakemake@input$top_table, show_col_types = FALSE) |> as.data.frame()

### 1. Model fitting (same filter and model as step 02) -------------------------------------
# covariates: extra variables (sample_qc.tsv columns, scaled; or colData columns), added after the config
# covariates and before the group. Returns the results table, the log matrix for camera and the design.
fit_model <- function(covariates = character(0), exclude = character(0)) {
  obj <- raw[, !colnames(raw) %in% exclude]
  cd <- as.data.frame(colData(obj))
  for (cv in covariates) {
    if (cv %in% names(qc)) {
      v <- qc[[cv]][match(colnames(obj), qc$sample_id)]
      stopifnot(!anyNA(v))
      cd[[cv]] <- as.numeric(scale(v))
    } else {
      stopifnot(cv %in% names(cd))
    }
  }
  cd$group <- droplevels(factor(cd$group, levels = c(ref_level, trt_level)))
  terms <- c(unlist(cfg$covariates), covariates, "group")
  formula <- as.formula(paste("~", paste(terms, collapse = " + ")))
  design <- model.matrix(formula, data = cd)
  coef_name <- paste0("group", trt_level)
  stopifnot(coef_name == tail(colnames(design), 1))
  min_samples <- cfg$filter$min_samples %||% min(table(cd$group))
  if (!is.null(cfg$filter$min_samples)) min_samples <- min(min_samples, min(table(cd$group)))

  if (limma_project) {
    norm <- assay(obj, "normalized")
    keep <- rowSums(norm >= cfg$filter$min_count) >= min_samples
    logexpr <- log2(norm[keep, , drop = FALSE] + 1)
    fit <- eBayes(lmFit(logexpr, design), trend = isTRUE(cfg$de$trend %||% TRUE),
                  robust = isTRUE(cfg$de$robust %||% TRUE))
    res <- topTable(fit, coef = coef_name, number = Inf, sort.by = "none")
    tt <- data.frame(gene_id = rowData(obj)$gene_id[keep], SYMBOL = rowData(obj)$SYMBOL[keep],
                     log2FoldChange = res$logFC, stat = res$t, pvalue = res$P.Value, padj = res$adj.P.Val)
  } else {
    keep <- rowSums(counts(obj) >= cfg$filter$min_count) >= min_samples
    obj <- obj[keep, ]
    colData(obj) <- S4Vectors::DataFrame(cd)
    design(obj) <- formula
    obj <- DESeq(obj, fitType = cfg$de$fit_type, quiet = TRUE)
    res <- results(obj, contrast = c("group", trt_level, ref_level), alpha = cfg$de$padj)
    shr <- lfcShrink(obj, coef = paste0("group_", trt_level, "_vs_", ref_level), res = res,
                     type = "apeglm", quiet = TRUE)
    tt <- data.frame(gene_id = mcols(obj)$gene_id, SYMBOL = mcols(obj)$SYMBOL,
                     log2FoldChange = res$log2FoldChange, log2FoldChange_shrunk = shr$log2FoldChange,
                     stat = res$stat, pvalue = res$pvalue, padj = res$padj)
    logexpr <- assay(vst(obj, blind = TRUE, fitType = cfg$de$fit_type))
  }
  rownames(logexpr) <- tt$gene_id
  list(tt = tt, logexpr = logexpr, design = design, formula = deparse(formula), samples = ncol(obj))
}

### 2. Gene sets (Entrez IDs) ------------------------------------------------------------------
to_entrez <- function(ids) {
  key <- if (gene_id_type == "ENSEMBL") sub("\\.[0-9]+$", "", ids) else ids
  e <- suppressMessages(mapIds(orgdb, keys = key, keytype = gene_id_type, column = "ENTREZID",
                               multiVals = "first"))
  unname(e)
}
kegg_link <- read_tsv(snakemake@input$kegg_link, col_names = c("term", "gene"), col_types = "cc") |>
  mutate(term = sub("^path:", "", term), gene = sub("^[a-z]+:", "", gene))
kegg_names <- read_tsv(snakemake@input$kegg_names, col_names = c("term", "name"), col_types = "cc") |>
  mutate(term = sub("^path:", "", term), name = sub(" - [^-]+ \\([^)]*\\)$", "", name))
kegg_sets <- split(kegg_link$gene, kegg_link$term)

universe <- unique(na.omit(to_entrez(main_tt$gene_id)))
go_tab <- suppressMessages(AnnotationDbi::select(orgdb, keys = universe, keytype = "ENTREZID",
                                                  columns = c("GOALL", "ONTOLOGYALL")))
go_tab <- distinct(go_tab[!is.na(go_tab$GOALL) & go_tab$ONTOLOGYALL == "BP", c("GOALL", "ENTREZID")])
go_sets <- split(go_tab$ENTREZID, go_tab$GOALL)
go_names <- suppressMessages(AnnotationDbi::select(GO.db, keys = names(go_sets), keytype = "GOID",
                                                    columns = "TERM"))
go_names <- setNames(go_names$TERM, go_names$GOID)
message("Gene sets: KEGG ", length(kegg_sets), ", GO BP ", length(go_sets), " (before size bounds)")

# camera on one fitted model: log matrix rows mapped to Entrez (one row per Entrez ID, largest variance).
run_camera <- function(m, sets, names_of) {
  entrez <- to_entrez(rownames(m$logexpr))
  ok <- !is.na(entrez)
  y <- m$logexpr[ok, , drop = FALSE]
  entrez <- entrez[ok]
  o <- order(-apply(y, 1, var))
  y <- y[o, , drop = FALSE]
  entrez <- entrez[o]
  keep <- !duplicated(entrez)
  y <- y[keep, , drop = FALSE]
  rownames(y) <- entrez[keep]
  idx <- ids2indices(sets, rownames(y))
  idx <- idx[lengths(idx) >= min_gs & lengths(idx) <= max_gs]
  # Two variants: correlation estimated within each set (conservative, `Correlation`/`PValue`/`FDR`) and the
  # limma default of a fixed small inter-gene correlation of 0.01 (`PValue_cor0.01`/`FDR_cor0.01`).
  res <- camera(y, idx, m$design, contrast = ncol(m$design), inter.gene.cor = NA, sort = FALSE)
  fixed <- camera(y, idx, m$design, contrast = ncol(m$design), inter.gene.cor = 0.01, sort = FALSE)
  data.frame(ID = rownames(res), Description = unname(names_of[rownames(res)]), res,
             Direction_cor0.01 = fixed$Direction, PValue_cor0.01 = fixed$PValue, FDR_cor0.01 = fixed$FDR,
             row.names = NULL, check.names = FALSE) |>
    arrange(PValue)
}

### 3. Main model: camera ---------------------------------------------------------------------
message("Refitting the main model")
main <- fit_model()
stopifnot(nrow(main$tt) == nrow(main_tt))
cam_kegg <- run_camera(main, kegg_sets, setNames(kegg_names$name, kegg_names$term))
cam_go <- run_camera(main, go_sets, go_names)
write_csv(cam_kegg, out$camera_kegg)
write_csv(cam_go, out$camera_go)
message("camera FDR < 0.05 (estimated / fixed 0.01 correlation): KEGG ", sum(cam_kegg$FDR < 0.05), " / ",
        sum(cam_kegg$FDR_cor0.01 < 0.05), " of ", nrow(cam_kegg), "; GO BP ", sum(cam_go$FDR < 0.05), " / ",
        sum(cam_go$FDR_cor0.01 < 0.05), " of ", nrow(cam_go))

### 4. Sensitivity models ------------------------------------------------------------------------
lfc_col <- deg_lfc_col
main_deg <- main_tt$gene_id[is_deg(main_tt)]
models <- c(list(list(name = "main", description = "Model of the DE step", covariates = list(),
                      exclude_samples = list())), cfg$sensitivity)
summ <- list(); cams <- list(); genes <- list()
for (s in models) {
  message("Model: ", s$name)
  m <- if (s$name == "main") main else fit_model(unlist(s$covariates), unlist(s$exclude_samples))
  tt <- m$tt
  deg <- tt$gene_id[is_deg(tt)]
  st <- setNames(tt$stat, tt$gene_id)
  shared_genes <- intersect(names(st), main_tt$gene_id)
  ck <- if (s$name == "main") cam_kegg else run_camera(m, kegg_sets, setNames(kegg_names$name, kegg_names$term))
  summ[[s$name]] <- data.frame(
    model = s$name, description = s$description %||% "", design = m$formula, samples = m$samples,
    genes_tested = nrow(tt), padj_below_cutoff = sum(tt$padj < cfg$de$padj, na.rm = TRUE),
    deg_up = sum(tt[[lfc_col]][tt$gene_id %in% deg] > 0), deg_down = sum(tt[[lfc_col]][tt$gene_id %in% deg] < 0),
    main_degs_kept = sum(main_deg %in% deg), main_degs = length(main_deg),
    spearman_stat_vs_main = cor(st[shared_genes], main_tt$stat[match(shared_genes, main_tt$gene_id)],
                                method = "spearman", use = "complete.obs"),
    camera_kegg_fdr05 = sum(ck$FDR < 0.05), camera_kegg_fdr05_cor0.01 = sum(ck$FDR_cor0.01 < 0.05),
    check.names = FALSE)
  cams[[s$name]] <- data.frame(model = s$name, ck)
  genes[[s$name]] <- data.frame(model = s$name, tt[, intersect(c("gene_id", "SYMBOL", "log2FoldChange",
                                                                  "log2FoldChange_shrunk", "stat", "pvalue",
                                                                  "padj"), names(tt))])
}
summ <- bind_rows(summ)
print(summ)
write_tsv(summ, out$sensitivity)
write_csv(bind_rows(cams), out$sensitivity_camera)
sens_genes <- bind_rows(genes[names(genes) != "main"])
if (!nrow(sens_genes)) sens_genes <- data.frame(model = character(0), gene_id = character(0))
write_csv(sens_genes, out$sensitivity_genes)
