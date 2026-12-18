# ============================================================
# SCRIPT 03: ENRICHMENT ANALYSIS
# - GSEA (GO BP/CC/MF and KEGG) for every contrast, genes ranked by the limma moderated t. Probes are
#   collapsed to one value per Entrez ID (the probe with the largest |t|).
# - Comparison of the normalized enrichment scores (NES) across contrasts.
# - STRING network/enrichment of the DE genes and pathview maps for `primary_contrast`.
# KEGG uses the local annotation of the kegg_annotation rule (same as bulk-rna-seq).
# ============================================================
source(file.path(snakemake@scriptdir, "00_common.R"))
suppressPackageStartupMessages({
  library(clusterProfiler)
  library(enrichplot)
  library(pathview)
  library(STRINGdb)
  library(stringr)
})
out  <- snakemake@output
ecfg <- cfg$enrichment
suppressPackageStartupMessages(library(ecfg$orgdb, character.only = TRUE))
orgdb <- get(ecfg$orgdb)
primary <- cfg$primary_contrast
knames <- names(contrasts)

tables <- setNames(lapply(snakemake@input$tables, function(f)
  as.data.frame(read_csv(f, show_col_types = FALSE, col_types = cols(gene_id = "c")))), knames)

gsea_args <- list(minGSSize = ecfg$min_gs_size, maxGSSize = ecfg$max_gs_size,
                  pvalueCutoff = ecfg$pvalue_cutoff, pAdjustMethod = "BH", eps = 0, seed = TRUE,
                  verbose = FALSE)

# KEGG annotation ("path:mmu00010<TAB>mmu:100042025", "mmu00010<TAB>Glycolysis ... - Mus musculus (house mouse)")
kegg_link <- read_tsv(snakemake@input$kegg_link, col_names = c("term", "gene"), col_types = "cc") |>
  mutate(term = sub("^path:", "", term), gene = sub("^[a-z]+:", "", gene))
kegg_names <- read_tsv(snakemake@input$kegg_names, col_names = c("term", "name"), col_types = "cc") |>
  mutate(term = sub("^path:", "", term), name = sub(" - [^-]+ \\([^)]*\\)$", "", name))
message("KEGG annotation: ", n_distinct(kegg_link$term), " pathways, ", n_distinct(kegg_link$gene), " genes")

ranking <- function(tt) {
  g <- tt[!is.na(tt$gene_id) & !is.na(tt$stat), ]
  g <- g[order(-abs(g$stat)), ]
  g <- g[!duplicated(g$gene_id), ]
  sort(setNames(g$stat, g$gene_id), decreasing = TRUE)
}
fold_changes <- function(tt) {
  g <- tt[!is.na(tt$gene_id), ]
  g <- g[order(-abs(g$stat)), ]
  g <- g[!duplicated(g$gene_id), ]
  setNames(g$log2FoldChange, g$gene_id)
}

gsea_go <- list(); gsea_kegg <- list()
for (k in knames) {
  gl <- ranking(tables[[k]])
  message("== ", k, ": ", length(gl), " ranked genes")

  go <- do.call(gseGO, c(list(geneList = gl, ont = "ALL", keyType = "ENTREZID", OrgDb = orgdb), gsea_args))
  if (!is.null(go) && nrow(go@result)) go <- setReadable(go, OrgDb = orgdb, keyType = "ENTREZID")
  kg <- do.call(GSEA, c(list(geneList = gl, TERM2GENE = kegg_link, TERM2NAME = kegg_names), gsea_args))
  if (!is.null(kg) && nrow(kg@result)) kg <- setReadable(kg, OrgDb = orgdb, keyType = "ENTREZID")
  gsea_go[[k]] <- go; gsea_kegg[[k]] <- kg

  i <- match(k, knames)
  for (pair in list(list(obj = go, path = snakemake@output$go[[i]], what = "GO terms"),
                    list(obj = kg, path = snakemake@output$kegg[[i]], what = "KEGG pathways"))) {
    if (!is.null(pair$obj) && nrow(pair$obj@result)) {
      df <- as.data.frame(pair$obj) |>
        mutate(contrast = k, direction = ifelse(NES > 0, paste0("up in ", k), paste0("down in ", k))) |>
        arrange(p.adjust)
      write_csv(df, pair$path)
      message(k, ": ", nrow(df), " significant ", pair$what)
    } else {
      write_empty(pair$path, c("ID", "Description", "NES", "p.adjust", "contrast"), paste(k, pair$what))
    }
  }

  # <figure name="dotplot_GO">
  # Top 8 terms per ontology and direction
  if (!is.null(go) && nrow(go@result)) {
    top_go <- go@result |>
      mutate(sign = ifelse(NES > 0, "activated", "suppressed")) |>
      group_by(ONTOLOGY, sign) |> slice_min(p.adjust, n = 8, with_ties = FALSE) |> ungroup()
    go_dot <- go; go_dot@result <- go@result[go@result$ID %in% top_go$ID, ]
    save_plot(snakemake@output$dot_go[[i]],
              dotplot(go_dot, showCategory = nrow(go_dot@result), split = ".sign", font.size = 10,
                      label_format = 60) +
                facet_grid(ONTOLOGY ~ .sign, scales = "free_y", space = "free_y") +
                ggtitle(paste("GSEA GO:", k, "vs", ref_level)),
              width = 12, height = 3 + 0.3 * nrow(go_dot@result))
  } else placeholder_plot(snakemake@output$dot_go[[i]], paste("No significant GO term for", k))
  # </figure>

  # <figure name="dotplot_KEGG">
  if (!is.null(kg) && nrow(kg@result)) {
    save_plot(snakemake@output$dot_kegg[[i]],
              dotplot(kg, showCategory = 10, split = ".sign", font.size = 10, label_format = 50) +
                facet_grid(. ~ .sign) + ggtitle(paste("GSEA KEGG:", k, "vs", ref_level)),
              width = 10, height = 7)
  } else placeholder_plot(snakemake@output$dot_kegg[[i]], paste("No significant KEGG pathway for", k))
  # </figure>
}

# <figure name="gsea_comparison">
# NES of the most significant terms across contrasts (terms significant in at least one contrast; blank =
# not significant in that contrast). Top terms per contrast and direction, then ordered by clustering.
nes_heatmap <- function(objs, n_per, title) {
  res <- bind_rows(lapply(names(objs), function(k) {
    o <- objs[[k]]
    if (is.null(o) || !nrow(o@result)) return(NULL)
    as_tibble(o@result) |> dplyr::select(ID, Description, NES, p.adjust) |> mutate(contrast = k)
  }))
  if (!nrow(res)) return(ggplot() + annotate("text", 0, 0, label = "No significant set") + theme_void())
  top <- res |> mutate(sign = NES > 0) |> group_by(contrast, sign) |>
    slice_min(p.adjust, n = n_per, with_ties = FALSE) |> ungroup() |> pull(ID) |> unique()
  d <- res |> filter(ID %in% top) |>
    mutate(Description = str_trunc(Description, 60), contrast = factor(contrast, names(objs)))
  wide <- d |> dplyr::select(Description, contrast, NES) |> pivot_wider(names_from = contrast, values_from = NES,
                                                                   values_fn = mean)
  m <- as.matrix(wide[, -1]); m[is.na(m)] <- 0
  ord <- if (nrow(m) > 2) hclust(dist(m))$order else seq_len(nrow(m))
  d$Description <- factor(d$Description, levels = wide$Description[ord])
  ggplot(d, aes(contrast, Description, fill = NES)) +
    geom_tile(colour = "white") +
    geom_text(aes(label = sprintf("%.1f", NES)), size = 2.6) +
    scale_fill_gradient2(low = "#0066CC", mid = "white", high = "#CC0000", midpoint = 0) +
    labs(x = NULL, y = NULL, title = title) +
    theme_minimal(base_size = 9)
}
n_terms <- function(objs) sum(vapply(objs, function(o) if (is.null(o)) 0L else nrow(o@result), integer(1)))
save_plot(out$compare_go, nes_heatmap(gsea_go, 6, "GSEA GO: NES per contrast (significant sets only)"),
          width = 9, height = 4 + 0.16 * min(n_terms(gsea_go), 6 * 2 * length(knames)), limitsize = FALSE)
save_plot(out$compare_kegg, nes_heatmap(gsea_kegg, 8, "GSEA KEGG: NES per contrast (significant sets only)"),
          width = 8, height = 4 + 0.16 * min(n_terms(gsea_kegg), 8 * 2 * length(knames)), limitsize = FALSE)
# </figure>

# <figure name="gsea_primary">
# Running enrichment score of the most significant KEGG pathways of the primary contrast
kp <- gsea_kegg[[primary]]
if (!is.null(kp) && nrow(kp@result)) {
  ids <- seq_len(min(ecfg$gsea_plot_top_n %||% 3, nrow(kp@result)))
  save_plot(out$gsea_primary, gseaplot2(kp, geneSetID = ids, pvalue_table = FALSE, ES_geom = "line",
                                        title = paste("Top KEGG pathways,", primary)), width = 11, height = 8)
} else placeholder_plot(out$gsea_primary, "No significant KEGG pathway")
# </figure>

### Pathview (primary contrast) ------------------------------------------------
fc_primary <- fold_changes(tables[[primary]])
if (!is.null(kp) && nrow(kp@result)) {
  dir.create(file.path("plots", "pathview"), recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path("cache", "kegg", "pathview"), recursive = TRUE, showWarnings = FALSE)
  pv_dir <- normalizePath(file.path("plots", "pathview"), mustWork = TRUE)
  kegg_dir <- normalizePath(file.path("cache", "kegg", "pathview"), mustWork = TRUE)
  old_wd <- setwd(pv_dir)
  for (pw in head(kp@result$ID[order(kp@result$p.adjust)], ecfg$pathview_top_n %||% 3)) {
    message("Pathview: ", pw)
    tryCatch(pathview(gene.data = fc_primary, pathway.id = pw, species = ecfg$organism_kegg,
                      gene.idtype = "ENTREZ", kegg.dir = kegg_dir, out.suffix = primary),
             error = function(e) message("pathview ", pw, " failed: ", conditionMessage(e)))
  }
  setwd(old_wd)
}

### STRING (DE genes of the primary contrast) ---------------------------------------
tt <- tables[[primary]]
degs <- de_hits(tt) |> filter(!is.na(SYMBOL)) |> arrange(pvalue) |> distinct(SYMBOL, .keep_all = TRUE)
message("STRING: ", nrow(degs), " DE genes (", primary, ")")
dir.create(ecfg$string_cache, recursive = TRUE, showWarnings = FALSE)
string_db <- STRINGdb$new(version = ecfg$string_version, species = ecfg$string_species,
                          score_threshold = ecfg$string_score, network_type = "full",
                          input_directory = ecfg$string_cache)
hits <- character(0)
if (nrow(degs)) {
  mapped <- string_db$map(as.data.frame(degs), "SYMBOL", removeUnmappedRows = TRUE)
  mapped <- mapped[!duplicated(mapped$SYMBOL) & !duplicated(mapped$STRING_id), ]
  hits <- mapped$STRING_id
  message("Mapped to STRING: ", length(hits), " of ", nrow(degs))
}
if (length(hits) >= 2) {
  tryCatch({
    # <figure name="rede_PPI">
    colored <- string_db$add_diff_exp_color(mapped, logFcColStr = "log2FoldChange")
    payload <- string_db$post_payload(colored$STRING_id, colors = colored$color)
    png(out$ppi, width = 3000, height = 3000, res = 300)
    string_db$plot_network(hits, payload_id = payload)
    dev.off()
    # </figure>
  }, error = function(e) {
    message("STRING network plot failed: ", conditionMessage(e))
    placeholder_plot(out$ppi, "STRING network not available")
  })
  edges <- string_db$get_interactions(hits)
  edges$from <- mapped$SYMBOL[match(edges$from, mapped$STRING_id)]
  edges$to   <- mapped$SYMBOL[match(edges$to, mapped$STRING_id)]
  write_csv(edges, out$edges)
  write_csv(mapped[, c("SYMBOL", "gene_id", "probe_id", "log2FoldChange", "pvalue", "padj", "STRING_id")], out$nodes)

  universe <- string_db$map(tt |> filter(!is.na(SYMBOL)) |> distinct(SYMBOL) |> as.data.frame(), "SYMBOL",
                            removeUnmappedRows = TRUE)
  string_db$set_background(unique(universe$STRING_id))
  enrich <- string_db$get_enrichment(hits)
  write_csv(enrich, out$string)

  # <figure name="enrichment_STRING">
  sig <- enrich |> filter(category %in% c("Process", "KEGG", "RCTM", "WikiPathways"), fdr < 0.05) |>
    group_by(category) |> slice_min(fdr, n = 8, with_ties = FALSE) |> ungroup() |>
    mutate(description = str_wrap(description, 45))
  if (nrow(sig)) {
    save_plot(out$string_plot,
              ggplot(sig, aes(-log10(fdr), reorder(description, -fdr), fill = category)) +
                geom_col() + facet_grid(category ~ ., scales = "free_y", space = "free_y") +
                labs(x = expression(-log[10](FDR)), y = NULL,
                     title = paste("STRING enrichment of the DE genes,", primary)) +
                theme_bw(base_size = 10) + theme(legend.position = "none"),
              width = 9, height = 2 + 0.3 * nrow(sig))
  } else placeholder_plot(out$string_plot, "No STRING term with FDR < 0.05")
  # </figure>
} else {
  message("Fewer than 2 DE genes mapped to STRING; skipping network and enrichment.")
  for (p in c(out$edges, out$nodes, out$string)) write_empty(p, what = "STRING results")
  placeholder_plot(out$ppi, "Fewer than 2 DE genes mapped to STRING")
  placeholder_plot(out$string_plot, "Fewer than 2 DE genes mapped to STRING")
}

writeLines(capture.output(sessionInfo()), out$session)
message("Done")
