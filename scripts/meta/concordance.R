# ============================================================
# Concordance between datasets, before any pooling (audit AUD-13, AUD-29).
# Do the datasets agree on the direction and size of the effect?
#   design_table.tsv        one row per dataset: design fields, n per group, genes tested, DEGs up/down
#   concordance_genes.tsv   per pair: genes tested in both, Spearman of stat and of log2FoldChange (MLE),
#                           bootstrap 95% CI of the stat correlation (resampling genes)
#   concordance_sets.tsv    per pair and collection (KEGG, GO_BP): shared sets and Spearman of the signed
#                           camera scores; summary rows: sets with nominal p < 0.05 in the same direction
#                           in >= 3 datasets
#   overlap_directional.tsv DEG overlap per pair and direction (up-up, down-down, up-down, down-up),
#                           hypergeometric test, universe = genes tested in both, BH over the table
#   plots/concordance.png   heatmaps of the gene-level and the KEGG set-level Spearman correlations
# Genes are matched by `key` from results/gene_map.csv; genes without a key are never matched.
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
  library(tidyr)
  library(ggplot2)
  library(patchwork)
})

cfg <- snakemake@config
ds <- names(cfg$datasets)
seed <- if (!is.null(cfg$seed)) cfg$seed else 123
n_boot <- 200
set.seed(seed)
t0 <- Sys.time()

pairs <- t(combn(ds, 2))
colnames(pairs) <- c("dataset_a", "dataset_b")
pairs <- as_tibble(pairs)

# ---------------- inputs ----------------
gene_map <- read_csv(snakemake@input$gene_map, show_col_types = FALSE,
                     col_types = cols(.default = col_character())) %>%
  filter(!is.na(key), key != "") %>%
  distinct(dataset, gene_id, key)
all_degs <- read_csv(snakemake@input$degs, show_col_types = FALSE) %>%
  select(key, dataset, direction)

# Per-dataset gene table: one row per key (the row with the largest |stat| when several genes share a key).
read_genes <- function(d) {
  tt <- read_csv(file.path(cfg$datasets[[d]]$project, "results", "top_table.csv"),
                 show_col_types = FALSE, col_types = cols(gene_id = col_character()))
  tt %>%
    inner_join(gene_map %>% filter(dataset == d), by = "gene_id") %>%
    filter(!is.na(stat), !is.na(log2FoldChange)) %>%
    group_by(key) %>% slice_max(abs(stat), n = 1, with_ties = FALSE) %>% ungroup() %>%
    select(key, stat, log2FoldChange)
}
genes <- list()
for (d in ds) {
  if (!d %in% gene_map$dataset) { message(d, ": not in gene_map.csv, skipped at gene level"); next }
  genes[[d]] <- read_genes(d)
  message(d, ": ", nrow(genes[[d]]), " genes with a key and a statistic")
}

# ---------------- 1. design table ----------------
design_row <- function(d) {
  x <- cfg$datasets[[d]]
  sm <- read_tsv(file.path(x$project, "results", "de_summary.tsv"), show_col_types = FALSE)
  cd_file <- file.path(x$project, "data", "colData.csv")
  n_txt <- NA_character_; n_min <- NA_integer_; n_tot <- NA_integer_
  if (file.exists(cd_file)) {
    cd <- read_csv(cd_file, show_col_types = FALSE)
    if ("group" %in% names(cd)) {
      tb <- table(cd$group)
      n_txt <- paste0(names(tb), "=", as.integer(tb), collapse = "; ")
      n_min <- min(tb); n_tot <- sum(tb)
    }
  }
  tibble(dataset = d, species = x$species, treatment = x$treatment, method = x$method,
         stat_type = x$stat_type,
         drug_class = x$design$drug_class, sex = x$design$sex, age = x$design$age,
         region = x$design$region, time_after = x$design$time_after, platform = x$design$platform,
         contrast = sm$contrast[1], model = sm$design[1],
         n_per_group = n_txt, n_min_group = n_min, n_samples = n_tot,
         genes_tested = sm$genes_tested[1], deg_up = sm$deg_up[1], deg_down = sm$deg_down[1])
}
design <- bind_rows(lapply(ds, design_row))
write_tsv(design, snakemake@output$design)

# ---------------- 2. gene-level concordance ----------------
pair_gene <- function(a, b) {
  base <- tibble(dataset_a = a, dataset_b = b, n = 0L, spearman_stat = NA_real_,
                 stat_ci_low = NA_real_, stat_ci_high = NA_real_, spearman_lfc = NA_real_)
  if (is.null(genes[[a]]) || is.null(genes[[b]])) return(base)
  m <- inner_join(genes[[a]], genes[[b]], by = "key", suffix = c("_a", "_b"))
  base$n <- nrow(m)
  if (nrow(m) < 10) return(base)
  base$spearman_stat <- cor(m$stat_a, m$stat_b, method = "spearman")
  base$spearman_lfc <- cor(m$log2FoldChange_a, m$log2FoldChange_b, method = "spearman")
  bs <- replicate(n_boot, {
    i <- sample.int(nrow(m), replace = TRUE)
    cor(m$stat_a[i], m$stat_b[i], method = "spearman")
  })
  ci <- quantile(bs, c(0.025, 0.975), na.rm = TRUE)
  base$stat_ci_low <- unname(ci[1]); base$stat_ci_high <- unname(ci[2])
  base
}
conc_genes <- bind_rows(Map(pair_gene, pairs$dataset_a, pairs$dataset_b))
write_tsv(conc_genes, snakemake@output$genes)
message("Gene-level concordance done (", n_boot, " bootstrap resamples, seed ", seed, ")")

# ---------------- 3. set-level concordance ----------------
read_sets <- function(file, collection, d) {
  if (!file.exists(file)) { message(d, ": ", file, " missing, skipped for ", collection); return(NULL) }
  x <- read_csv(file, show_col_types = FALSE)
  if (!all(c("ID", "Direction", "PValue") %in% names(x))) {
    message(d, ": ", file, " lacks ID/Direction/PValue, skipped"); return(NULL)
  }
  x %>%
    mutate(set = if (collection == "KEGG") sub("^[A-Za-z]+", "", ID) else ID,
           sign = ifelse(Direction == "Up", 1, -1),
           score = qnorm(1 - pmax(PValue, 1e-300) / 2) * sign) %>%
    filter(!is.na(score)) %>%
    distinct(set, .keep_all = TRUE) %>%
    select(set, Description, PValue, sign, score)
}
camera_file <- c(KEGG = "camera_KEGG.csv", GO_BP = "camera_GO_BP.csv")
sets <- list()
for (col in names(camera_file)) {
  sets[[col]] <- list()
  for (d in ds) {
    s <- read_sets(file.path(cfg$datasets[[d]]$project, "results", camera_file[[col]]), col, d)
    if (!is.null(s)) sets[[col]][[d]] <- s
  }
}

set_pairs <- list(); set_summary <- list()
for (col in names(sets)) {
  sc <- sets[[col]]
  for (k in seq_len(nrow(pairs))) {
    a <- pairs$dataset_a[k]; b <- pairs$dataset_b[k]
    r <- tibble(row_type = "pair", collection = col, dataset_a = a, dataset_b = b,
                n_shared = 0L, spearman_score = NA_real_)
    if (!is.null(sc[[a]]) && !is.null(sc[[b]])) {
      m <- inner_join(sc[[a]], sc[[b]], by = "set", suffix = c("_a", "_b"))
      r$n_shared <- nrow(m)
      if (nrow(m) >= 10) r$spearman_score <- cor(m$score_a, m$score_b, method = "spearman")
    }
    set_pairs[[length(set_pairs) + 1]] <- r
  }
  if (length(sc)) {
    long <- bind_rows(lapply(names(sc), function(d) mutate(sc[[d]], dataset = d)))
    cons <- long %>% filter(PValue < 0.05) %>%
      group_by(set) %>%
      summarise(n_up = sum(sign > 0), n_down = sum(sign < 0), desc = first(Description), .groups = "drop") %>%
      mutate(n_same_direction = pmax(n_up, n_down)) %>%
      filter(n_same_direction >= 3) %>% arrange(desc(n_same_direction))
    set_summary[[col]] <- tibble(row_type = "summary", collection = col,
                                 n_datasets = length(sc), n_sets_total = n_distinct(long$set),
                                 n_sets_p05_same_direction_ge3 = nrow(cons))
    message(col, ": ", nrow(cons), " sets with p < 0.05 in the same direction in >= 3 of ", length(sc), " datasets")
    if (nrow(cons)) {
      top <- head(cons, 15)
      message(paste0("  ", top$set, " ", top$desc, " (up ", top$n_up, ", down ", top$n_down, ")", collapse = "\n"))
    }
  }
}
conc_sets <- bind_rows(bind_rows(set_pairs), bind_rows(set_summary))
write_tsv(conc_sets, snakemake@output$sets)

# ---------------- 4. directional DEG overlap ----------------
dirs <- list(c("up", "up"), c("down", "down"), c("up", "down"), c("down", "up"))
ov <- list()
for (k in seq_len(nrow(pairs))) {
  a <- pairs$dataset_a[k]; b <- pairs$dataset_b[k]
  if (is.null(genes[[a]]) || is.null(genes[[b]])) next
  universe <- intersect(genes[[a]]$key, genes[[b]]$key)
  N <- length(universe)
  for (dr in dirs) {
    ka <- all_degs$key[all_degs$dataset == a & all_degs$direction == dr[1] & all_degs$key %in% universe]
    kb <- all_degs$key[all_degs$dataset == b & all_degs$direction == dr[2] & all_degs$key %in% universe]
    ka <- unique(ka); kb <- unique(kb)
    n_ov <- length(intersect(ka, kb))
    ov[[length(ov) + 1]] <- tibble(
      dataset_a = a, dataset_b = b, direction_a = dr[1], direction_b = dr[2],
      type = ifelse(dr[1] == dr[2], "concordant", "discordant"),
      universe = N, n_a = length(ka), n_b = length(kb), n = n_ov,
      expected = length(ka) * length(kb) / N,
      fold_enrichment = ifelse(length(ka) * length(kb) > 0, n_ov / (length(ka) * length(kb) / N), NA_real_),
      p_value = if (N > 0) phyper(n_ov - 1, length(ka), N - length(ka), length(kb), lower.tail = FALSE) else NA_real_)
  }
}
overlap <- bind_rows(ov)
if (nrow(overlap)) overlap$padj_BH <- p.adjust(overlap$p_value, method = "BH")
write_tsv(overlap, snakemake@output$overlap)
sig <- overlap %>% filter(!is.na(padj_BH), padj_BH < 0.05, n > 0)
message("Directional overlaps with BH < 0.05: ", nrow(sig))
if (nrow(sig)) message(paste0("  ", sig$dataset_a, " ", sig$direction_a, " x ", sig$dataset_b, " ",
                              sig$direction_b, ": n = ", sig$n, ", expected ", round(sig$expected, 1),
                              ", padj ", signif(sig$padj_BH, 2), collapse = "\n"))

# ---------------- 5. plot ----------------
# <figure name="concordance">
to_mat <- function(df, a, b, v) {
  full <- expand.grid(x = ds, y = ds, stringsAsFactors = FALSE)
  full$value <- NA_real_
  for (i in seq_len(nrow(df))) {
    full$value[full$x == df[[a]][i] & full$y == df[[b]][i]] <- df[[v]][i]
    full$value[full$x == df[[b]][i] & full$y == df[[a]][i]] <- df[[v]][i]
  }
  full$value[full$x == full$y] <- 1
  full$x <- factor(full$x, levels = ds)
  full$y <- factor(full$y, levels = rev(ds))
  full
}
heat <- function(mat, title) {
  ggplot(mat, aes(x, y, fill = value)) +
    geom_tile(colour = "white") +
    geom_text(aes(label = ifelse(is.na(value), "NA", sprintf("%.2f", value))), size = 3.2) +
    scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0,
                         limits = c(-1, 1), na.value = "grey85", name = "Spearman") +
    coord_fixed() +
    labs(title = title, x = NULL, y = NULL) +
    theme_minimal(base_size = 11) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid = element_blank(),
          plot.title = element_text(size = 11, face = "bold"))
}
p_gene <- heat(to_mat(conc_genes, "dataset_a", "dataset_b", "spearman_stat"),
               "Genes: Spearman of the test statistic")
kegg_pairs <- conc_sets %>% filter(row_type == "pair", collection == "KEGG")
p_set <- heat(to_mat(kegg_pairs, "dataset_a", "dataset_b", "spearman_score"),
              "KEGG sets: Spearman of the signed camera score")
p <- (p_gene + p_set) + plot_layout(guides = "collect") &
  theme(legend.position = "bottom")
ggsave(snakemake@output$plot, p, width = 13, height = 6.8, dpi = 150, bg = "white")
# </figure>

message("Done in ", round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1), " s")
