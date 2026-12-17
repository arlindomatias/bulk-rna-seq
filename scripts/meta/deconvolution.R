# ============================================================
# Cell-type deconvolution of every dataset with the GSE216146 scRNA-seq as reference (audit stage 8).
# Tests whether a treatment effect seen in bulk RNA-seq can be explained by a change in cell composition
# (or by dissection differences) before reading it as a change of expression inside cells.
#
# Reference (config `deconvolution:`): raw GEO files of GSE216146 in $DATA/<raw_dir> (cells x genes MatrixMarket
# triplets read as in scripts/de/01_prepare_scrna.R), cells of the reference conditions (PBS, no stimulation) of the
# cell types in `cell_types`. Genes are renamed with the reference project's results/symbol_updates.csv and
# mapped to the cross-dataset key (results/gene_map.csv, mouse Ensembl ID; rat genes through 1:1 orthologs), so
# every dataset is deconvolved on the genes it shares with the reference.
#
# Method, per dataset:
#   1. reference profile of a cell type = summed counts of its reference cells over the shared genes -> CPM;
#   2. markers per type: CPM >= min_cpm and log2((CPM + 1) / (max CPM of the other types + 1)) >= min_log2fc, the
#      top n_per_type by that ratio; a type with < 3 markers is not estimated (NA);
#   3. bulk expression = normalized counts (DESeq2 projects) or 2^x - 1 of the log2 table (limma projects;
#      GSE267844 is FPKM) -> CPM over the shared genes;
#   4. non-negative least squares (Lawson-Hanson, implemented here) of the bulk CPM of the marker genes on the
#      reference profiles; with scale_genes every marker row is divided by its mean reference CPM (equal weight
#      per gene); the coefficients are scaled to sum to 1 (mRNA fractions);
#   5. cell fractions = mRNA fraction / mean UMIs per cell of the type (reference cells), scaled to sum to 1.
# GSE216146 itself: the reference holds its own PBS samples, so for those samples the reference is rebuilt
# without the sample (leave-one-out).
#
# Validation (same gene universe as each dataset): (a) simulated mixtures of a held-out PBS sample (Dirichlet(1)
# cell-type proportions, `mixture_cells` cells drawn within type with replacement; reference rebuilt without that
# sample); (b) pseudobulk of every GSE216146 sample (reference without the sample if it is a PBS sample) against its
# true cell fractions. Correlation, RMSE and bias per cell type.
# Tests: treated vs control proportions per dataset and cell type (Welch t, BH over all tests).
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
  library(Matrix)
  library(ggplot2)
  library(patchwork)
})

cfg <- snakemake@config
dcfg <- cfg$deconvolution
set.seed(dcfg$seed)
out <- snakemake@output
types <- unlist(dcfg$cell_types)
mk_cfg <- dcfg$markers
min_markers <- 3
t0 <- Sys.time()

### 1. Non-negative least squares (Lawson-Hanson active set) ------------------------
nnls_lh <- function(A, b, tol = 1e-10, maxit = 500) {
  n <- ncol(A)
  x <- numeric(n)
  P <- rep(FALSE, n)
  w <- drop(crossprod(A, b))
  it <- 0
  while (any(!P) && max(w[!P]) > tol && it < maxit) {
    it <- it + 1
    j <- which(!P)[which.max(w[!P])]
    P[j] <- TRUE
    repeat {
      s <- numeric(n)
      Ap <- A[, P, drop = FALSE]
      s[P] <- tryCatch(solve(crossprod(Ap), crossprod(Ap, b)), error = function(e) rep(0, sum(P)))
      if (all(s[P] > tol)) { x <- s; break }
      bad <- P & s <= tol
      alpha <- min(x[bad] / (x[bad] - s[bad]))
      x <- x + alpha * (s - x)
      P <- P & x > tol
      x[!P] <- 0
      if (!any(P)) break
    }
    w <- drop(crossprod(A, b - A %*% x))
  }
  x
}

### 2. Reference: cells, counts, gene keys -----------------------------------------------
data_root <- Sys.getenv("DATA")
if (!nzchar(data_root)) stop("Set the DATA environment variable (heavy files live in $DATA/<dataset>/)")
raw_file <- function(f) {
  p <- file.path(data_root, dcfg$raw_dir, f)
  if (!file.exists(p)) stop("Missing input file: ", p)
  p
}
gene_map <- read_csv(snakemake@input$gene_map, show_col_types = FALSE)
ds_names <- names(cfg$datasets)
ref_ds <- ds_names[basename(vapply(cfg$datasets, function(d) d$project, "")) == basename(dcfg$reference_project)]
stopifnot(length(ref_ds) == 1)
ref_coldata <- read_csv(file.path(cfg$datasets[[ref_ds]]$project, "data", "colData.csv"), show_col_types = FALSE)

cells <- read_tsv(raw_file(dcfg$cells_file), show_col_types = FALSE, progress = FALSE, name_repair = "unique_quiet")
names(cells)[1] <- "barcode"
genes <- read_tsv(raw_file(dcfg$genes_file), show_col_types = FALSE, progress = FALSE,
                  name_repair = "unique_quiet")[[1]]
hdr <- readLines(gzfile(raw_file(dcfg$matrix_file)), n = 30)
dims_line <- hdr[!startsWith(hdr, "%")][1]
dims <- as.integer(strsplit(trimws(dims_line), "\\s+")[[1]])
tr <- read_delim(raw_file(dcfg$matrix_file), delim = " ", skip = which(hdr == dims_line),
                 col_names = c("i", "j", "x"), col_types = "iid", progress = FALSE)
stopifnot(nrow(tr) == dims[3], all(tr$x == round(tr$x)))
if (dims[1] == nrow(cells) && dims[2] == length(genes)) {
  m <- sparseMatrix(i = tr$j, j = tr$i, x = tr$x, dims = dims[2:1])         # genes x cells
} else if (dims[1] == length(genes) && dims[2] == nrow(cells)) {
  m <- sparseMatrix(i = tr$i, j = tr$j, x = tr$x, dims = dims)
} else stop("Matrix dimensions do not match the cell table and gene list")
rm(tr); invisible(gc())
if ("n_genes_by_counts" %in% names(cells)) {
  r <- cor(colSums(m > 0), cells$n_genes_by_counts)
  message("Correlation of detected genes per cell with n_genes_by_counts: ", signif(r, 6))
  if (r < 0.99) stop("Cell order of the matrix does not match the cell table")
}
umi_all <- colSums(m)

samp <- cells[[dcfg$sample_column]]
cond <- cells[[dcfg$condition_column]]
typ <- cells[[dcfg$cell_type_column]]
ref_samples_all <- sort(unique(samp[cond %in% unlist(dcfg$reference_conditions)]))
use_samples <- union(ref_samples_all, ref_coldata$sample_id)
use <- samp %in% use_samples & typ %in% types
message("Reference samples (", paste(unlist(dcfg$reference_conditions), collapse = ", "), "): ",
        paste(ref_samples_all, collapse = ", "), "; cells used: ", sum(use), " of ", length(use),
        " (cell types excluded: ", paste(unlist(dcfg$exclude_cell_types), collapse = ", "), ")")

upd <- read_csv(snakemake@input$symbol_updates, show_col_types = FALSE)
sym_map <- setNames(upd$new, upd$original)
sym <- ifelse(genes %in% names(sym_map), sym_map[genes], genes)
gm_ref <- gene_map |> filter(dataset == ref_ds, !is.na(key))
key_ref <- gm_ref$key[match(sym, gm_ref$gene_id)]
keep_g <- which(!is.na(key_ref) & !duplicated(key_ref))
message("Reference genes with a cross-dataset key: ", length(keep_g), " of ", length(genes))
m <- m[keep_g, use]
rownames(m) <- key_ref[keep_g]
samp <- samp[use]; typ <- typ[use]; umi <- umi_all[use]
rm(umi_all); invisible(gc())

# Pseudobulk per type (list of genes x samples matrices) and per-sample cell numbers / UMIs.
st <- paste(samp, typ, sep = "||")
all_keys <- rownames(m)
pbt <- setNames(vector("list", length(types)), types)
n_cells <- umi_sum <- matrix(0, length(use_samples), length(types), dimnames = list(use_samples, types))
for (t in types) {
  sel <- which(typ == t)
  f <- factor(samp[sel], levels = use_samples)
  agg <- sparseMatrix(i = seq_along(sel), j = as.integer(f), x = 1, dims = c(length(sel), length(use_samples)))
  pbt[[t]] <- as.matrix(m[, sel] %*% agg)
  colnames(pbt[[t]]) <- use_samples
  n_cells[, t] <- tabulate(as.integer(f), length(use_samples))
  umi_sum[, t] <- as.vector(tapply(umi[sel], f, sum, default = 0))
}
message("Cells per type in the reference samples: ",
        paste(types, colSums(n_cells[ref_samples_all, , drop = FALSE]), sep = "=", collapse = ", "))

### 3. Reference profile, markers, estimation ------------------------------------------
ref_cache <- new.env()
make_ref <- function(ref_samples, keys) {
  id <- paste(c(length(keys), sum(match(keys, all_keys)), sort(ref_samples)), collapse = "|")
  if (!is.null(ref_cache[[id]])) return(ref_cache[[id]])
  cnt <- vapply(types, function(t) rowSums(pbt[[t]][keys, ref_samples, drop = FALSE]), numeric(length(keys)))
  cpm <- sweep(cnt, 2, colSums(cnt), "/") * 1e6
  u <- colSums(umi_sum[ref_samples, , drop = FALSE]) / pmax(colSums(n_cells[ref_samples, , drop = FALSE]), 1)
  mk <- lapply(types, function(t) {
    oth <- do.call(pmax, lapply(setdiff(types, t), function(o) cpm[, o]))
    lfc <- log2((cpm[, t] + 1) / (oth + 1))
    idx <- which(cpm[, t] >= mk_cfg$min_cpm & lfc >= mk_cfg$min_log2fc)
    rownames(cpm)[idx[order(-lfc[idx])][seq_len(min(mk_cfg$n_per_type, length(idx)))]]
  })
  names(mk) <- types
  kept <- types[lengths(mk) >= min_markers]
  genes_mk <- unique(unlist(mk[kept]))
  R <- cpm[genes_mk, kept, drop = FALSE]
  sf <- if (isTRUE(dcfg$scale_genes)) rowMeans(R) else rep(1, nrow(R))
  res <- list(A = R / sf, sf = sf, kept = kept, u = u, n_markers = lengths(mk), genes = genes_mk)
  ref_cache[[id]] <- res
  res
}

# bulk: genes (keys) x samples, any scale; returns list(mrna, cell, fit_r) with types x samples
estimate <- function(ref, bulk) {
  b <- bulk[ref$genes, , drop = FALSE]
  cpm_all <- sweep(bulk, 2, colSums(bulk), "/") * 1e6
  B <- cpm_all[ref$genes, , drop = FALSE] / ref$sf
  mrna <- cell <- matrix(NA_real_, length(types), ncol(B), dimnames = list(types, colnames(B)))
  fit_r <- setNames(rep(NA_real_, ncol(B)), colnames(B))
  for (j in seq_len(ncol(B))) {
    w <- nnls_lh(ref$A, B[, j])
    if (sum(w) <= 0) next
    fit_r[j] <- suppressWarnings(cor(drop(ref$A %*% w), B[, j]))
    wn <- w / sum(w)
    wc <- wn / ref$u[ref$kept]
    mrna[ref$kept, j] <- wn
    cell[ref$kept, j] <- wc / sum(wc)
  }
  list(mrna = mrna, cell = cell, fit_r = fit_r)
}
frac_col <- if (isTRUE(dcfg$cell_fractions)) "cell" else "mrna"

### 4. Validation ------------------------------------------------------------------------
# Simulated mixtures of every held-out reference sample (generated once, subset to each dataset's genes).
n_mix <- dcfg$validation$n_mixtures
n_draw <- dcfg$validation$mixture_cells
mixtures <- list()
for (h in ref_samples_all) {
  idx <- lapply(types, function(t) which(samp == h & typ == t))
  names(idx) <- types
  avail <- types[lengths(idx) > 0]
  counts_mat <- matrix(0, nrow(m), n_mix)
  truth <- matrix(0, length(types), n_mix, dimnames = list(types, NULL))
  for (k in seq_len(n_mix)) {
    p <- rgamma(length(avail), 1); p <- p / sum(p)
    n_t <- as.vector(rmultinom(1, n_draw, p))
    v <- numeric(ncol(m))
    for (a in seq_along(avail)) {
      ii <- idx[[avail[a]]]
      pick <- if (length(ii) == 1) rep(ii, n_t[a]) else sample(ii, n_t[a], replace = TRUE)
      tb <- table(pick)
      v[as.integer(names(tb))] <- v[as.integer(names(tb))] + as.vector(tb)
    }
    counts_mat[, k] <- as.vector(m %*% v)
    truth[avail, k] <- n_t / n_draw
  }
  rownames(counts_mat) <- rownames(m)
  mixtures[[h]] <- list(counts = counts_mat, truth = truth)
}

# Dataset expression (keys x samples) and groups.
load_bulk <- function(ds) {
  d <- cfg$datasets[[ds]]
  proj <- d$project
  limma <- startsWith(d$method, "limma")
  idx <- which(ds_names == ds)
  expr <- read_csv(snakemake@input$expression[[idx]], show_col_types = FALSE)
  cd <- read_csv(snakemake@input$coldata[[idx]], show_col_types = FALSE)
  sm <- read_tsv(snakemake@input$summaries[[idx]], show_col_types = FALSE)
  lv <- strsplit(sm$contrast[1], " vs ", fixed = TRUE)[[1]]
  trt <- lv[1]; ref <- lv[2]
  cd <- cd[cd$sample_id %in% colnames(expr) & cd$group %in% c(ref, trt), , drop = FALSE]
  x <- as.matrix(expr[, cd$sample_id])
  if (limma) x <- 2^x - 1
  x[x < 0] <- 0
  gm <- gene_map |> filter(dataset == ds, !is.na(key), gene_id %in% expr$gene_id)
  gm <- gm[!duplicated(gm$key) & !duplicated(gm$gene_id), ]
  x <- x[match(gm$gene_id, expr$gene_id), , drop = FALSE]
  rownames(x) <- gm$key
  list(x = x, cd = cd, trt = trt, ref = ref)
}

val_rows <- list(); val_points <- list()
for (ds in ds_names) {
  b <- load_bulk(ds)
  keys <- intersect(all_keys, rownames(b$x))
  message(ds, ": ", length(keys), " genes shared with the reference")
  # (a) simulated mixtures
  est_sim <- list()
  for (h in ref_samples_all) {
    ref <- make_ref(setdiff(ref_samples_all, h), keys)
    mix <- mixtures[[h]]$counts[keys, , drop = FALSE]
    e <- estimate(ref, mix)[[frac_col]]
    tt <- mixtures[[h]]$truth
    est_sim[[h]] <- tibble(sample = h, mixture = rep(seq_len(n_mix), each = length(types)),
                           cell_type = rep(types, n_mix), true = as.vector(tt), est = as.vector(e))
  }
  # (b) pseudobulk of the reference dataset samples against the true cell fractions
  est_pb <- list()
  for (s in ref_coldata$sample_id) {
    ref <- make_ref(setdiff(ref_samples_all, s), keys)
    bulk_s <- vapply(types, function(t) pbt[[t]][keys, s], numeric(length(keys)))
    e <- estimate(ref, matrix(rowSums(bulk_s), ncol = 1, dimnames = list(keys, s)))[[frac_col]]
    tr_f <- n_cells[s, ] / sum(n_cells[s, ])
    est_pb[[s]] <- tibble(sample = s, mixture = 1L, cell_type = types, true = as.vector(tr_f), est = as.vector(e))
  }
  pts <- bind_rows(simulated = bind_rows(est_sim), pseudobulk = bind_rows(est_pb), .id = "kind") |>
    mutate(dataset = ds)
  val_points[[ds]] <- pts
}
points <- bind_rows(val_points)
summ <- function(df) {
  ok <- is.finite(df$est) & is.finite(df$true)
  df <- df[ok, ]
  tibble(n = nrow(df), r = if (nrow(df) > 2 && sd(df$est) > 0 && sd(df$true) > 0) cor(df$est, df$true) else NA_real_,
         rmse = sqrt(mean((df$est - df$true)^2)), bias = mean(df$est - df$true), mean_true = mean(df$true))
}
validation <- bind_rows(
  points |> group_by(dataset, kind, cell_type) |> group_modify(~ summ(.x)) |> ungroup(),
  points |> group_by(dataset, kind) |> group_modify(~ summ(.x)) |> ungroup() |> mutate(cell_type = "ALL")
) |> arrange(dataset, kind, cell_type == "ALL", cell_type)
write_tsv(validation, out$validation)
print(as.data.frame(validation |> filter(cell_type == "ALL")))

### 5. Proportions in every dataset -----------------------------------------------------
prop_rows <- list()
for (ds in ds_names) {
  b <- load_bulk(ds)
  keys <- intersect(all_keys, rownames(b$x))
  cd <- b$cd
  est_cell <- est_mrna <- matrix(NA_real_, length(types), nrow(cd), dimnames = list(types, cd$sample_id))
  fit_r <- setNames(rep(NA_real_, nrow(cd)), cd$sample_id)
  if (ds == ref_ds) {
    for (s in cd$sample_id) {                      # leave-one-out reference for the reference's own PBS samples
      ref <- make_ref(setdiff(ref_samples_all, s), keys)
      e <- estimate(ref, b$x[keys, s, drop = FALSE])
      est_cell[, s] <- e$cell[, 1]; est_mrna[, s] <- e$mrna[, 1]; fit_r[s] <- e$fit_r
    }
    nm <- make_ref(setdiff(ref_samples_all, ref_samples_all[1]), keys)$n_markers
  } else {
    ref <- make_ref(ref_samples_all, keys)
    e <- estimate(ref, b$x[keys, , drop = FALSE])
    est_cell[] <- e$cell; est_mrna[] <- e$mrna; fit_r[] <- e$fit_r
    nm <- ref$n_markers
  }
  message(ds, ": ", length(keys), " shared genes, markers ", paste(names(nm), nm, sep = "=", collapse = ", "),
          "; median fit r ", signif(median(fit_r, na.rm = TRUE), 3))
  prop_rows[[ds]] <- tibble(
    dataset = ds, sample = rep(cd$sample_id, each = length(types)),
    group = rep(cd$group, each = length(types)),
    role = ifelse(group == b$trt, "treated", "control"),
    cell_type = rep(types, nrow(cd)),
    proportion = as.vector(if (frac_col == "cell") est_cell else est_mrna),
    mrna_fraction = as.vector(est_mrna), cell_fraction = as.vector(est_cell),
    n_markers = rep(as.integer(nm[types]), nrow(cd)), n_genes = length(keys),
    fit_r = rep(fit_r, each = length(types)))
}
props <- bind_rows(prop_rows)
write_tsv(props, out$proportions)

### 6. Treated vs control ----------------------------------------------------------------
tests <- props |>
  group_by(dataset, cell_type) |>
  group_modify(function(d, key) {
    x <- d$proportion[d$role == "treated"]; y <- d$proportion[d$role == "control"]
    ok <- length(na.omit(x)) >= 2 && length(na.omit(y)) >= 2 && (sd(x, na.rm = TRUE) + sd(y, na.rm = TRUE)) > 0
    tt <- if (ok) t.test(x, y) else NULL
    tibble(n_treated = sum(!is.na(x)), n_control = sum(!is.na(y)),
           mean_treated = mean(x, na.rm = TRUE), mean_control = mean(y, na.rm = TRUE),
           diff = mean_treated - mean_control,
           statistic = if (ok) unname(tt$statistic) else NA_real_, df = if (ok) unname(tt$parameter) else NA_real_,
           p_value = if (ok) tt$p.value else NA_real_)
  }) |>
  ungroup() |>
  mutate(padj = p.adjust(p_value, "BH"),
         dataset = factor(dataset, levels = ds_names)) |>
  arrange(dataset, p_value) |>
  mutate(dataset = as.character(dataset))
write_tsv(tests, out$tests)
print(as.data.frame(tests |> filter(is.finite(p_value), p_value < 0.05)))

### 7. Figure ------------------------------------------------------------------------------
# <figure name="deconvolution">
pal <- c(Astrocyte = "#E69F00", Endothelial = "#D55E00", Immune = "#CC79A7", Microglia = "#9E4EA0",
         Neuron = "#0072B2", OPC = "#56B4E9", Oligodendrocyte = "#009E73", Pericyte = "#F0E442",
         Progenitor = "#999999")
pal <- pal[types]
vd <- if (ref_ds %in% points$dataset) ref_ds else ds_names[1]
pa <- points |>
  filter(dataset == vd, kind == "simulated") |>
  ggplot(aes(true, est, colour = cell_type)) +
  geom_abline(slope = 1, intercept = 0, colour = "grey60", linetype = 2) +
  geom_point(size = 0.6, alpha = 0.5) +
  facet_wrap(~ cell_type, scales = "free") +
  scale_colour_manual(values = pal, guide = "none") +
  labs(x = "True cell fraction", y = "Estimated cell fraction",
       title = paste0("A  Simulated mixtures of a held-out PBS sample (", vd, " genes)")) +
  theme_bw(base_size = 9)
bar_df <- props |>
  mutate(dataset = factor(dataset, levels = ds_names), cell_type = factor(cell_type, levels = types),
         role = factor(role, levels = c("control", "treated")))
bar_df <- bar_df |> arrange(dataset, role, sample) |>
  mutate(sample = factor(sample, levels = unique(sample)))
pb_ <- ggplot(bar_df, aes(sample, proportion, fill = cell_type)) +
  geom_col(width = 0.9, colour = "white", linewidth = 0.1) +
  facet_grid(~ dataset, scales = "free_x", space = "free_x") +
  scale_fill_manual(values = pal, name = NULL) +
  scale_y_continuous(labels = scales::percent, expand = c(0, 0)) +
  labs(x = NULL, y = "Estimated cell fraction", title = "B  Estimated composition (control samples left, treated right)") +
  theme_bw(base_size = 9) +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), panel.grid = element_blank(),
        legend.position = "bottom", legend.key.size = unit(0.3, "cm"))
tile <- tests |>
  mutate(dataset = factor(dataset, levels = ds_names), cell_type = factor(cell_type, levels = rev(types)),
         lab = ifelse(is.na(diff), "", paste0(sprintf("%+.1f", 100 * diff),
                                              ifelse(!is.na(padj) & padj < 0.05, "*",
                                                     ifelse(!is.na(p_value) & p_value < 0.05, "+", "")))))
pc <- ggplot(tile, aes(dataset, cell_type, fill = 100 * diff)) +
  geom_tile(colour = "white") +
  geom_text(aes(label = lab), size = 2.6) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0, na.value = "grey90",
                       name = "Treated -\ncontrol (pp)") +
  labs(x = NULL, y = NULL, title = "C  Treated minus control (percentage points); * BH < 0.05, + p < 0.05") +
  theme_bw(base_size = 9) +
  theme(panel.grid = element_blank(), axis.text.x = element_text(angle = 30, hjust = 1))
fig <- pa | (pb_ / pc)
ggsave(out$plot, fig, width = 15, height = 9, dpi = 200)
# </figure>

message("Done in ", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " min")
