# ============================================================
# Pre-specified gene signatures, scored in every dataset and combined across datasets
# (audit section 7). A small set of a-priori signatures relevant to chemotherapy-induced cognitive
# impairment (senescence, microglia, astrocytes, oligodendrocytes, neurogenesis, interferon) plus two
# technical controls (ribosomal proteins, OXPHOS) is tested instead of thousands of genes, so the number of
# tests is tiny and the analysis does not depend on the gene-level DEG thresholds.
#
# Per dataset:
#   * expression = log2(normalized counts + 1) (DESeq2 projects) or the project's log2 table (limma projects);
#   * genes are matched to the signature through the mouse symbol of the cross-dataset map
#     (results/gene_map.csv, column key_symbol; rat genes through their 1:1 ortholog);
#   * a signature is scored only when >= `min_genes` of its genes are present;
#   * score of a sample = mean over the signature genes of the within-dataset z-score of the log expression;
#   * effect = Hedges g of the score, treated vs reference, from lm(score ~ covariates + group):
#     g = J * beta / sigma, J = 1 - 3 / (4 df - 1); var(g) = (se(beta)/sigma)^2 J^2 + g^2 / (2 df);
#     the p-value is the t-test of beta (the same test as the DE projects use for the group term).
# Across datasets: random-effects meta-analysis of g (metafor::rma, REML, Knapp-Hartung test); BH over the
# biological signatures (the technical controls are reported but not part of the BH family).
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
  library(metafor)
})

cfg <- snakemake@config
min_genes <- 5
sig_tbl <- read_tsv(snakemake@input$signatures, show_col_types = FALSE)
gene_map <- read_csv(snakemake@input$gene_map, show_col_types = FALSE)
sig_list <- split(sig_tbl$gene, sig_tbl$signature)
sig_order <- unique(sig_tbl$signature)
is_control <- function(s) grepl("_control$", s)

# ---------- scores and per-dataset effects ----------
scores_all <- list()
effects_all <- list()
for (ds in names(cfg$datasets)) {
  d <- cfg$datasets[[ds]]
  proj <- d$project
  # Contrast and covariates from the project's de_summary.tsv ("TRT vs REF", "~batch + group"), so this step
  # needs no YAML parser and always uses the model the project fitted.
  sm <- read_tsv(file.path(proj, "results", "de_summary.tsv"), show_col_types = FALSE)
  lv <- strsplit(sm$contrast[1], " vs ", fixed = TRUE)[[1]]
  trt <- lv[1]; ref <- lv[2]
  covs <- setdiff(trimws(strsplit(sub("^~", "", sm$design[1]), "+", fixed = TRUE)[[1]]), "group")
  limma <- startsWith(d$method, "limma")
  f <- file.path(proj, "results", if (limma) "log2_normalized_counts.csv" else "normalized_counts.csv")
  expr <- read_csv(f, show_col_types = FALSE)
  cd <- read_csv(file.path(proj, "data", "colData.csv"), show_col_types = FALSE)
  cd <- cd[cd$sample_id %in% colnames(expr) & cd$group %in% c(ref, trt), , drop = FALSE]
  m <- as.matrix(expr[, cd$sample_id])
  if (!limma) m <- log2(m + 1)
  rownames(m) <- expr$gene_id
  gm <- gene_map %>% filter(dataset == ds, !is.na(key_symbol), gene_id %in% rownames(m))
  gm <- gm[!duplicated(gm$key_symbol) & !duplicated(gm$gene_id), ]
  m <- m[gm$gene_id, , drop = FALSE]
  rownames(m) <- gm$key_symbol
  m <- m[apply(m, 1, sd) > 0, , drop = FALSE]
  z <- t(scale(t(m)))   # within-dataset z-score per gene across samples

  cd$group <- factor(cd$group, levels = c(ref, trt))
  covs <- covs[covs %in% colnames(cd)]
  for (cv in covs) cd[[cv]] <- factor(cd[[cv]])
  covs <- covs[vapply(covs, function(cv) nlevels(droplevels(cd[[cv]])) > 1, logical(1))]
  fml <- as.formula(paste("score ~", paste(c(covs, "group"), collapse = " + ")))
  cat(sprintf("%s: %d samples (%s), %d genes, model %s\n", ds, nrow(cd),
              paste(table(cd$group), collapse = " / "), nrow(m), deparse(fml)))

  for (s in sig_order) {
    g <- intersect(sig_list[[s]], rownames(z))
    if (length(g) < min_genes) {
      cat(sprintf("  %s: %d genes present (< %d), not scored\n", s, length(g), min_genes))
      next
    }
    cd$score <- colMeans(z[g, , drop = FALSE])
    scores_all[[length(scores_all) + 1]] <- tibble(
      dataset = ds, sample = cd$sample_id, group = as.character(cd$group), signature = s,
      score = cd$score, genes_used = length(g))
    fit <- lm(fml, data = cd)
    co <- summary(fit)$coefficients
    row <- paste0("group", trt)
    dfr <- fit$df.residual
    sigma <- summary(fit)$sigma
    J <- 1 - 3 / (4 * dfr - 1)
    gval <- J * co[row, "Estimate"] / sigma
    se <- sqrt((co[row, "Std. Error"] / sigma)^2 * J^2 + gval^2 / (2 * dfr))
    effects_all[[length(effects_all) + 1]] <- tibble(
      dataset = ds, signature = s, genes_used = length(g), effect = gval, se = se,
      p = co[row, "Pr(>|t|)"])
  }
}
scores <- bind_rows(scores_all)
effects <- bind_rows(effects_all)
write_tsv(scores, snakemake@output$scores)
write_tsv(effects, snakemake@output$effects)

# ---------- random-effects meta-analysis per signature ----------
meta <- bind_rows(lapply(sig_order, function(s) {
  e <- effects %>% filter(signature == s)
  k <- nrow(e)
  out <- tibble(signature = s, class = if (is_control(s)) "technical control" else "biological",
                k = k, n_genes = length(sig_list[[s]]), g = NA_real_, ci_lb = NA_real_, ci_ub = NA_real_,
                se = NA_real_, p_knha = NA_real_, tau2 = NA_real_, I2 = NA_real_,
                tau2_method = NA_character_, n_same_sign = NA_integer_)
  if (k < 2) return(out)
  fit <- NULL
  meth <- "REML"
  fit <- tryCatch(rma(yi = e$effect, sei = e$se, method = "REML", test = "knha"), error = function(x) NULL)
  if (is.null(fit)) {
    meth <- "DL"
    fit <- rma(yi = e$effect, sei = e$se, method = "DL", test = "knha")
  }
  out$g <- as.numeric(fit$beta); out$ci_lb <- fit$ci.lb; out$ci_ub <- fit$ci.ub
  out$se <- fit$se; out$p_knha <- fit$pval; out$tau2 <- fit$tau2; out$I2 <- fit$I2
  out$tau2_method <- meth
  out$n_same_sign <- sum(sign(e$effect) == sign(out$g))
  out
}))
bio <- meta$class == "biological" & !is.na(meta$p_knha)
meta$padj <- NA_real_
meta$padj[bio] <- p.adjust(meta$p_knha[bio], "BH")
write_tsv(meta, snakemake@output$meta)

# ---------- figure ----------
# <figure name="signatures">
ds_names <- names(cfg$datasets)
ds_col <- setNames(c("#1b9e77", "#d95f02", "#7570b3", "#e7298a", "#66a61e", "#e6ab02")[seq_along(ds_names)], ds_names)
sigs <- c(sig_order[!is_control(sig_order)], sig_order[is_control(sig_order)])
n_bio <- sum(!is_control(sigs))
n_ds <- length(ds_names)
step <- 1                      # spacing of rows within a signature group
gap <- 1.2                     # blank space between signature groups
ypos <- list(); y <- 0
for (i in seq_along(sigs)) {
  if (i == n_bio + 1) y <- y - gap * 1.5
  ypos[[sigs[i]]] <- y - (0:n_ds) * step * 0.28   # offset 0 = pooled, 1..n = datasets
  y <- y - (n_ds + 1) * step * 0.28 - gap * 0.35
}
ytop <- 1.6   # room for the legend
ybot <- min(unlist(ypos)) - 0.5
xr <- range(c(effects$effect - 1.96 * effects$se, effects$effect + 1.96 * effects$se,
              meta$ci_lb, meta$ci_ub), na.rm = TRUE)
xr <- c(min(xr, -0.5), max(xr, 0.5))
png(snakemake@output$plot, width = 2400, height = 2600, res = 220)
layout(matrix(1:2, 1), widths = c(3.2, 1.35))
par(mar = c(4.5, 15, 3, 0.5))
plot(NA, xlim = xr, ylim = c(ybot, ytop), yaxt = "n", xlab = "Hedges g of the signature score (treated - control)",
     ylab = "", main = "Pre-specified signatures", bty = "n")
grid(ny = NA); abline(v = 0, lty = 2, col = "grey40")
ctl_first <- ypos[[sigs[n_bio + 1]]][1]
if (n_bio < length(sigs)) {
  rect(xr[1] - 1, ybot - 1, xr[2] + 1, ctl_first + 0.35, col = adjustcolor("grey85", 0.5), border = NA)
  text(xr[2], ctl_first + 0.15, "technical controls", adj = c(1, 0), cex = 0.8, font = 3, col = "grey30")
}
for (s in sigs) {
  yy <- ypos[[s]]
  e <- effects %>% filter(signature == s)
  for (j in seq_len(nrow(e))) {
    yj <- yy[1 + match(e$dataset[j], ds_names)]
    segments(e$effect[j] - 1.96 * e$se[j], yj, e$effect[j] + 1.96 * e$se[j], yj, col = ds_col[e$dataset[j]], lwd = 2)
    points(e$effect[j], yj, pch = 19, col = ds_col[e$dataset[j]], cex = 1.1)
  }
  mm <- meta[meta$signature == s, ]
  if (!is.na(mm$g)) {
    segments(mm$ci_lb, yy[1], mm$ci_ub, yy[1], lwd = 3)
    points(mm$g, yy[1], pch = 18, cex = 2.2)
  }
  lab <- gsub("_", " ", sub("_control$", "", s))
  mtext(sprintf("%s (%d)", lab, ifelse(nrow(e) > 0, max(e$genes_used), 0)), side = 2, at = mean(yy), las = 1, line = 0.5, cex = 0.85)
}
axis(1)
legend("top", ncol = 2, legend = c(ds_names, "pooled (95% CI, Knapp-Hartung)"), col = c(ds_col, "black"),
       pch = c(rep(19, n_ds), 18), lwd = 2, bty = "n", cex = 0.8)
# right panel: pooled statistics
par(mar = c(4.5, 0.5, 3, 0.5))
plot(NA, xlim = c(0, 1), ylim = c(ybot, ytop), axes = FALSE, xlab = "", ylab = "", main = "pooled")
for (s in sigs) {
  mm <- meta[meta$signature == s, ]
  txt <- if (is.na(mm$g)) "k < 2" else sprintf("g=%.2f p=%s%s\nI2=%.0f%% %d/%d same sign", mm$g,
    formatC(mm$p_knha, format = "g", digits = 2), ifelse(is.na(mm$padj), "", sprintf(" q=%s", formatC(mm$padj, format = "g", digits = 2))),
    mm$I2, mm$n_same_sign, mm$k)
  text(0, mean(ypos[[s]]), txt, adj = 0, cex = 0.7)
}
dev.off()
# </figure>

cat("\nPer-dataset effects:\n"); print(as.data.frame(effects), digits = 3)
cat("\nMeta-analysis:\n"); print(as.data.frame(meta), digits = 3)
