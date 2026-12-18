################################################################
# Hippocampal proteome after ACT chemotherapy (doxorubicin + cyclophosphamide + paclitaxel)
# McElroy et al. (2020) Int. J. Mol. Sci. -- supplementary file ijms-730741 (Table S1, raw iBAQ)
# Contrast: ACT vs Sham (n = 4 per group). Positive logFC = higher in ACT.
# Input: data/processed.csv (built by scripts/prepare.sh). Parameters: config/config.yaml.
# Usage: `Rscript scripts/<this>.R [config/config.yaml]` (or via `snakemake`). Paths are relative
# to the project root (proteomics/); for interactive use, set the working directory there.
################################################################

######################## Packages ########################
suppressPackageStartupMessages({
  library(limma)
  library(tidyr)
  library(ggplot2)
  library(ggrepel)
  library(pheatmap)
  library(EnhancedVolcano)
  library(fgsea)
  library(AnnotationDbi)
  library(GO.db)
  library(org.Mm.eg.db)
  library(dplyr)                  # last, so that select() and filter() are the dplyr ones
  library(yaml)
})

######################## Adjusts ########################
# Move to the project root when run with Rscript (no-op in interactive sessions)
script_arg <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
if (length(script_arg) == 1) setwd(file.path(dirname(normalizePath(script_arg)), ".."))

# Parameters: first command-line argument, default config/config.yaml
args <- commandArgs(trailingOnly = TRUE)
cfg <- read_yaml(if (length(args) >= 1) args[1] else "config/config.yaml")
results_dir <- cfg$results_dir
plots_dir   <- cfg$plots_dir
pre <- cfg$preprocessing
enr <- cfg$enrichment

group_colors  <- unlist(cfg$groups$colors)                                   # Sham blue, ACT red (as in bulk-rna-seq)
status_colors <- c(Up = "#CC0000", Down = "#3399FF", NS = "gray60")

dir.create(results_dir, showWarnings = FALSE)   # tables
dir.create(plots_dir, showWarnings = FALSE)     # figures

# Written only when at least two proteins are called. Remove the one of an earlier run first, so the
# report can never present an old figure as new.
unlink(Sys.glob(file.path(plots_dir, "heatmap_DE.p??")))

# Save a table as CSV
save <- function(table, name) write.csv(table, file.path(results_dir, paste0(name, ".csv")), row.names = FALSE)

# Save a ggplot to the plots folder as PDF (for print) and PNG (embedded in the HTML report)
save_plot <- function(plot, file_name, width = 7, height = 6) {
  ggsave(file.path(plots_dir, file_name), plot, width = width, height = height)
  ggsave(file.path(plots_dir, sub("\\.pdf$", ".png", file_name)), plot,
         width = width, height = height, dpi = 150)
}

# Same for base-graphics plots: `code` is evaluated once per device
save_base <- function(file_name, width, height, code) {
  code <- substitute(code); env <- parent.frame()
  pdf(file.path(plots_dir, file_name), width = width, height = height)
  eval(code, env); invisible(dev.off())
  png(file.path(plots_dir, sub("\\.pdf$", ".png", file_name)),
      width = width, height = height, units = "in", res = 150)
  eval(code, env); invisible(dev.off())
}

fdr_cutoff <- cfg$de$fdr_cutoff
fc_cutoff  <- cfg$de$logfc_cutoff    # |log2FC|
p_listed   <- 0.01                   # only to compare observed and expected counts; never used to call proteins

# Groups of the contrast (treatment - reference); sample names are "<group>_<replicate>"
ref <- cfg$groups$reference
trt <- cfg$groups$treatment

######################## Import Data ########################
raw <- read.csv(cfg$data$processed, check.names = FALSE)

sample_cols <- grep(paste0("^(", ref, "|", trt, ")_[0-9]+$"), colnames(raw), value = TRUE)
stopifnot(all(c(ref, trt) %in% sub("_.*", "", sample_cols)), !anyDuplicated(raw$Protein))

intensity <- as.matrix(raw[, sample_cols])
rownames(intensity) <- raw$Protein

# Sample metadata. The replicate pair is the batch: pairs 1-2 and 3-4 were acquired in different
# weeks (raw-file dates in PXD017271) and differ strongly in depth.
metadata <- data.frame(
  sample = sample_cols,
  group  = factor(sub("_.*", "", sample_cols), levels = c(ref, trt)),
  batch  = factor(ifelse(as.integer(sub(".*_", "", sample_cols)) <= 2, "B1", "B2")),
  row.names = sample_cols
)

## Gene mapping: UniProt accession first, then current symbol, then alias (only if it is unique)
map_ids <- function(keys, type) {
  keys <- unique(keys[!is.na(keys) & keys != ""])
  m <- suppressWarnings(suppressMessages(tryCatch(
    AnnotationDbi::select(org.Mm.eg.db, keys = keys, columns = "ENTREZID", keytype = type),
    error = function(e) data.frame(key = character(), ENTREZID = character()))))
  m <- unique(setNames(m[, 1:2], c("key", "ENTREZID")))
  m <- m[!is.na(m$ENTREZID), ]
  m[!m$key %in% m$key[duplicated(m$key)], ]               # ambiguous keys are not used
}
accession <- sub("[-;].*", "", raw$Protein)               # first accession, without isoform suffix
gene_name <- sub(";.*", "", raw[["Gene names"]])
by_key <- function(keys, type) { m <- map_ids(keys, type); m$ENTREZID[match(keys, m$key)] }
entrez <- coalesce(by_key(accession, "UNIPROT"), by_key(gene_name, "SYMBOL"), by_key(gene_name, "ALIAS"))

mass <- suppressWarnings(as.numeric(raw[["Mol. weight [kDa]"]]))
mass[mass == 0] <- NA                                     # entries deleted from UniProt
annotation <- data.frame(
  Protein = raw$Protein, SYMBOL = gene_name, protein_name = raw[["Protein names"]],
  label = ifelse(is.na(gene_name) | gene_name == "", raw$Protein, gene_name), ENTREZID = entrez, mass_kDa = mass)

######################## Pre-processing ########################
## Missing values: iBAQ 0 = not quantified
intensity[intensity == 0] <- NA
log_int <- log2(intensity)
missing_per_sample <- colSums(is.na(log_int))
print(missing_per_sample)

## Filter: enough observed values over all samples. Only observed values enter the main model.
log_filt <- log_int[rowSums(!is.na(log_int)) >= pre$min_valid_total, ]
complete <- rowSums(is.na(log_filt)) == 0
ann <- annotation[match(rownames(log_filt), annotation$Protein), ]
cat("Proteins tested:", nrow(log_filt), "of", nrow(log_int), "; complete:", sum(complete), "\n")

## Normalization: median centering on the proteins quantified in every sample. The median of all detected
## proteins would depend on depth: a shallow sample misses the weak proteins, so its median is higher.
centre <- function(m, offset) sweep(m, 2, offset - median(offset))
log_norm <- centre(log_filt, apply(log_filt[complete, ], 2, median))

# <figure name="density_preprocessing">
## Densities before and after normalization
long <- function(m, stage) data.frame(m, check.names = FALSE) %>%
  pivot_longer(everything(), names_to = "sample", values_to = "log2_iBAQ") %>% mutate(stage = stage)
dens <- bind_rows(long(log_filt, "1 filtered"), long(log_norm, "2 normalized")) %>%
  filter(!is.na(log2_iBAQ)) %>% left_join(metadata, by = "sample")
save_plot(ggplot(dens, aes(log2_iBAQ, group = sample, colour = group, linetype = batch)) +
            geom_density() + facet_wrap(~stage, ncol = 1) + scale_colour_manual(values = group_colors) +
            labs(x = "log2 iBAQ") + theme_bw(), "density_preprocessing.pdf")
# </figure>

# <figure name="pca">
## PCA of the proteins quantified in all samples, batch removed (visualization only; the model uses log_norm).
## `design` protects the group effect from being removed together with the batch.
log_bc <- removeBatchEffect(log_norm, batch = metadata$batch, design = model.matrix(~ group, data = metadata))
pca <- prcomp(t(log_bc[complete, ]), scale. = FALSE)
var_expl <- round(100 * pca$sdev^2 / sum(pca$sdev^2), 1)
pca_df <- cbind(metadata, pca$x[, 1:3])
save_plot(ggplot(pca_df, aes(PC1, PC2, colour = group, shape = batch, label = sample)) +
            geom_point(size = 4) + geom_text_repel(show.legend = FALSE) +
            scale_colour_manual(values = group_colors) +
            labs(x = paste0("PC1 (", var_expl[1], "%)"), y = paste0("PC2 (", var_expl[2], "%)"),
                 title = "PCA, batch-corrected (removeBatchEffect)") + theme_bw(), "pca.pdf")
# </figure>
r2 <- function(y, x) round(100 * summary(lm(y ~ x))$r.squared, 1)
pca_group_r2 <- sapply(1:3, function(i) r2(pca$x[, i], metadata$group))
pca_raw <- prcomp(t(log_norm[complete, ]), scale. = FALSE)               # before correction: numbers only
pc1_raw_var <- round(100 * pca_raw$sdev[1]^2 / sum(pca_raw$sdev^2), 1)

######################## Differential abundance ########################
# One model for everything: ~ group + batch, group coefficient = treatment - reference. limma skips missing
# values protein by protein; with this design the coefficient needs no approximation.
fit_group <- function(m, group = metadata$group, weights = NULL) {
  d <- model.matrix(~ group + batch, data = data.frame(group = group, batch = metadata$batch))
  eBayes(if (is.null(weights)) lmFit(m, d) else lmFit(m, d, weights = weights), trend = TRUE)
}
group_table <- function(f) data.frame(Protein = rownames(f$coefficients), logFC = f$coefficients[, 2],
                                      AveExpr = f$Amean, t = f$t[, 2], P.Value = f$p.value[, 2],
                                      adj.P.Val = p.adjust(f$p.value[, 2], "BH"),
                                      se = f$stdev.unscaled[, 2] * sqrt(f$s2.post), df = f$df.total)
n_called <- function(r) sum(r$adj.P.Val < fdr_cutoff & abs(r$logFC) > fc_cutoff, na.rm = TRUE)

fit <- fit_group(log_norm)
res <- group_table(fit)
stopifnot(!anyNA(res$logFC))

## Sensitivity: multiple imputation. Left-censored (MinProb-like) draws from N(mean - shift SD, width SD) per
## sample; the fits are pooled with Rubin's rules, so the uncertainty of the imputation enters the P value.
impute_minprob <- function(m) {
  for (j in seq_len(ncol(m))) {
    miss <- is.na(m[, j]); mu <- mean(m[, j], na.rm = TRUE); s <- sd(m[, j], na.rm = TRUE)
    m[miss, j] <- rnorm(sum(miss), mu - pre$impute_shift * s, pre$impute_width * s)
  }
  m
}
set.seed(cfg$seed)
imp <- lapply(seq_len(pre$n_imputations), function(i) group_table(fit_group(impute_minprob(log_norm))))
pool_rubin <- function(fits) {
  M <- length(fits); est <- sapply(fits, `[[`, "logFC"); within <- rowMeans(sapply(fits, function(x) x$se^2))
  extra <- (1 + 1 / M) * apply(est, 1, var); total <- within + extra; lambda <- extra / total
  d0 <- fits[[1]]$df; d_obs <- (d0 + 1) / (d0 + 3) * d0 * (1 - lambda)
  df <- 1 / (pmax(lambda, 1e-12)^2 / (M - 1) + 1 / d_obs)
  p <- 2 * pt(-abs(rowMeans(est)) / sqrt(total), df)
  data.frame(Protein = fits[[1]]$Protein, logFC = rowMeans(est), P.Value = p, adj.P.Val = p.adjust(p, "BH"))
}
mi <- pool_rubin(imp)

## Protein mass: per-sample trend of the deviation from the protein mean, fitted on complete proteins
log_mass <- log10(ann$mass_kDa); has_mass <- !is.na(log_mass)
mass_trend <- function(m, at) {
  dev <- m - rowMeans(m, na.rm = TRUE); use <- complete & has_mass
  sapply(colnames(m), function(s) predict(
    loess(y ~ x, data.frame(y = dev[use, s], x = log_mass[use]), span = 0.5, control = loess.control(surface = "direct")),
    data.frame(x = at)))
}
log_mass_adj <- log_norm
log_mass_adj[has_mass, ] <- log_norm[has_mass, ] - mass_trend(log_norm, log_mass[has_mass])
res_mass <- group_table(fit_group(log_mass_adj))

## Other specifications of the same model, to see whether the conclusion depends on the choices
pair_offset <- rowMeans(outer(seq_along(sample_cols), seq_along(sample_cols), Vectorize(function(i, j)
  median(log_filt[, i] - log_filt[, j], na.rm = TRUE))))
w_batch <- arrayWeights(log_norm[complete, ], model.matrix(~ group + batch, data = metadata), var.group = metadata$batch)
specs <- list(
  "Main model" = res,
  "Reference: median of pairwise ratios" = group_table(fit_group(centre(log_filt, pair_offset))),
  "Quantile normalization" = group_table(fit_group(normalizeBetweenArrays(log_filt, "quantile"))),
  "Only proteins quantified in all samples" = group_table(fit_group(log_norm[complete, ])),
  "Multiple imputation, pooled" = mi,
  "One weight per batch" = group_table(fit_group(log_norm, weights = w_batch)),
  "Protein-mass trend removed" = res_mass)
sensitivity <- bind_rows(lapply(names(specs), function(n) { r <- specs[[n]]; i <- which.min(r$P.Value)
  data.frame(specification = n, proteins = nrow(r), P_below_0.01 = sum(r$P.Value < p_listed),
             expected_by_chance = round(p_listed * nrow(r)), min_FDR = min(r$adj.P.Val),
             top_protein = ann$label[match(r$Protein[i], ann$Protein)], DE_proteins = n_called(r),
             r_logFC_with_main = cor(r$logFC, res$logFC[match(r$Protein, res$Protein)])) }))
save(sensitivity, "sensitivity_models")
print(sensitivity)

## Result table. A protein is called only by FDR and fold change; there is no fallback to unadjusted P.
tt <- res %>% dplyr::select(-se, -df) %>% left_join(ann, by = "Protein") %>%
  mutate(status = case_when(adj.P.Val < fdr_cutoff & logFC > fc_cutoff ~ "Up",
                            adj.P.Val < fdr_cutoff & logFC < -fc_cutoff ~ "Down", TRUE ~ "NS"),
         "n_missing_{ref}" := rowSums(is.na(log_filt[Protein, metadata$group == ref])),
         "n_missing_{trt}" := rowSums(is.na(log_filt[Protein, metadata$group == trt])),
         MI_logFC = mi$logFC, MI_P.Value = mi$P.Value, MI_adj.P.Val = mi$adj.P.Val) %>%
  relocate(Protein, SYMBOL, label, protein_name, ENTREZID, mass_kDa) %>% arrange(P.Value)
save(tt, paste0(trt, "_vs_", ref, "_limma_all"))
save(filter(tt, status != "NS"), paste0(trt, "_vs_", ref, "_limma_DE"))
cat("Called proteins:", sum(tt$status != "NS"), "; minimum FDR:", min(tt$adj.P.Val), "\n")

## Detectable change: |log2FC| with 80% power, moderated t, median posterior SD of the complete proteins.
## alpha: the P cutoff that gives FDR 5% if 100 tested proteins truly change.
n_group <- sum(metadata$group == trt)
sd_med <- median(sqrt(fit$s2.post[complete])); alpha <- fdr_cutoff * 0.8 * 100 / nrow(res)
detectable <- function(n) { df <- 2 * n - 3 + median(fit$df.prior); q <- qt(1 - alpha / 2, df)
  uniroot(function(d) { nc <- d / (sd_med * sqrt(2 / n)); pt(q, df, nc, lower.tail = FALSE) + pt(-q, df, nc) - 0.8 }, c(0, 100))$root }
mde <- detectable(n_group)
n_for_1 <- { n <- n_group; while (detectable(n) > 1) n <- n + 1; n }

## Agreement and noise of the two batches (complete proteins)
batch_fc <- sapply(levels(metadata$batch), function(b) { i <- metadata$batch == b
  rowMeans(log_norm[complete, i & metadata$group == trt]) - rowMeans(log_norm[complete, i & metadata$group == ref]) })
resid2 <- residuals(fit, log_norm)[complete, ]^2
batch_var <- sapply(levels(metadata$batch), function(b) mean(resid2[, metadata$batch == b]))

######################## Gene sets ########################
# camera tests each set against the other proteins and takes the correlation between its proteins into account.
# It needs complete rows, so it uses the proteins quantified in all samples. Universe: these proteins only.
go_all <- suppressMessages(AnnotationDbi::select(org.Mm.eg.db, keys(org.Mm.eg.db, "GOALL"), "ENTREZID", "GOALL"))
go_all <- unique(go_all[, c("GOALL", "ENTREZID")])
sets <- list(GO = split(go_all$ENTREZID, go_all$GOALL))
set_names <- suppressMessages(AnnotationDbi::select(GO.db, names(sets$GO), "TERM", "GOID"))
set_names <- setNames(set_names$TERM, set_names$GOID)
if (isTRUE(enr$run_kegg)) {
  # Tables of the kegg_annotation rule (scripts/kegg_annotation.sh), which records their date: KEGG is a live resource.
  # Formats: "path:mmu00010<TAB>mmu:100042025" and "mmu00010<TAB>Glycolysis ... - Mus musculus (house mouse)".
  read_kegg <- function(file) read.delim(file.path(enr$kegg_cache, file), header = FALSE, colClasses = "character", quote = "")
  link <- read_kegg("mmu_link_pathway.tsv"); nm <- read_kegg("mmu_list_pathway.tsv")
  sets$KEGG <- split(sub("^mmu:", "", link[[2]]), sub("^path:", "", link[[1]]))
  set_names <- c(set_names, setNames(sub(" - Mus musculus.*$", "", nm[[2]]), sub("^path:", "", nm[[1]])))
}
Y <- log_norm[complete, ]; Y_mass <- log_mass_adj[complete, ]; gene <- ann$ENTREZID[complete]
index <- lapply(sets, function(s) { i <- ids2indices(s, gene, remove.empty = TRUE)
  i[lengths(i) >= enr$min_gs_size & lengths(i) <= enr$max_gs_size] })

run_camera <- function(m, group = metadata$group, collection) {
  d <- model.matrix(~ group + batch, data = data.frame(group = group, batch = metadata$batch))
  camera(m, index[[collection]], d, contrast = 2, inter.gene.cor = NA, trend.var = TRUE, sort = FALSE)
}
camera_table <- bind_rows(lapply(names(index), function(k) {
  a <- run_camera(Y, collection = k); b <- run_camera(Y_mass, collection = k); fc <- res$logFC[complete]
  data.frame(collection = k, ID = rownames(a), Description = unname(set_names[rownames(a)]), proteins = a$NGenes,
             direction = ifelse(a$Direction == "Up", paste("higher in", trt), paste("lower in", trt)),
             mean_log2FC = sapply(index[[k]], function(i) mean(fc[i])),
             median_mass_kDa = sapply(index[[k]], function(i) median(ann$mass_kDa[complete][i], na.rm = TRUE)),
             correlation = a$Correlation, P.Value = a$PValue, FDR = a$FDR,
             P.Value_mass_adjusted = b$PValue, FDR_mass_adjusted = b$FDR) })) %>% arrange(P.Value)
save(camera_table, "gene_sets_camera")

## Score of the follow-up sets in each animal: mean of the set minus mean of the other proteins
set_score <- function(m, i) colMeans(m[i, ]) - colMeans(m[-i, ])
follow <- unlist(enr$follow_up_sets); follow <- follow[follow %in% names(index$GO)]
score_test <- function(v) { s <- summary(lm(v ~ group + batch, data = metadata))
  ci <- confint(lm(v ~ group + batch, data = metadata))[2, ]; c(s$coefficients[2, c(1, 4)], ci) }
scores <- bind_rows(lapply(follow, function(id) { v <- set_score(Y_mass, index$GO[[id]])
  data.frame(ID = id, set = unname(set_names[id]), metadata, score = v, row.names = NULL) }))
follow_table <- bind_rows(lapply(follow, function(id) { i <- index$GO[[id]]; s <- score_test(set_score(Y_mass, i))
  cam <- camera_table[camera_table$ID == id, ]
  data.frame(ID = id, Description = unname(set_names[id]), proteins = length(i), difference_log2 = s[1], CI_low = s[3],
             CI_high = s[4], P_score = s[2], FDR_camera = cam$FDR, FDR_camera_mass_adjusted = cam$FDR_mass_adjusted,
             row.names = NULL) }))
save(follow_table, "follow_up_sets")

# <figure name="follow_up_sets">
p_follow <- ggplot(scores, aes(group, score, colour = group, shape = batch)) +
  geom_hline(yintercept = 0, colour = "grey80") + geom_point(size = 3, position = position_dodge(width = 0.4)) +
  facet_wrap(~set, nrow = 1, labeller = label_wrap_gen(20)) + scale_colour_manual(values = group_colors) +
  labs(x = NULL, y = "Set score (log2, vs other proteins)") + theme_bw()
save_plot(p_follow, "follow_up_sets.pdf", width = 9, height = 4)
# </figure>

######################## Permuted labels ########################
# What does the same analysis give when the labels carry no treatment? All ways to split the samples into two groups
# with half of each group size in every batch; the two names are interchangeable, so each split is counted once.
in_batch <- lapply(levels(metadata$batch), function(b) combn(which(metadata$batch == b), n_group / 2, simplify = FALSE))
splits <- unlist(lapply(in_batch[[1]], function(a) lapply(in_batch[[2]], function(b) sort(c(a, b)))), recursive = FALSE)
splits <- Filter(function(s) ncol(Y) %in% s, splits)
is_real <- sapply(splits, function(s) length(unique(metadata$group[s])) == 1)
stopifnot(sum(is_real) == 1)
splits <- c(splits[is_real], splits[!is_real])

# Preranked GSEA is included only to show why it is not used: it treats proteins as independent.
gsea_count <- function(r) {
  r <- r %>% mutate(ENTREZID = ann$ENTREZID[match(Protein, ann$Protein)]) %>% filter(!is.na(ENTREZID)) %>%
    arrange(desc(AveExpr)) %>% distinct(ENTREZID, .keep_all = TRUE)            # most abundant protein of a gene
  ranking <- sort(setNames(sign(r$logFC) * -log10(r$P.Value), r$ENTREZID), decreasing = TRUE)
  set.seed(cfg$seed)
  g <- suppressWarnings(fgseaMultilevel(sets$GO, ranking, minSize = enr$min_gs_size, maxSize = enr$max_gs_size, eps = 0,
                                        BPPARAM = BiocParallel::SerialParam()))
  sum(g$padj < enr$pvalue_cutoff, na.rm = TRUE)
}
mass_rho <- function(r) cor(r$logFC, ann$mass_kDa[match(r$Protein, ann$Protein)], method = "spearman", use = "complete.obs")
permuted <- bind_rows(lapply(seq_along(splits), function(i) {
  g <- factor(ifelse(seq_len(ncol(Y)) %in% splits[[i]], "b", "a")); r <- group_table(fit_group(log_norm, g))
  data.frame(split = i, labels = if (i == 1) "real" else "permuted", P_below_0.01 = sum(r$P.Value < p_listed),
             min_FDR = min(r$adj.P.Val), DE_proteins = n_called(r), rho_mass = mass_rho(r),
             GSEA_GO_terms = gsea_count(r),
             camera_GO_sets = sum(run_camera(Y, g, "GO")$FDR < enr$pvalue_cutoff)) }))
save(permuted, "permuted_labels")
print(permuted)

# <figure name="permuted_labels">
perm_long <- permuted %>%
  transmute(labels, `Proteins with P < 0.01` = P_below_0.01, `GO terms, preranked GSEA` = GSEA_GO_terms,
            `GO sets, camera` = camera_GO_sets) %>%
  pivot_longer(-labels, names_to = "what", values_to = "n") %>% mutate(what = factor(what, unique(what)))
set.seed(cfg$seed)
p_perm <- ggplot(perm_long, aes(n, 0, colour = labels, size = labels)) +
  geom_point(data = filter(perm_long, labels == "permuted"), alpha = 0.6,
             position = position_jitter(height = 0.25, width = 0)) +
  geom_point(data = filter(perm_long, labels == "real"), shape = 18) +
  facet_wrap(~what, scales = "free_x", ncol = 1) + scale_colour_manual(values = c(permuted = "grey50", real = "#CC0000")) +
  scale_size_manual(values = c(permuted = 2.5, real = 5)) + expand_limits(x = c(0, 10)) +
  scale_y_continuous(NULL, breaks = NULL, limits = c(-0.5, 0.5)) + labs(x = "Number found") + theme_bw()
save_plot(p_perm, "permuted_labels.pdf", width = 7, height = 5)
# </figure>

######################## Visualization ########################
# <figure name="volcano">
# Volcano plot: Up = red, Down = blue, NS = gray (same scheme as bulk-rna-seq). Labels: smallest P.
keyvals <- unname(status_colors[tt$status]); names(keyvals) <- tt$status
p_volc <- EnhancedVolcano(tt, lab = tt$label, selectLab = head(tt$label, cfg$de$n_labels), x = "logFC", y = "P.Value",
                          xlab = bquote(~Log[2] ~ "fold change"), ylab = bquote(~-Log[10] ~ "P (unadjusted)"),
                          title = paste(trt, "vs", ref),
                          subtitle = paste0(sum(tt$status != "NS"), " proteins with FDR < ", fdr_cutoff, " and |log2FC| > ",
                                            fc_cutoff, "; smallest FDR ", signif(min(tt$adj.P.Val), 2)),
                          caption = paste("Proteins tested:", nrow(tt)), cutoffLineType = "blank",
                          ylim = c(0, max(-log10(tt$P.Value)) * 1.08), pointSize = 1.0, labSize = 3,
                          colCustom = keyvals, colAlpha = 0.5, legendLabSize = 8, legendIconSize = 3,
                          drawConnectors = TRUE, widthConnectors = 0.3, max.overlaps = Inf)
save_plot(p_volc, "volcano.pdf", width = 8, height = 7)
# </figure>

# <figure name="heatmap_DE">
## Heatmap of the called proteins (batch-corrected, row-scaled), only if there are at least two
called <- filter(tt, status != "NS")
if (nrow(called) >= 2) {
  hm <- log_bc[called$Protein, ]; rownames(hm) <- make.unique(called$label)
  save_base("heatmap_DE.pdf", width = 6, height = min(max(5, 0.15 * nrow(hm) + 2), 30), {
    print(pheatmap(hm, scale = "row", cluster_rows = nrow(hm) > 2 && !anyNA(hm), cluster_cols = FALSE, silent = TRUE,
                   show_rownames = nrow(hm) <= 180,
                   annotation_col = metadata[, c("group", "batch")], annotation_colors = list(group = group_colors),
                   main = paste0("FDR < ", fdr_cutoff, ", batch-corrected")))
  })
}
# </figure>

# <figure name="md_plot">
## MD plot (logFC vs mean log intensity)
save_base("md_plot.pdf", width = 6, height = 5, {
  plotMD(fit, coef = 2, status = tt$status[match(rownames(fit), tt$Protein)], main = paste(trt, "vs", ref),
         values = c("Up", "Down"), hl.col = status_colors[c("Up", "Down")], legend = FALSE,
         xlab = "Mean log2 iBAQ", ylab = "log2FC")
  abline(h = 0, col = "#CC0000", lty = 2)
})
# </figure>

# <figure name="pvalue_diagnostics">
## Raw P values against the flat expectation, and QQ plot of the moderated t
save_base("pvalue_diagnostics.pdf", width = 9, height = 4.5, {
  par(mfrow = c(1, 2))
  hist(tt$P.Value, breaks = seq(0, 1, 0.02), col = "grey", main = "Unadjusted P", xlab = "P")
  abline(h = nrow(tt) / 50, col = "#CC0000", lty = 2)
  qqt(fit$t[, 2], df = fit$df.total, main = "Moderated t vs theoretical"); abline(0, 1, col = "#CC0000")
})
# </figure>

# <figure name="sa_plot">
## Mean-variance trend
save_base("sa_plot.pdf", width = 6, height = 5,
          plotSA(fit, xlab = "Mean log2 iBAQ", main = "Square root of the residual SD vs mean intensity"))
# </figure>

# <figure name="mass_trend">
## Protein mass: fold change, and the trend of each sample
mass_at <- seq(quantile(log_mass[complete], 0.01, na.rm = TRUE), quantile(log_mass[complete], 0.99, na.rm = TRUE), length.out = 60)
curves <- data.frame(x = 10^mass_at, mass_trend(log_norm, mass_at), check.names = FALSE) %>%
  pivot_longer(-x, names_to = "sample", values_to = "y") %>% left_join(metadata, by = "sample") %>%
  mutate(panel = "B. Trend of each sample (deviation from the protein mean)")
points <- filter(tt, !is.na(mass_kDa)) %>% transmute(x = mass_kDa, y = logFC, panel = paste0("A. log2FC, ", trt, " vs ", ref))
p_mass <- ggplot(mapping = aes(x, y)) + geom_hline(yintercept = 0, colour = "grey60") +
  geom_point(data = points, size = 0.4, alpha = 0.25) +
  geom_smooth(data = points, method = "loess", formula = y ~ x, se = FALSE, colour = "black") +
  geom_line(data = curves, aes(group = sample, colour = group, linetype = batch), linewidth = 0.8) +
  facet_wrap(~panel, scales = "free_y") + scale_x_log10() + scale_colour_manual(values = group_colors) +
  labs(x = "Protein mass (kDa, log scale)", y = "log2") + theme_bw() + theme(legend.position = "bottom")
save_plot(p_mass, "mass_trend.pdf", width = 10, height = 5)
# </figure>

# <figure name="sensitivity_imputation">
## Fold change with observed values only and with multiple imputation (proteins with missing values)
with_missing <- filter(tt, .data[[paste0("n_missing_", ref)]] + .data[[paste0("n_missing_", trt)]] > 0)
save_plot(ggplot(with_missing, aes(logFC, MI_logFC)) + geom_abline(colour = "grey60") + geom_point(alpha = 0.4, size = 1) +
            labs(x = "log2FC, observed values (main model)", y = "log2FC, multiple imputation") + theme_bw(),
          "sensitivity_imputation.pdf", width = 6, height = 5)
# </figure>

######################## Run summary ########################
# Key numbers of this run, read by the HTML report (scripts/report.py)
within <- function(a, b) cor(log_norm[complete, a] - log_norm[complete, b], ann$mass_kDa[complete], method = "spearman", use = "complete.obs")
pairs_in_group <- apply(combn(sample_cols, 2), 2, function(p) if (metadata[p[1], "group"] == metadata[p[2], "group"] &&
                          metadata[p[1], "batch"] == metadata[p[2], "batch"]) setNames(within(p[1], p[2]), paste(p, collapse = " vs ")))
pairs_in_group <- unlist(pairs_in_group)
run_summary <- c(
  proteins_input = nrow(log_int), proteins_tested = nrow(tt), proteins_complete = sum(complete),
  missing_per_sample = paste(names(missing_per_sample), missing_per_sample, sep = "=", collapse = "; "),
  pca_var_explained = paste0("PC", 1:4, "=", var_expl[1:4], "%", collapse = "; "),
  pca_group_r2 = paste0("PC", 1:3, "=", pca_group_r2, "%", collapse = "; "),
  pc1_uncorrected_var = pc1_raw_var, pc1_uncorrected_r2_batch = r2(pca_raw$x[, 1], metadata$batch),
  pc1_uncorrected_r2_group = r2(pca_raw$x[, 1], metadata$group),
  residual_var_B1 = batch_var[["B1"]], residual_var_B2 = batch_var[["B2"]], r_logFC_batches = cor(batch_fc)[1, 2],
  detectable_log2FC = mde, n_per_group_for_log2FC_1 = n_for_1,
  rho_mass = mass_rho(tt), rho_mass_within_groups = paste0(names(pairs_in_group), "=", round(pairs_in_group, 2), collapse = "; "),
  r_MI_with_missing = cor(with_missing$logFC, with_missing$MI_logFC), n_with_missing = nrow(with_missing),
  proteins_with_gene = sum(!is.na(ann$ENTREZID)), n_sets_GO = length(index$GO),
  n_sets_KEGG = if (is.null(index$KEGG)) NA else length(index$KEGG))
save(data.frame(key = names(run_summary), value = unname(run_summary)), "run_summary")
dir.create(cfg$reports_dir, showWarnings = FALSE)
session <- gsub(path.expand("~"), "~", capture.output(sessionInfo()), fixed = TRUE)   # no personal paths
writeLines(session, file.path(cfg$reports_dir, "sessionInfo.txt"))
print(run_summary)
