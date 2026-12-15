# ============================================================
# Random-effects meta-analysis per gene (meta_analysis/results/meta_random_effects.csv).
# For every gene (key from results/gene_map.csv) tested in at least `meta.min_datasets` datasets, the
# log2FoldChange of each dataset is combined with its standard error by metafor::rma:
#   - limma datasets: the SE is rescaled to |log2FC| / qnorm(1 - p/2) (`meta.limma_se_from_t`), the SE for
#     which a normal z reproduces the moderated-t p-value (DESeq2 datasets keep their lfcSE);
#   - tau² by REML (DL when REML does not converge); z test (pvalue, padj) and Knapp-Hartung test
#     (pvalue_knha, padj_knha). The primary test is `meta.test` (knha);
#   - replication: n_replicating = datasets with their own p < `meta.replication.p` and the sign of the
#     pooled effect; replicated = n_replicating >= `meta.replication.min_studies`; max_weight = largest
#     random-effects weight share of one dataset;
#   - heterogeneity: Cochran's Q (and p), I², tau²; leave-one-out p / sign flip per gene.
# meta_deg (primary) = primary padj < meta.padj & |estimate| > meta.lfc & replicated; meta_deg_z is the z-test
# rule without the replication condition. DEG status in each project is added for comparison.
# Permutation null (output `permutation`): in each dataset the (log2FC, SE, p) triplets are shuffled among
# genes within SE-quantile strata, all genes are refitted with a vectorised estimator and meta DEGs are
# counted with the primary and the z rule (perm = 0 is the observed data with the same estimator).
# Leave-one-dataset-out (output `lodo`): the same vectorised analysis with each dataset removed.
# ============================================================
if (!exists("snakemake")) {
  stop("Run this script through Snakemake (`snakemake --use-conda --cores 1`).")
}

log_con <- file(snakemake@log[[1]], open = "wt")
sink(log_con)
sink(log_con, type = "message")
options(warn = 1)  # print warnings to the log as they happen

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tidyr)
  library(metafor)
})

cfg <- snakemake@config
mcfg <- cfg$meta
datasets <- names(cfg$datasets)

gene_map <- read_csv(snakemake@input$gene_map, show_col_types = FALSE,
                     col_types = cols(.default = col_character()))
degs <- read_csv(snakemake@input$degs, show_col_types = FALSE,
                 col_types = cols(.default = col_character()))

# One row per dataset and key: log2FC, SE and p of the project's own table.
use_t <- isTRUE(mcfg$limma_se_from_t)
se_changed <- list()
effects <- bind_rows(lapply(datasets, function(gse) {
  d <- cfg$datasets[[gse]]
  tt <- read_csv(file.path(d$project, "results", "top_table.csv"), show_col_types = FALSE,
                 col_select = c("gene_id", "log2FoldChange", "lfcSE", "pvalue"))
  gm <- gene_map[gene_map$dataset == gse & !is.na(gene_map$key), c("gene_id", "key")]
  out <- inner_join(tt, gm, by = "gene_id") %>%
    filter(!is.na(log2FoldChange), !is.na(lfcSE), lfcSE > 0, !is.na(pvalue)) %>%
    transmute(dataset = gse, key, yi = log2FoldChange, sei = lfcSE, pi = pvalue)
  stopifnot(!anyDuplicated(out$key))
  message(gse, ": ", nrow(out), " genes with a key and a usable log2FC/SE")
  if (use_t && startsWith(d$method, "limma")) {
    new_se <- abs(out$yi) / qnorm(out$pi / 2, lower.tail = FALSE)
    ok <- is.finite(new_se) & new_se > out$sei
    message(gse, " (", d$method, "): SE rescaled from the moderated-t p-value for ", sum(ok), " of ", nrow(out),
            " genes; median inflation of those = ", round(median(new_se[ok] / out$sei[ok]), 2),
            "x (all genes: ", round(median(ifelse(ok, new_se, out$sei) / out$sei), 2), "x)")
    out$sei[ok] <- new_se[ok]
  }
  out
}))

k_per_key <- count(effects, key, name = "k")
keep <- k_per_key$key[k_per_key$k >= mcfg$min_datasets]
all_keys <- sort(unique(effects$key))
# Gene x dataset matrices of all keys (NA = not tested), used by the vectorised estimator.
mat <- function(col) {
  m <- matrix(NA_real_, length(all_keys), length(datasets), dimnames = list(all_keys, datasets))
  m[cbind(match(effects$key, all_keys), match(effects$dataset, datasets))] <- effects[[col]]
  m
}
Ym <- mat("yi"); Sm <- mat("sei"); Pm <- mat("pi")
effects <- effects[effects$key %in% keep, ]
message("Genes in >= ", mcfg$min_datasets, " datasets: ", length(keep),
        " (k = ", paste(names(table(k_per_key$k[k_per_key$k >= mcfg$min_datasets])),
                        table(k_per_key$k[k_per_key$k >= mcfg$min_datasets]), sep = ": ", collapse = ", "),
        ")")

# ---- Vectorised random-effects estimator (REML by Fisher scoring) for permutations and leave-one-out ----
# Y, S: gene x dataset matrices (NA = not tested). Rows with fewer than min_k datasets are returned as NA.
vmeta <- function(Y, S, min_k = mcfg$min_datasets) {
  n <- nrow(Y)
  k <- rowSums(!is.na(Y))
  use <- which(k >= max(min_k, 2))
  out <- list(k = k, mu = rep(NA_real_, n), se = rep(NA_real_, n), tau2 = rep(NA_real_, n),
              p_z = rep(NA_real_, n), p_hk = rep(NA_real_, n))
  y <- Y[use, , drop = FALSE]; ok <- !is.na(y); y[!ok] <- 0
  v <- S[use, , drop = FALSE]^2; v[!ok] <- Inf
  ku <- k[use]
  w <- 1 / v
  sw <- rowSums(w); mu <- rowSums(w * y) / sw
  Q <- rowSums(w * (y - mu)^2)
  t2 <- pmax(0, (Q - (ku - 1)) / (sw - rowSums(w^2) / sw))   # DL start
  for (it in seq_len(500)) {
    W <- 1 / (v + t2); sw <- rowSums(W); mu <- rowSums(W * y) / sw
    r <- y - mu; sw2 <- rowSums(W^2); sw3 <- rowSums(W^3)
    score <- -0.5 * (sw - sw2 / sw) + 0.5 * rowSums((W * r)^2)
    info <- 0.5 * (sw2 - 2 * sw3 / sw + (sw2 / sw)^2)
    t_new <- pmax(0, t2 + 0.5 * score / info)
    done <- max(abs(t_new - t2)) < 1e-9
    t2 <- t_new
    if (done) break
  }
  W <- 1 / (v + t2); sw <- rowSums(W); mu <- rowSums(W * y) / sw; se <- sqrt(1 / sw)
  q <- rowSums(W * (y - mu)^2) / (ku - 1)
  out$mu[use] <- mu; out$se[use] <- se; out$tau2[use] <- t2
  out$p_z[use] <- 2 * pnorm(-abs(mu / se))
  out$p_hk[use] <- 2 * pt(-abs(mu) / (se * sqrt(q)), ku - 1)
  Wn <- W / sw; Wn[!ok] <- 0
  out$maxw <- rep(NA_real_, n); out$maxw[use] <- apply(Wn, 1, max)
  out
}

# Meta DEG counts: primary rule (test, BH, lfc, replication) and z rule (no replication).
vcount <- function(fit, Y, P) {
  use <- !is.na(fit$mu)
  p_prim <- if (identical(mcfg$test, "knha")) fit$p_hk else fit$p_z
  nrep <- rowSums(!is.na(P) & P < mcfg$replication$p & !is.na(Y) & sign(Y) == sign(fit$mu), na.rm = TRUE)
  adj_prim <- adj_z <- rep(NA_real_, length(fit$mu))
  adj_prim[use] <- p.adjust(p_prim[use], "BH"); adj_z[use] <- p.adjust(fit$p_z[use], "BH")
  big <- use & abs(fit$mu) > mcfg$lfc
  prim <- which(big & adj_prim < mcfg$padj & nrep >= mcfg$replication$min_studies)
  zdeg <- which(big & adj_z < mcfg$padj)
  list(primary = prim, z = zdeg, analysed = sum(use), nrep = nrep)
}

fit_rma <- function(yi, sei, test = "z") {
  fit <- tryCatch(rma(yi = yi, sei = sei, method = mcfg$method, test = test,
                      control = list(stepadj = 0.5, maxiter = 1000)),
                  error = function(e) NULL)
  if (is.null(fit)) fit <- rma(yi = yi, sei = sei, method = "DL", test = test)
  fit
}

meta_one <- function(e) {
  fit <- fit_rma(e$yi, e$sei)
  knha <- tryCatch(fit_rma(e$yi, e$sei, test = "knha")$pval, error = function(err) NA_real_)
  loo_p <- NA_real_
  loo_flip <- NA
  if (nrow(e) >= 2) {
    loo <- vapply(seq_len(nrow(e)), function(i) {
      f <- fit_rma(e$yi[-i], e$sei[-i])
      c(as.numeric(f$beta), f$pval)
    }, numeric(2))
    loo_p <- max(loo[2, ])
    loo_flip <- any(sign(loo[1, ]) != sign(as.numeric(fit$beta)))
  }
  wts <- 1 / (e$sei^2 + fit$tau2)
  tibble(
    k             = nrow(e),
    datasets      = paste(e$dataset, collapse = ";"),
    estimate      = as.numeric(fit$beta),
    se            = fit$se,
    ci_lb         = fit$ci.lb,
    ci_ub         = fit$ci.ub,
    z             = fit$zval,
    pvalue        = fit$pval,
    pvalue_knha   = knha,
    tau2          = fit$tau2,
    tau2_method   = fit$method,
    I2            = fit$I2,
    Q             = fit$QE,
    Q_pvalue      = fit$QEp,
    max_weight    = max(wts / sum(wts)),
    n_same_sign   = sum(sign(e$yi) == sign(as.numeric(fit$beta))),
    loo_max_pvalue = loo_p,
    loo_sign_flip = loo_flip
  )
}

t0 <- Sys.time()
groups <- split(effects, effects$key)
res <- bind_rows(lapply(groups, meta_one), .id = "key")
message("Fitted ", nrow(res), " genes in ", round(difftime(Sys.time(), t0, units = "mins"), 1), " min; ",
        sum(res$tau2_method != mcfg$method), " fell back to DL")

# Per-dataset log2FC / SE (wide) and project DEG status.
wide <- effects %>%
  pivot_wider(id_cols = key, names_from = dataset, values_from = c(yi, sei), names_glue = "{.value}_{dataset}") %>%
  rename_with(~ sub("^yi_", "log2FC_", sub("^sei_", "lfcSE_", .x)))
deg_in <- degs %>% filter(!is.na(key)) %>% group_by(key) %>%
  summarise(deg_in = paste(sort(unique(dataset)), collapse = ";"), .groups = "drop")
sym <- gene_map %>% filter(!is.na(key), !is.na(key_symbol)) %>% distinct(key, key_symbol) %>%
  group_by(key) %>% summarise(key_symbol = key_symbol[1], .groups = "drop")

primary_is_knha <- identical(mcfg$test, "knha")
res$.p_prim <- if (primary_is_knha) res$pvalue_knha else res$pvalue
res <- res %>%
  mutate(padj = p.adjust(pvalue, method = "BH"),
         padj_knha = p.adjust(pvalue_knha, method = "BH"),
         direction = ifelse(estimate > 0, "up", "down"))
# Replication: datasets with their own nominal p < replication.p and the sign of the pooled estimate.
rows <- match(res$key, all_keys)
rep_hit <- (!is.na(Pm[rows, , drop = FALSE]) & Pm[rows, , drop = FALSE] < mcfg$replication$p &
              sign(Ym[rows, , drop = FALSE]) == sign(res$estimate))
res$n_replicating <- rowSums(rep_hit, na.rm = TRUE)
res$replicated <- res$n_replicating >= mcfg$replication$min_studies
padj_prim <- if (primary_is_knha) res$padj_knha else res$padj
res$meta_deg <- !is.na(padj_prim) & padj_prim < mcfg$padj & abs(res$estimate) > mcfg$lfc & res$replicated
res$meta_deg_z <- !is.na(res$padj) & res$padj < mcfg$padj & abs(res$estimate) > mcfg$lfc
res <- res %>%
  left_join(sym, by = "key") %>%
  left_join(deg_in, by = "key") %>%
  left_join(wide, by = "key") %>%
  relocate(key, key_symbol, k, datasets, estimate, se, ci_lb, ci_ub, z, pvalue, padj, meta_deg, direction,
           pvalue_knha, padj_knha, n_replicating, replicated, max_weight, meta_deg_z) %>%
  arrange(.p_prim) %>%
  select(-.p_prim)

write_csv(res, snakemake@output$table, na = "")
writeLines(capture.output(sessionInfo()), snakemake@output$session)


md <- res[res$meta_deg, ]
message("Genes analysed: ", nrow(res), "; meta DEGs, primary (", mcfg$test, ", padj < ", mcfg$padj, ", |estimate| > ",
        mcfg$lfc, ", replicated in >= ", mcfg$replication$min_studies, "): ", nrow(md), " (",
        sum(md$direction == "up"), " up / ", sum(md$direction == "down"), " down); z rule without replication: ",
        sum(res$meta_deg_z), "; padj_knha < ", mcfg$padj, " any effect: ", sum(res$padj_knha < mcfg$padj, na.rm = TRUE),
        "; padj (z) < ", mcfg$padj, " any effect: ", sum(res$padj < mcfg$padj, na.rm = TRUE),
        "; primary meta DEGs not DEG in any project: ", sum(is.na(md$deg_in)))

# ---- Vectorised estimator: agreement with metafor on the observed data ----
vf <- vmeta(Ym, Sm)
vi <- match(res$key, all_keys)
d_est <- abs(vf$mu[vi] - res$estimate)
lp_v <- log10(vf$p_hk[vi]); lp_m <- log10(res$pvalue_knha)
lz_v <- log10(vf$p_z[vi]); lz_m <- log10(res$pvalue)
ok <- is.finite(lp_v) & is.finite(lp_m)
okz <- is.finite(lz_v) & is.finite(lz_m)
cor_hk <- cor(lp_v[ok], lp_m[ok])
message("Vectorised REML vs metafor (", nrow(res), " genes): max |estimate difference| = ", signif(max(d_est, na.rm = TRUE), 3),
        "; max |tau2 difference| = ", signif(max(abs(vf$tau2[vi] - res$tau2), na.rm = TRUE), 3),
        "; cor(log10 p_knha) = ", round(cor_hk, 5), "; cor(log10 p_z) = ", round(cor(lz_v[okz], lz_m[okz]), 5))
vc0 <- vcount(vf, Ym, Pm)
message("Vectorised observed counts: primary ", length(vc0$primary), ", z ", length(vc0$z),
        " (metafor: ", sum(res$meta_deg), ", ", sum(res$meta_deg_z), "); primary sets identical: ",
        setequal(all_keys[vc0$primary], res$key[res$meta_deg]))
n_diff <- sum(d_est > 0.01, na.rm = TRUE)
message("Genes with |estimate difference| > 0.01: ", n_diff, " (REML can have two local optima; metafor's Fisher scoring",
        " then stops at tau2 = 0 with a warning, the vectorised fit is the profile-likelihood maximum there)")
if (n_diff > 0.001 * nrow(res) || cor_hk < 0.99)
  message("WARNING: the vectorised estimator DISAGREES with metafor beyond tolerance; read the permutation counts with care")

# ---- Permutation null ----
set.seed(if (!is.null(cfg$seed)) cfg$seed else 123)
n_perm <- mcfg$n_perm
nstr <- mcfg$perm_se_strata
perm_matrices <- function() {
  Yp <- Ym; Sp <- Sm; Pp <- Pm
  for (j in seq_along(datasets)) {
    i <- which(!is.na(Ym[, j]))
    o <- i[order(Sm[i, j])]
    strata <- split(o, cut(seq_along(o), breaks = min(nstr, length(o)), labels = FALSE))
    for (b in strata) {
      pi_ <- if (length(b) > 1) b[sample.int(length(b))] else b
      Yp[b, j] <- Ym[pi_, j]; Sp[b, j] <- Sm[pi_, j]; Pp[b, j] <- Pm[pi_, j]
    }
  }
  list(Y = Yp, S = Sp, P = Pp)
}
perm <- data.frame(perm = 0L, meta_deg_primary = length(vc0$primary), meta_deg_z = length(vc0$z))
t0 <- Sys.time()
for (b in seq_len(n_perm)) {
  pm <- perm_matrices()
  vc <- vcount(vmeta(pm$Y, pm$S), pm$Y, pm$P)
  perm[nrow(perm) + 1, ] <- list(b, length(vc$primary), length(vc$z))
}
write_tsv(perm, snakemake@output$permutation)
pn <- perm[perm$perm > 0, ]
message("Permutation null (", n_perm, " permutations, ", nstr, " SE strata, ", round(difftime(Sys.time(), t0, units = "mins"), 1),
        " min): primary meta DEGs mean ", round(mean(pn$meta_deg_primary), 2), ", max ", max(pn$meta_deg_primary),
        " (observed ", perm$meta_deg_primary[1], ", P(null >= obs) = ",
        round((1 + sum(pn$meta_deg_primary >= perm$meta_deg_primary[1])) / (1 + n_perm), 3),
        "); z rule mean ", round(mean(pn$meta_deg_z), 2), ", max ", max(pn$meta_deg_z), " (observed ", perm$meta_deg_z[1], ")")

# ---- Leave-one-dataset-out ----
full_prim <- vc0$primary
lodo <- bind_rows(lapply(c(NA, seq_along(datasets)), function(j) {
  Y <- Ym; S <- Sm; P <- Pm
  if (!is.na(j)) { Y[, j] <- NA; S[, j] <- NA; P[, j] <- NA }
  vc <- vcount(vmeta(Y, S), Y, P)
  tibble(dropped = if (is.na(j)) "none" else datasets[j], genes_analysed = vc$analysed,
         meta_deg_primary = length(vc$primary), meta_deg_z = length(vc$z),
         full_meta_deg = length(full_prim), full_meta_deg_kept = length(intersect(full_prim, vc$primary)))
}))
write_tsv(lodo, snakemake@output$lodo)
message("Leave-one-dataset-out:\n", paste(capture.output(print(as.data.frame(lodo))), collapse = "\n"))
