# figure-reviewer-de - Panel proposal (shared by the six DE projects)

Goal: ~30 loose PNGs per project -> 6 main composite figures plus a supplement.
Build the panels in R from ggplot objects, not by gluing PNGs.

## Shared implementation
- New `scripts/de/plot_theme.R` (sourced by 00_common.R): `theme_de(base_size = 9)`,
  `dir_cols <- c(Up = "#CC0000", Down = "#3399FF", NS = "grey75")`, `group_colors`, `lfc_scale()`
  (gradient2 blue-grey-red), `contrast_label()` ("CIS vs PBS; positive = higher in CIS"),
  `save_panel(p, file, w, h)` at 180 mm wide, 300 dpi.
- Assemble with patchwork: `(A | B) / (C | D) + plot_annotation(tag_levels = "A", title = ...)`.
  patchwork is already loaded in 03_enrichment.R; the 02 scripts need `library(patchwork)`
  (check it is in every R env).
- Non-ggplot objects: pheatmap -> `pheatmap(..., silent = TRUE)$gtable` + `patchwork::wrap_elements()`;
  `plotDispEsts`, `plotSA` -> redraw in ggplot from `mcols(dds)` / `fit` (preferred) or `wrap_elements(~ plotSA(fit))`;
  qqman -> `geom_point` on sorted -log10 p; Cook's -> `geom_boxplot` coloured by group.
- One `# <figure name="panel_x">` marker per panel file; update report.py and Snakemake outputs together.

## F1 `panel_qc_samples.png` (2x2)
| A | B |
|---|---|
| Boxplot of log2 counts per sample (boxplot.png) | Density, colored by group, one line per sample (density_counts.png) |
| PCA (pca_vst.png / pca.png), shape = batch when covariates exist | Sample distance heatmap (sample_distances.png) |
Dataset row (optional third row, full width): E = region_spots (GSE325554), cell_composition (GSE216146),
marker_genes (tximport).

## F2 `panel_qc_model.png` (2x2)
- DESeq2: A dispersion, B Cook's (by group), C p-value histogram (replaces the padj histogram), D QQ plot.
- limma: A mean-variance trend, B p-value histogram, C QQ plot (1x3). sample_weights only if array_weights.

## F3 `panel_de.png`
Layout `"AABB\nCCCC"` or two columns:
- A volcano (same DEG mask, n up/down annotated), B MA plot (same mask, same colors).
- C heatmap of top DEGs (row z-score in the legend title; warning text under fallback). With > 30 genes,
  place C as a tall right column: `design = "AC\nBC"`.
- Few DEGs (GSE325554): replace C with per-gene dot plots of normalized counts (all individual samples).

## F4 `panel_gsea_go_kegg.png` (overview, replaces 4 figures)
| A GO BP | B GO CC |
| C GO MF | D KEGG |
Each: signed NES bar/lollipop, top 6 per direction, color = direction, size = setSize, FDR in a column or alpha.
Same x limits in the four panels. Replaces dotplot_GO.png and dotplot_kegg.png.
Full top-10 dotplots stay in the supplement if wanted.

## F5 `panel_gsea_curves.png` (1x2 + 1x2)
| A gseaplot2 GO | B gseaplot2 KEGG |
| C ridge GO (top 4 per direction) | D ridge KEGG |
`gseaplot2` returns a gglist: wrap with `patchwork::wrap_elements(aplot::as.patchwork(g))` or
`cowplot::plot_grid`. Ridge x label = ranking statistic. Ridge (C, D) can be dropped if space is tight,
since F4 already shows the terms.

## F6 `panel_network.png` (1x2)
- A STRING network drawn with ggraph from edges/nodes tables (connected nodes only, fill = log2FC).
- B STRING over-representation dot plot (current enrichment_combined, top 5 per category, "up + down DEGs").
- Skip A when fewer than 5 edges (GSE325554, GSE267844) and state the counts in the report text.

## F7 (supplement) `panel_term_networks.png` (2x2)
A emaplot GO BP, B emaplot KEGG, C cnet GO BP (5 terms per direction, core genes), D cnet KEGG.
emaplot and cnet for CC and MF: drop.

## Pathway maps
Keep pathview as separate files (KEGG bitmaps do not compose well); show the three in one report row.
Fix node.sum and colors first (VIS-014).

## File map
| Current file | Goes to |
|---|---|
| boxplot, density_counts, pca_vst/pca, sample_distances | F1 |
| region_spots, cell_composition, marker_genes | F1 row E |
| dispersion_plot, cooks_distance, mean_variance, fdr_histogram, QQPlot, sample_weights | F2 |
| volcano, MAplot, heatmap | F3 |
| dotplot_GO, dotplot_kegg | F4 |
| gsea, gsea_kegg, ridge, ridge_kegg | F5 |
| rede_PPI, enrichment_combined | F6 |
| emaplot, ema_kegg, cnet, cnet_kegg | F7 |
| pathview/* | unchanged |

## Redundant, can be dropped
- reactome.png, wikipathways.png: subsets of enrichment_combined.
- marker_genes.png placeholders (5 projects); sample_weights.png when weights are off.
- ridge/ridge_kegg (same terms as the dotplots), cnet CC/MF, emaplot CC/MF.
- boxplot vs density: keep both only inside F1.
- fdr_histogram (padj): replaced by the p-value histogram; QQ plot then optional.
- dotplot of STRING KEGG/Process categories overlaps GSEA KEGG/GO: keep only as F6 B.
