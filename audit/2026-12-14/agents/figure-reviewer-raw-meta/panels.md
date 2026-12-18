# Panel proposal (agent figure-reviewer-raw-meta)

Principle: panels are redrawn from `results/` and `data/*.rds` tables (never stitched PNGs), so fonts stay
constant. Width 180 mm (7.1 in), 7-8 pt text at final size, 300 dpi PNG (~2100 px) plus PDF. Bold panel letters
top-left. One palette file shared by R and Python (e.g. `scripts/palette.yaml`): control grey-blue / treated
orange (same in every project), up/down, and one colour + one marker shape per dataset.

## P1. DE summary, one per DE project (6 projects): `plots/summary_panel.png`

| | left | right |
|---|---|---|
| row 1 | **A** PCA (`pca_vst.png` / `pca.png` data) | **B** volcano (`results/top_table.csv`), top 15 labels, contrast and criterion in the title |
| row 2 | **C** heatmap, top 30 DEGs | **D** GSEA: top 6 up + 6 down GO BP (`GSEA_GO_all_full.csv`) |
| row 3 | **E** top 5 up + 5 down KEGG, NES bars (`GSEA_KEGG_full.csv`), full width | |

- New `scripts/de/04_summary_panel.R`, rule `summary_panel`; packages `patchwork` 1.3.2 and `pheatmap` are already
  in the DE pin files. `(pA | pB) / (wrap_elements(pC$gtable) | pD) / pE + plot_annotation(tag_levels = "A")`.
- When the DEG rule is the p-value fallback, print "exploratory: no gene at FDR < 0.05" in the subtitle of B and C.
- Report: put it in a new first section "Summary" after the KPI cards.

## P2. Raw-read QC: `raw_reads_processing/plots/qc_panel.png`

`fig.subplot_mosaic([["A","A","B"],["C","D","E"],["F","F","G"]], figsize=(7.1, 8.5), layout="constrained")`

- A: read pairs mapped/unmapped with % (`qc_reads_mapping`); B: detected genes (`detected_genes`).
- C: per-base quality, R1 and R2 (line style); D: GC content; E: adapter and PolyG as separate line styles.
- F: PCA; G: sample-correlation heatmap without cell numbers.
- Module status grid and top-expressed genes stay as supplementary figures.
- In `scripts/raw/qc_plots.py`, move each block into a function `draw_x(ax)` used by both the single figure and
  the panel; keep the `# <figure name=...>` markers and add `# <figure name="qc_panel">`.

## P3. Meta-analysis main figure: `meta_analysis/plots/meta_panel.png`

| row 1 | **A** DEGs per dataset (solid = FDR, hatched = exploratory nominal p) | **B** UpSet or 5x5 pairwise heatmap (observed/expected, shared n, p) |
| row 2 | **C** meta volcano, three classes: meta DEG / padj<0.05 with \|log2FC\|<=0.5 / not significant | **D** heatmap of shared DEGs, all tested datasets coloured, DEG marked with a dot, untested hatched |
| row 3 | **E** forest plot, full width | |

- matplotlib `subplot_mosaic([["A","B"],["C","D"],["E","E"]], height_ratios=[0.8,1.3,1.8], figsize=(7.1,11))`.
- E: one block per gene with alternating background; study rows as squares sized by random-effects weight
  `1/(se^2+tau2)`, shape and colour per dataset; pooled diamond at the BOTTOM of the block; right-hand text
  columns `k`, `pooled [95% CI]`, `I2`; x limited to +/-3 with arrows for clipped CIs.
- B: the UpSet plot needs `upsetplot` (not pinned); the pairwise heatmap needs only matplotlib and
  `results/pairwise_overlap.csv`, so prefer it.

## P4. Cross-project overview (meta report, top)

Dot matrix from tables already produced by the DE projects: x = dataset (with species/drug/region under the label),
y = KEGG pathways significant in >= 3 datasets, colour = NES, size = -log10 padj. This shows the concordance that
gene-level overlap misses. Needs a new rule reading each `GSEA_KEGG_full.csv` (rat/mouse IDs matched by the
5-digit pathway number).

## Report layout

1. "Summary" section per report: one panel (P1/P2/P3) + 3-4 computed bullet points.
2. Caption template in `scripts/de/report.py`:
   "<what> — {trt} vs {ref} (n = a vs b); <criterion>; colours: ...".
3. Move secondary figures (density, boxplot, dispersion, Cook's, ridge, emaplot, cnet, running score) into
   `<details>` blocks; add an `collapsed=` option to `Report.figure()`.
4. `Report.figure()`: downscale to <= 1720 px and palette-quantize before base64 (71 MB -> 27 MB of images over the
   8 reports, measured with PIL), `loading="lazy"`, click-to-zoom or link to `../plots/<file>`, `alt` = caption.
