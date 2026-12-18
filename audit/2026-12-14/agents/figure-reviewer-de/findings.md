# figure-reviewer-de - Visualization review of the DE projects

Shorthand: ALL6 = bulk_rna_seq_tximport, GSE178812, GSE236404, GSE267844, GSE325554, GSE216146.
DESeq2 = tximport, GSE178812, GSE325554, GSE216146. LIMMA = GSE236404, GSE267844.
Helper scripts: counts.py, ep.R, pv.R (this folder). Run from the repo root.

## High

[VIS-001] Agent: figure-reviewer-de | Severity: High | Confidence: High
Category: visual / bug
Projects affected: ALL6 (shared scripts)
Location: scripts/de/02_differential_expression_and_qc.R:239-240; scripts/de/02_differential_expression_limma.R:265-266; plots/MAplot.png
Description: The MA plot colors every gene below the p cutoff as "Up"/"Down" without the |log2FC| > de.lfc filter, so it does not show the DEG set of the volcano, heatmap and tables. The legend gives no cutoff and does not flag the exploratory fallback.
Evidence: counts.py. Coloured up/down vs DEG up/down: tximport 1328/1022 vs 262/408 (1,858 coloured genes have |plotted log2FC| <= 0.5); GSE216146 708/621 vs 413/310; GSE178812 44/79 vs 7/51; GSE236404 89/205 vs 49/120; GSE267844 43/43 vs 31/34.
Recommendation: Use the same `sig & abs(log2FoldChange) > lfc_cut` mask as tt_filtered; draw +-lfc lines; put criterion and n up/down in the legend.

[VIS-002] Agent: figure-reviewer-de | Severity: High | Confidence: High
Category: visual
Projects affected: ALL6 (shared script)
Location: scripts/de/03_enrichment.R:104-110, 193-198; plots/cnet.png, cnet_kegg.png
Description: cnetplot uses the enrichplot default diverging scale: blue = positive fold change, red = negative. This is the reverse of every other figure (volcano, MA, heatmap, group colors, pathview, STRING: red = up).
Evidence: cnet.png colorbar (positive blue). GSE178812: synaptic terms (NES > 0) are blue, vascular/ECM terms (NES < 0) red. tximport BP/CC (all NES > 0) are entirely blue.
Recommendation: Override with scale_color_gradient2(low="#3399FF", mid="grey90", high="#CC0000") and label the bar "log2 fold change (treated vs control)".

[VIS-003] Agent: figure-reviewer-de | Severity: High | Confidence: High
Category: docs / visual
Projects affected: ALL6 (shared scripts)
Location: scripts/de/report.py:205, 230; scripts/de/03_enrichment.R:97-99, 202-204
Description: The report says the ridge plots show "fold changes" of core genes. ridgeplot() plots x@geneList, which is the GSEA ranking metric, i.e. the Wald statistic (moderated t for limma). The x axis of ridge.png has no label and ridge_kegg.png is labelled "Enrichment distribution".
Evidence: enrichplot 1.30.5 ridgeplot.gseaResult: `res <- x@geneList[id]` (ep.R). 03_enrichment.R:42 builds gene_list from tt$stat. tximport ridge.png spans 0..12.5; log2FC range is -4.3..3.0 and stat range -10.3..11.9.
Recommendation: Label x "Ranking statistic (Wald / moderated t)" and fix both captions (or plot log2FC with a custom ggridges).

[VIS-004] Agent: figure-reviewer-de | Severity: High | Confidence: High
Category: interpretation / docs
Projects affected: ALL6 (shared scripts)
Location: scripts/de/report.py:182-184; 02_differential_expression_and_qc.R:201-204; 02_differential_expression_limma.R:228-231; plots/fdr_histogram.png
Description: The figure is a histogram of padj, but the report captions it "Histogram of p-values" and tells the reader that a good test is flat with a peak near zero. That describes raw p-values. The padj histogram of GSE178812 piles up at 1 and looks like a broken test under that guidance.
Evidence: `aes(x = padj)`, x label "padj". tximport: 4,536 genes with p < 0.05 vs 2,350 with padj < 0.05.
Recommendation: Plot pvalue (file pvalue_histogram.png), with a dashed uniform-expectation line.

[VIS-005] Agent: figure-reviewer-de | Severity: High | Confidence: High
Category: bug
Projects affected: ALL6 (shared scripts)
Location: scripts/de/report.py:252; scripts/de/03_enrichment.R:280-283; results/edges_PPI.csv
Description: edges_PPI.csv lists every STRING interaction twice and the report prints the row count as the number of edges, twice the number in the network figure header beside it.
Evidence: rows vs unique pairs: tximport 470/235, GSE178812 22/11, GSE216146 986/493, GSE236404 84/42, GSE267844 6/3, GSE325554 2/1. rede_PPI.png headers: "interactions: 235" (tximport), "11" (GSE178812).
Recommendation: distinct() on unordered pairs before writing; rerun; correct the edge counts in CLAUDE.md (22 / 84).
Related: hand-off to the enrichment/data agent.

## Medium

[VIS-006] Agent: figure-reviewer-de | Severity: Medium | Confidence: High
Category: visual / interpretation
Projects affected: ALL6 (shared script)
Location: scripts/de/03_enrichment.R:97-123, 202; ridge*.png, cnet*.png, emaplot.png
Description: ridge/cnet/ema take the most significant terms regardless of NES sign, so one direction can disappear. The script fixes this only for dotplot_GO (comment at lines 71-73). Captions do not mention it.
Evidence: counts.py, top 10 by p.adjust (NES>0 / NES<0): tximport BP, CC, MF all 10/0 although 129/13/42 suppressed terms exist (oxidative phosphorylation absent); GSE267844 BP 0/10; GSE216146 KEGG 10/0.
Recommendation: Select top n per ontology AND direction (reuse top_go) or facet by direction.

[VIS-007] Agent: figure-reviewer-de | Severity: Medium | Confidence: High
Category: visual
Projects affected: ALL6 (shared script)
Location: scripts/de/03_enrichment.R:104-124, 183-198; cnet*.png, ema_kegg.png
Description: Network plots are unreadable and labels are silently dropped. tximport cnet BP has 20 categories but about 7 labels, and the most significant ones (chemical synaptic transmission, synapse organization) are unlabelled. BP/MF collapse into grey edge bundles. ema_kegg labels overlap heavily.
Evidence: tximport/plots/cnet.png vs the top 20 BP rows of GSEA_GO_all_full.csv; tximport/plots/ema_kegg.png.
Recommendation: cnet with 5 categories, core-enrichment genes only, one direction; or replace by a gene x term heatmap. emaplot with 15 terms and wrapped labels; max.overlaps = Inf.

[VIS-008] Agent: figure-reviewer-de | Severity: Medium | Confidence: High
Category: visual
Projects affected: GSE178812, GSE216146, GSE325554 (shared scripts)
Location: 02_differential_expression_and_qc.R:149-170; 02_..._limma.R:176-197; plots/volcano.png
Description: Volcano title (cfg$title) is cut at the right edge. In the same figure the legend keys are huge with tiny text, about a quarter of the canvas is empty, and no up/down counts are shown.
Evidence: "...mouse hippocampus" cut (GSE178812), "(scRNA-seq pseudo" (GSE216146), "(Vis" (GSE325554).
Recommendation: str_wrap the title; legendLabSize 11, legendIconSize 3; caption with criterion and n up/down.

[VIS-009] Agent: figure-reviewer-de | Severity: Medium | Confidence: High
Category: visual
Projects affected: GSE236404 (shared scripts; any project with many samples)
Location: 02_..._limma.R:307-312; 02_..._and_qc.R:267-272; plots/density_counts.png
Description: The per-sample legend (18 entries) overflows the canvas: the first sample and the DOX linetype key are cut off, so solid/dashed cannot be decoded. Sample colors are default rainbow hues, unrelated to group colors and not colorblind-safe.
Evidence: GSE236404/plots/density_counts.png shows only "VEH" in the group legend.
Recommendation: color = group (config colors), group = sample; drop the per-sample legend.

[VIS-010] Agent: figure-reviewer-de | Severity: Medium | Confidence: High
Category: visual
Projects affected: ALL6 (shared script)
Location: scripts/de/03_enrichment.R:268-276; plots/rede_PPI.png
Description: The STRING image uses red = up, GREEN = down (contradicts blue = down elsewhere; red/green is not colorblind-safe) with no legend; neither plot nor report explains the halos. 541 nodes are unreadable, mostly singletons; two nodes of the tximport image show "Linked image not found"; the 4-node GSE325554 image is almost blank.
Evidence: rede_PPI.png of tximport, GSE178812, GSE325554.
Recommendation: Draw from edges/nodes tables with ggraph (connected components only, fill = log2FC on the repo scale, hub labels).

[VIS-011] Agent: figure-reviewer-de | Severity: Medium | Confidence: High
Category: interpretation / visual
Projects affected: ALL6 (shared script); mislabelled colorbar mostly DESeq2/limma exploratory sets
Location: 02_..._and_qc.R:186-196; 02_..._limma.R:213-223; report.py:177,180
Description: Heatmap colorbar has no title (row z-score not stated on the figure). Under the exploratory fallback, genes are selected for group difference, so perfect separation of the groups is expected even with no signal, and nothing warns of it.
Evidence: GSE267844 (min padj 0.94, fewer p < 0.01 hits than chance, PCA mixed) heatmap splits DTX and NC perfectly.
Recommendation: main = "... row z-score"; for fallback add "selected on group difference: clustering is not evidence of separation" to title and caption.

[VIS-012] Agent: figure-reviewer-de | Severity: Medium | Confidence: High
Category: visual
Projects affected: ALL6 (shared script)
Location: scripts/de/03_enrichment.R:331-344; plots/enrichment_combined.png
Description: No title, no contrast, no statement that up and down DEGs are pooled (direction unknown, unlike all GSEA figures). The "WikiPathways" strip is clipped to "ikiPathway". Strip names are codes (RCTM, MPO). Fill repeats the facet label.
Evidence: tximport/plots/enrichment_combined.png.
Recommendation: Title "STRING over-representation of DEGs (up + down), <trt> vs <ref>"; readable category names; labeller/space fix; or run ORA separately for up and down.

[VIS-013] Agent: figure-reviewer-de | Severity: Medium | Confidence: High
Category: reproducibility
Projects affected: ALL6 (Snakefiles + shared script)
Location: <project>/Snakefile rule enrichment output and rule report input; 03_enrichment.R:36-39, 277; report.py optional=True
Description: No enrichment figure (dotplot, ridge, cnet, ema, gsea, pathview, STRING, reactome, wikipathways) is a declared output or a report input. A failed or skipped plot is only logged, an old PNG from a previous run stays in plots/ and is embedded as current, and a missing one disappears from the report silently. CLAUDE.md states that the report rule takes its figures as inputs.
Evidence: grep for dotplot|ridge|cnet|emaplot|rede_PPI in the six Snakefiles: 0 matches. Current files have consistent dates (no stale file observed today).
Recommendation: Delete the plot files at the start of the script; declare the always-produced ones as outputs/inputs.

[VIS-014] Agent: figure-reviewer-de | Severity: Medium | Confidence: High
Category: method / visual
Projects affected: ALL6 (shared script)
Location: scripts/de/03_enrichment.R:236-237; report.py:241; plots/pathview/
Description: pathview runs with the default node.sum = "sum", so a node representing a gene family is colored by the SUM of the members' log2FC: color grows with family size, not effect. The scale saturates at |1| (not stated) and is red/green; all genes are colored, significant or not.
Evidence: pv.R: formals(pathview::pathview)$node.sum = "sum", limit = 1. Report says "Genes are colored by log2 fold change".
Recommendation: node.sum = "max.abs"; low="#3399FF", high="#CC0000"; state limit and node rule in the caption.

[VIS-015] Agent: figure-reviewer-de | Severity: Medium | Confidence: High
Category: visual / missing analysis
Projects affected: GSE216146 (shared script; any project with covariates)
Location: 02_differential_expression_and_qc.R:77-90; plots/pca_vst.png
Description: The design is ~ batch + group but PCA and distance heatmap show group only, so the batch effect that justifies the covariate cannot be assessed.
Evidence: config.yaml covariates: [batch]; pca_vst.png has no batch shape (CN1 and PN1, both D20, sit together, visible only to someone who knows that).
Recommendation: shape = covariate in PCA; add it to the pheatmap annotation.

## Low

[VIS-016] Agent: figure-reviewer-de | Severity: Low | Confidence: High
Category: visual
Projects affected: ALL6
Location: 03_enrichment.R:319-322 (reactome/wikipathways); plots/reactome.png
Description: Red-to-blue gradient is stretched over the observed FDR range only, so trivial differences look large.
Evidence: GSE178812 reactome: red vs blue for FDR 0.02010 vs 0.02030. reactome/wikipathways also duplicate enrichment_combined.
Recommendation: Drop both, or fix limits c(0, 0.05) / use -log10(FDR).

[VIS-017] Agent: figure-reviewer-de | Severity: Low | Confidence: High
Category: visual
Projects affected: GSE178812, GSE325554, GSE236404, GSE267844, GSE216146 (files); all (script)
Location: 02_..._and_qc.R:112-115; plots/marker_genes.png
Description: A 400x100 placeholder image "No marker genes configured" is versioned as a figure in 5 projects.
Recommendation: Make the output conditional in the Snakefile.

[VIS-018] Agent: figure-reviewer-de | Severity: Low | Confidence: High
Category: visual
Projects affected: ALL6 (colors); DESeq2 projects
Location: 02_..._and_qc.R:143-147, 247; 02_..._limma.R:170-174, 272
Description: Down color differs between volcano (#3399FF) and MA (#0066CC) and both are hard-coded instead of config colors. Volcano/heatmap/cnet use unshrunken log2FC, MA uses apeglm; only the MA axis says so.
Recommendation: One shared direction palette in 00_common.R; state the LFC type on each axis.

[VIS-019] Agent: figure-reviewer-de | Severity: Low | Confidence: High
Category: visual
Projects affected: ALL6
Location: 02 scripts, MAplot: coord_cartesian(ylim = c(-3, 3))
Description: Points beyond |3| are cut without any marker or note.
Evidence: counts.py: GSE325554 7 genes, GSE216146 6, tximport 2, GSE267844 1.
Recommendation: Squish to the limits with triangle markers, or drop ylim.

[VIS-020] Agent: figure-reviewer-de | Severity: Low | Confidence: High
Category: visual
Projects affected: ALL6
Location: 03_enrichment.R:81-85, 186-190; dotplot_GO.png, dotplot_kegg.png
Description: Strips say "activated/suppressed" instead of "higher in <treatment>/<reference>"; no title or contrast; x = GeneRatio (core fraction) with NES not shown anywhere in the figure. dotplot_GO is 13x18 in (illegible when fitted to the report); dotplot_kegg wrapped labels overlap.
Evidence: GSE178812 dotplot_kegg: "Glycosphingolipid ... neolacto series" overprints "Phosphatidylinositol signaling system".
Recommendation: NES on x (signed, both directions in one panel), size = setSize, color = p.adjust.

[VIS-021] Agent: figure-reviewer-de | Severity: Low | Confidence: High
Category: visual
Projects affected: ALL6
Location: 03_enrichment.R:129-137, 207-212; gsea.png, gsea_kegg.png
Description: No NES/FDR on the figure; default red/green curve colors (not colorblind-safe, red does not mean up). Top 3 by p can be near-duplicates.
Evidence: tximport gsea.png: postsynaptic density / specialization / neuron-to-neuron synapse, three overlapping curves.
Recommendation: Okabe-Ito colors, NES and FDR in legend text, pick non-redundant sets including one per direction.

[VIS-022] Agent: figure-reviewer-de | Severity: Low | Confidence: High
Category: visual
Projects affected: ALL6
Location: 02_..._and_qc.R:228-233, 257-262, 275-283
Description: QQPlot and Cook's distance have no sample-group color / title / contrast; QQPlot has large margins and no confidence band. Cook's boxes are grey (no group). Boxplot axis extends to hidden outliers, leaving empty space.
Recommendation: ggplot versions with group colors.

[VIS-023] Agent: figure-reviewer-de | Severity: Low | Confidence: High
Category: visual
Projects affected: ALL6
Location: 02 scripts, sample_distances.png
Description: Distance colorbar has no title; group legend text "CHEM" is clipped at the right edge in GSE178812.
Recommendation: Widen the canvas; name the scale.

[VIS-024] Agent: figure-reviewer-de | Severity: Low | Confidence: High
Category: visual
Projects affected: GSE178812
Location: config.yaml samples.label_column; all sample plots
Description: Vehicle (sham) samples are labelled DOX_SH1..3, which reads as doxorubicin next to a CHEM group called DOX_1..3.
Recommendation: Relabel VEH1..3 / DOX1..3 (keep GEO titles in colData).

[VIS-025] Agent: figure-reviewer-de | Severity: Low | Confidence: High
Category: visual
Projects affected: GSE236404, GSE267844
Location: 02_..._limma.R:290-302; plots/sample_weights.png
Description: With array_weights false the figure is 6-18 bars all equal to 1: no information.
Recommendation: Produce and embed only when array_weights is true.

## Cosmetic

[VIS-026] Agent: figure-reviewer-de | Severity: Cosmetic | Confidence: High
Category: visual
Projects affected: ALL6
Location: ridge.png (x tick labels "-7.5-5.0-2.50.02.55.0" overprint; 7x12 in, plot panel 25% of width); emaplot.png 9x24 in; ema_kegg.png large blank bands
Recommendation: Wider panels, fewer breaks (width 10).

[VIS-027] Agent: figure-reviewer-de | Severity: Cosmetic | Confidence: High
Category: visual
Projects affected: ALL6
Location: plots/rede_PPI.png (03_enrichment.R:273)
Description: Portuguese file name, against the English-only rule. Also QQPlot.png / MAplot.png / dotplot_GO.png use mixed casing.
Recommendation: ppi_network.png, qq_plot.png, ma_plot.png (update report.py).

[VIS-028] Agent: figure-reviewer-de | Severity: Cosmetic | Confidence: High
Category: visual
Projects affected: tximport (order); GSE216146 (palette); GSE325554 (legend)
Description: tximport samples are ordered by SRR id so labels run 302..201, 602..501; cell_composition uses a 12-hue default palette (not colorblind-safe); region_spots has no legend for orange (selected) vs blue spots and no scale bar.
Recommendation: Order by label; Okabe-Ito/Polychrome; add legend.

## Checked, no problem found
- All sampled figure text is English (except the rede_PPI file name).
- Group colors are consistent across projects and figures (#3399FF reference, #CC0000 treatment).
- Volcano threshold lines match config (0.05 / 0.01 fallback, |log2FC| 0.5) and the y axis switches to "p-value (unadjusted)" under fallback (GSE236404, GSE267844).
- Heatmap titles give n shown / n DEGs and state the fallback; GSE325554 4-gene heatmap renders correctly.
- PCA: PC axes with % variance, samples labelled, individual points (tximport, GSE178812, GSE216146, GSE236404, GSE267844).
- marker_genes (tximport): one bar per sample, units given, absent gene noted.
- dispersion_plot and mean_variance: standard, readable, correct axes.
- region_spots: all four sections shown with spot counts; selections are visible on tissue.
- Plot files within each project have consistent dates (no stale PNG observed).
- No empty or broken PNG found apart from the placeholders (VIS-017).

## Not opened
Most enrichment figures of GSE216146, GSE236404, GSE267844, GSE325554 and some pathview maps (same code as the reviewed projects; spot checks only), bulk tximport QQPlot/dispersion/cnet_kegg/gsea_kegg/ridge_kegg/wikipathways and two pathview maps.
