# figure-reviewer-raw-meta findings: raw-read QC, meta-analysis and report presentation

Paths are relative to .. Helper: `scan_reports.py`, output `scan.txt`.

[VIS-101] Agent: figure-reviewer-raw-meta | Severity: Medium | Confidence: High
Category: visual
Projects affected: raw_reads_processing
Location: scripts/raw/qc_plots.py:157-171; scripts/raw/report.py:106-108; plots/fastqc_adapter_content.png
Description: The "adapter content" figure takes the maximum over all FastQC adapter columns, including PolyG. The whole Read 2 signal (flat 3.5-6.5% from position 1) is PolyG, not adapter. Axis ("Reads with adapter (%)") and caption call it adapter, and the report never mentions poly-G reads.
Evidence: fastqc_data.txt of SRR33247676/77/78_2: position 1 PolyG = 4.07 / 4.97 / 3.25 %, Illumina Universal at position 90 = 1.2-1.6 %; top overrepresented sequence = G x50 (3.64 / 4.43 / 2.91 %). The same reads make the 100% GC spike in fastqc_gc_content.png (~1.5-2.8%), which is also not explained.
Recommendation: Plot PolyG separately (second line style or panel), rename, and explain in the report (NextSeq two-colour "no signal = G"; effect on Salmon; why no trimming).

[VIS-102] Agent: figure-reviewer-raw-meta | Severity: Medium | Confidence: High
Category: visual
Projects affected: meta_analysis
Location: scripts/meta/plots.py:129-133; plots/meta_volcano.png
Description: Grey points are labelled "not significant" although many have meta padj < 0.05 and fail only the |log2FC| cutoff, including points at the top of the plot above the dashed significance line.
Evidence: results/meta_random_effects.csv: padj<0.05 = 219, meta_deg = 29, so 190 padj-significant genes are drawn as "not significant". (CLAUDE.md step 2 quotes 392 for the three-dataset run.)
Recommendation: Three classes: meta DEG, padj<0.05 with |log2FC|<=0.5, not significant.

[VIS-103] Agent: figure-reviewer-raw-meta | Severity: Medium | Confidence: High
Category: visual
Projects affected: meta_analysis
Location: scripts/meta/plots.py:80-95, 99-119; plots/deg_counts.png, shared_degs_lfc.png; report.py:94,149
Description: Exploratory (nominal p<0.01) DEGs of GSE236404 (169) and GSE267844 (65) are drawn exactly like FDR DEGs. In deg_counts, GSE236404 looks like it has 3x the DEGs of GSE178812 although it has none at FDR. The captions do not say it (only a callout above an earlier table).
Evidence: all_degs.csv grouped by dataset, deg_criterion; 22 of the DEG cells in the shared heatmap rows come from the exploratory datasets (20 + 2).
Recommendation: Hatch/asterisk those datasets in both figures and state the criterion in the captions.

[VIS-104] Agent: figure-reviewer-raw-meta | Severity: Medium | Confidence: High
Category: visual
Projects affected: meta_analysis
Location: scripts/meta/plots.py:100-118; report.py:149; plots/shared_degs_lfc.png
Description: A blank cell means either "tested, not a DEG" or "not tested"; both look identical and the log2FC of tested non-DEGs is hidden, so discordance/concordance in the other datasets cannot be seen. The caption says only "not a DEG there".
Evidence: 71 blank cells: 58 tested but not DEG, 13 not tested (check against gene_map.csv).
Recommendation: Colour every tested dataset from the top tables (or meta log2FC_* columns), mark DEGs with a symbol, hatch untested.

[VIS-105] Agent: figure-reviewer-raw-meta | Severity: Low | Confidence: High
Category: visual
Projects affected: meta_analysis
Location: scripts/meta/plots.py:157-185; plots/meta_forest.png
Description: Forest plot lacks study weights, k, the pooled estimate/CI as numbers and Q p; the pooled diamond sits above the studies of each gene (convention: below); gene blocks have no separators; the legend shows the diamond as a rectangle; very wide GSE325554 CIs (Shox2 -3.7 to 4.5) compress the axis. Markers of equal size hide that a study has almost no weight.
Evidence: opened figure; code draws `ms=3` for every study, offsets[-1] for the pooled row.
Recommendation: See panels.md P3-E (metafor-style weights, columns, alternating bands).

[VIS-106] Agent: figure-reviewer-raw-meta | Severity: Low | Confidence: High
Category: visual
Projects affected: meta_analysis
Location: scripts/meta/plots.py:124
Description: Dataset palette is not colour-blind safe and studies differ by colour only. GSE295281 blue also means "down" in the volcano and heatmap.
Evidence: Machado-2009 simulation, CIELAB distance: deutan GSE178812 vs GSE325554 = 8; protan GSE295281 vs GSE236404 = 6 (30.6 normal).
Recommendation: Okabe-Ito colours plus one marker shape per dataset.

[VIS-107] Agent: figure-reviewer-raw-meta | Severity: Low | Confidence: High
Category: missing analysis
Projects affected: meta_analysis
Location: meta report, "Overlap between datasets"
Description: Pairwise overlap (10 pairs) is only a wide table; no figure shows observed vs expected, direction, or multi-set overlap. A Venn is unsuitable for 5 sets.
Evidence: scan.txt: the section has one figure (shared log2FC) and no overlap figure.
Recommendation: 5x5 pairwise heatmap (or UpSet) from results/pairwise_overlap.csv.

[VIS-108] Agent: figure-reviewer-raw-meta | Severity: Medium | Confidence: High
Category: visual
Projects affected: GSE236404, GSE267844 (shared: scripts/de/)
Location: scripts/de/report.py:147-148; scripts/de/02_differential_expression_limma.R:289-302; plots/sample_weights.png
Description: arrayWeights is off, yet both reports embed "Figure 5", a bar chart of all-ones, captioned "Sample weights used in the limma fit (arrayWeights; ... lower = less consistent with its group)". The image title says "arrayWeights off", contradicting the caption, and the figure carries no information.
Evidence: config.yaml `array_weights: false` in both; opened GSE236404 sample_weights.png (all bars 1.00).
Recommendation: Embed the figure only when `de.array_weights` is true.

[VIS-109] Agent: figure-reviewer-raw-meta | Severity: Medium | Confidence: High
Category: docs
Projects affected: all 6 DE projects (shared scripts/de/report.py)
Location: scripts/de/report.py:130-260
Description: No DE/enrichment figure caption names the contrast, n, or the significance/colour rule; a figure viewed or exported alone cannot be attributed (e.g. "Volcano plot: log2 fold change vs adjusted p-value."). The heatmap caption does not say how many genes. Raw-report captions also omit the AC-T vs saline colour key where the legend is absent.
Evidence: scan.txt, captions of all DE reports.
Recommendation: Build captions from trt, ref, group counts, sig_col/sig_cut.

[VIS-110] Agent: figure-reviewer-raw-meta | Severity: Low | Confidence: High
Category: reproducibility
Projects affected: all 8 (scripts/html_report.py), mainly 6 DE
Location: scripts/html_report.py:269-290
Description: PNGs are embedded at native size (up to 3900x5400 and 2700x7200) but shown at <= 860 px; DE reports are 13-18 MB and versioned in git; no lazy loading, zoom or link to the file.
Evidence: scan.txt; 33 report.html blobs = 388 MB uncompressed in history, pack 190 MB. PIL test: images 71 MB now, 61 MB at 1720 px, 27 MB at 1720 px + 256-colour palette.
Recommendation: Downscale/quantize inside Report.figure(); loading="lazy"; link to ../plots/.

[VIS-111] Agent: figure-reviewer-raw-meta | Severity: Low | Confidence: High
Category: visual
Projects affected: all 8 (scripts/html_report.py)
Location: scripts/html_report.py:290
Description: alt text of every image is the file name ("volcano.png"), useless for screen readers.
Evidence: scan.txt alt column.
Recommendation: Use the plain-text caption as alt.

[VIS-112] Agent: figure-reviewer-raw-meta | Severity: Low | Confidence: High
Category: interpretation
Projects affected: GSE267844 (shared scripts/de/report.py)
Location: scripts/de/report.py:256-268
Description: "STRING functional enrichment" shows only the method sentence, then nothing: no "no term at FDR < 0.05" message.
Evidence: enrichment_STRING_full.csv has only the header; report section ends after "Over-representation of the DEGs ...". 
Recommendation: Print an explicit null-result sentence.

[VIS-113] Agent: figure-reviewer-raw-meta | Severity: Low | Confidence: High
Category: visual
Projects affected: all 6 DE (shared report); raw
Location: scripts/de/report.py section order; reports
Description: Up to 29 figures with no summary figure; the narrative starts with density/boxplots and every secondary network plot has the same weight as the volcano (emaplot alone renders ~2300 px tall).
Evidence: scan.txt.
Recommendation: Summary panel first, secondary figures collapsed (panels.md).

[VIS-114] Agent: figure-reviewer-raw-meta | Severity: Cosmetic | Confidence: High
Category: visual
Projects affected: raw_reads_processing vs bulk_rna_seq_tximport
Location: scripts/raw/qc_plots.py:25-26; */config.yaml colors
Description: Same samples use different group colours and names in linked reports (Saline #2a78d6 / AC-T #eb6834 vs Saline #3399FF / ACT #CC0000). In the raw report blue also means "mapped" and "protein coding", orange "lncRNA".
Recommendation: One repository-wide control/treated pair.

[VIS-115] Agent: figure-reviewer-raw-meta | Severity: Cosmetic | Confidence: High
Category: visual
Projects affected: raw_reads_processing
Location: plots/*.png
Description: (a) adapter plot: "upper left" legend overlaps the Read 2 lines and text; (b) qc_reads_mapping does not show/mention on the figure the min_mapping_rate threshold; (c) correlation heatmap colour range starts at 0.98, exaggerating small differences, and samples are not clustered; (d) rRNA legend entry is invisible in count_composition (<0.15%); (e) detected_genes has no group median.
Evidence: images opened.
Recommendation: Move legend outside; annotate threshold in caption; median line.

[VIS-116] Agent: figure-reviewer-raw-meta | Severity: Cosmetic | Confidence: High
Category: visual
Projects affected: meta_analysis
Location: plots/meta_volcano.png, deg_counts.png, shared_degs_lfc.png
Description: "Shox2" label is clipped by the top edge next to the legend; "-log10 p" without saying nominal and no label on the threshold lines; only some meta DEGs labelled; deg_counts legend "up/down" without "in treated"; heatmap columns carry no drug/species and the colour bar floats far from the matrix.
Evidence: images opened.
Recommendation: ylim headroom / adjustText-like placement; richer tick labels.
