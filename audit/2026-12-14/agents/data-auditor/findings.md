# data-auditor findings (Data & Metadata)

[DAT-001] Agent: data-auditor | Severity: High | Confidence: High
Category: data
Projects affected: GSE178812 (scripts/de/01_prepare_geo.R, shared reader), meta_analysis
Location: analysis_from_geo_data/GSE178812/data/GSE178812_Doxo-counts.xlsx col 1; scripts/de/01_prepare_geo.R (counts_raw <- read_excel; `!duplicated(SYMBOL)`); results/top_table.csv, normalized_counts.csv
Description: The deposited table is Excel date-corrupted: 27 rows (Sept1–15, March1–11, Marc1/2) are stored as dates and enter the pipeline as serial numbers ("44256"…"44454"). 22 of them pass the filter and are published as gene names. The "2 duplicated symbols (first occurrence kept)" in prepare.log are March1/Marc1 and March2/Marc2 collapsed to the same date; for 2021-03-01 the row kept has mean count 5 and the dropped one 1,206. The 22 genes have no Entrez/Ensembl ID, so they are missing from GO/KEGG GSEA, STRING and the meta-analysis (map_status no_ensembl). Includes highly expressed synaptic septins (e.g. "44442" baseMean 21,668 = Sept3).
Evidence: audit/data-auditor/GSE178812_excel_dates.tsv; `pd.read_excel` gives 27 datetime values in column 1; gene_map.csv has 22 GSE178812 rows with 5-digit gene_id. None of them is a DEG (min p = 0.083), so the DEG list is unaffected.
Recommendation: map date serials back (month/day -> Septin/Marchf/Marc) before de-duplication; Marc1/March1 collisions need a rule by row order/expression; report the number recovered.
Related: DAT-005

[DAT-002] Agent: data-auditor | Severity: High | Confidence: High
Category: bug
Projects affected: bulk_rna_seq_tximport, GSE178812, GSE236404, GSE267844, GSE325554, GSE216146 (shared scripts/de/03_enrichment.R, report.py)
Location: scripts/de/03_enrichment.R:280-283; scripts/de/report.py:249-252; results/edges_PPI.csv
Description: STRINGdb get_interactions returns every interaction twice and the script writes them unchanged. Every edge in all six edges_PPI.csv files is duplicated, and every report states twice the real number of edges.
Evidence: (rows, exact duplicate from/to pairs): tximport (470, 235), GSE178812 (22, 11), GSE236404 (84, 42), GSE267844 (6, 3), GSE325554 (2, 1), GSE216146 (986, 493). Report text e.g. "8 of them with at least one interaction (22 edges…)": real number 11. CLAUDE.md also quotes 22 and 84.
Recommendation: unique() the edges (unordered pair) before writing; rebuild reports.

[DAT-003] Agent: data-auditor | Severity: High | Confidence: Medium
Category: interpretation
Projects affected: GSE236404 (and its contribution to meta_analysis)
Location: analysis_from_geo_data/GSE236404 report GSEA section ("ribosome and OXPHOS down"), results/GSEA_*; CLAUDE.md GSE236404 note
Description: The dominant axis of variation (PC1, 30%) is the mitochondrial transcript share (RNA quality/composition), which differs between groups (DOX 8.5% vs VEH 11.9%, p = 0.068). Average ribosomal-protein and nuclear OXPHOS expression follow it closely, so the headline GSEA result (ribosome/OXPHOS down in DOX) is confounded with this technical factor. The report does not mention mitochondrial share.
Evidence: r(PC1, mt%) = -0.82 (p 3.4e-5); r(mean RP expression, mt%) = 0.84; r(nuclear OXPHOS, mt%) = 0.79; group means of RP score DOX -0.151 / VEH 0.121 (python on results/log2_normalized_counts.csv + deposited table, Mt-* genes).
Recommendation: statistical reviewer to test limma with mt share as covariate (or SVA) and rerun GSEA; at minimum add the caveat and show PCA coloured by mt%. Likely explains the arrayWeights behaviour recorded in CLAUDE.md.

[DAT-004] Agent: data-auditor | Severity: High | Confidence: Medium
Category: interpretation
Projects affected: GSE216146
Location: analysis_from_geo_data/GSE216146 report (GSEA / STRING sections); results/cell_composition.csv
Description: The top GSEA/STRING result in CIS (blood vessel development, angiogenesis) matches a shift in cell composition: endothelial cells are 11.6% of used cells in CIS vs 7.2% in PBS (1.6x, log2 0.69), and pan-endothelial markers move by the same amount (Pecam1 0.56, Cldn5 0.65, Flt1 0.68, Cdh5 0.64, Kdr 0.58); Col1a1/Dcn follow fibroblasts (0.1 -> 0.8%). The report only says generically that composition changes appear as DE.
Evidence: cell_composition.csv recomputed without excluded types; top_table.csv.
Recommendation: state this next to the enrichment results; check with a per-cell-type pseudobulk (at least endothelial) or composition covariate. Vwf (2.27) exceeds the composition effect and may be real.

[DAT-005] Agent: data-auditor | Severity: Medium | Confidence: High
Category: method
Projects affected: GSE178812, GSE216146 (shared scripts/de/03_enrichment.R, gene_id_type SYMBOL)
Location: scripts/de/03_enrichment.R:144-147 (bitr) and GO GSEA keyType SYMBOL
Description: Outdated symbols are not updated before enrichment, although gene_map.R already does this for the meta-analysis. 956 (GSE178812) and 747 (GSE216146) tested genes have no current SYMBOL; 860 and 411 are recoverable by a unique alias. They drop from GO/KEGG GSEA, including DEGs: Ctgf (GSE178812); 21 of 35 unmapped GSE216146 DEGs (Hist1* -> H1f4/H4c3…, Sept2, Arntl, Fam57b…).
Evidence: audit/data-auditor/map.R output; logs: "Genes with Entrez ID for KEGG: 14183 of 15139" / "14042 of 14789".
Recommendation: share the alias mapping in 00_common.R and use it in the prepare step.
Related: DAT-001

[DAT-006] Agent: data-auditor | Severity: Medium | Confidence: High (observation) / Medium (cause)
Category: data
Projects affected: GSE178812 (meta_analysis: GSE178812 effects)
Location: results/top_table.csv rows 1-2; data/counts.csv
Description: The two most significant DEGs, Rn45s and Mir6236, are rRNA-derived; they are 2.5x higher in all three VEH than in all three CHEM libraries (poly-A protocol), a sign of a processing/RNA-quality difference aligned with group. The report lists them as top down-regulated genes without caveat.
Evidence: CPM Rn45s VEH 1818/2220/1614 vs CHEM 709/649/868; Mir6236 60/73/57 vs 25/20/31.
Recommendation: flag or remove rRNA features (and say so); discuss possible batch.

[DAT-007] Agent: data-auditor | Severity: Medium | Confidence: High
Category: data
Projects affected: GSE178812
Location: data/counts.csv; plots/report
Description: Choroid-plexus contamination varies by two orders of magnitude between samples (Ttr 35–56 CPM in three, 1,933–4,745 in DOX_SH2, DOX_1, DOX_3; same for Enpp2, Kl, Folr1). Not detected or mentioned (the same problem was handled explicitly in GSE216146). It inflates variance for n = 3.
Evidence: CPM table from data/counts.csv.
Recommendation: add a QC marker plot (Ttr, Enpp2, Folr1) and a note; consider a sensitivity analysis.

[DAT-008] Agent: data-auditor | Severity: Low | Confidence: High
Category: bug
Projects affected: meta_analysis
Location: scripts/meta/gene_map.R; results/meta_random_effects.csv
Description: 10 mouse symbols appear as two separate meta genes (rat ortholog IDs from Compara 104 point to a different/retired mouse Ensembl ID than the mouse datasets), e.g. Rps18, Cdc34, Fdps, Tmsb10, Anapc15, Bet1l, Sec61b: one row with k=3 (mouse) and one with k=2 (rat) instead of k=5.
Evidence: duplicated key_symbol in meta_random_effects.csv.
Recommendation: reconcile ortholog keys by symbol when the Compara mouse ID is not in any mouse table.

[DAT-009] Agent: data-auditor | Severity: Low | Confidence: High
Category: docs
Projects affected: GSE267844, GSE325554
Location: GSE267844/config.yaml:18, README.md:50, CLAUDE.md ("rn6-era"); GSE325554/config.yaml `marker_genes: []  # sex not reported`; reports
Description: GEO states GSE267844 was processed on mRatBN7.2 (Ensembl 110), not rn6 (1,369 IDs >= ENSRNOG…060000, only 185 of them get a 1:1 ortholog). GEO states GSE325554 mice are male, 9–10 months, batch 7/29/2021: the config says sex is not reported and the report omits sex. GSE267844 and GSE178812 samples are male by Y-gene expression (not reported anywhere) — relevant to the meta-analysis, which mixes female (GSE295281, GSE216146) and male datasets (GSE178812, GSE236404, GSE267844, GSE325554).
Recommendation: correct the docs; add a sex column/note per dataset to the meta report (sex confounded with treatment type: the only female dataset in the meta-analysis is AC-T).

[DAT-010] Agent: data-auditor | Severity: Low | Confidence: Low (to confirm)
Category: docs
Projects affected: GSE216146
Location: config.yaml scrna comment, README.md:24, report ("Replicate 1 … one mouse")
Description: The GEO extract protocol, identical for all 12 samples including D20, says four hippocampi from two animals were pooled; the project states D20 samples are single mice.
Evidence: GSE216146 SOFT !Sample_extract_protocol_ch1.
Recommendation: cite the source of the one-mouse statement (paper methods) or correct it.

[DAT-011] Agent: data-auditor | Severity: Low | Confidence: High
Category: data
Projects affected: GSE236404
Location: scripts/de/01_prepare_geo_normalized.R (rowsum by gene_id)
Description: 20 genes have two rows that are identical in all 18 samples; summing doubles their values. Effect on log2FC is negligible; README/report do not say what the 6,102 summed rows are (look like transcript-level rows).
Evidence: e.duplicated(['gene_id']+samples) -> 20 rows (Macf1, Cabin1, Kmt2e, Zeb2…).
Recommendation: drop exact duplicates before summing.

[DAT-012] Agent: data-auditor | Severity: Low | Confidence: High
Category: data
Projects affected: GSE216146
Location: data/pseudobulk_counts.csv; config comment/CLAUDE.md "49 scanpy -1 duplicates"
Description: The gene list has 134 "-1" suffixed duplicate symbols (4 pairs both tested); the suffixed copy never maps to Entrez/GO. CLAUDE.md says 49.
Evidence: genes.tsv.gz str.endswith('-1').sum() = 134.

[DAT-013] Agent: data-auditor | Severity: Low | Confidence: Medium
Category: method
Projects affected: GSE267844
Location: scripts/de/02_differential_expression_limma.R (log2(FPKM+1), no between-sample normalization)
Description: Mito genes are 24–34% of FPKM and unequal between samples; median-ratio factors on tested genes are 0.954–1.037, not corrected. Small relative to the n=3 noise.
Recommendation: consider quantile/TMM-like normalization or note it.
