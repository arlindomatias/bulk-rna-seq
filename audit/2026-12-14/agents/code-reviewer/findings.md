# code-reviewer (Code & Pipeline) findings

[COD-001] Agent: code-reviewer | Severity: Critical | Confidence: High
Category: bug
Projects affected: GSE236404 (shared scripts de/03_enrichment.R + all 6 Snakefiles can hit it)
Location: scripts/de/03_enrichment.R:318-323 (also 68-216, 269-276, 343); */Snakefile rule enrichment (plots not declared as outputs)
Description: The GSE236404 report shows Reactome and WikiPathways dot plots that do not come from the current results. They are leftovers of an earlier run (most likely the discarded arrayWeights run). Plots made by 03 are not Snakemake outputs and are never deleted; when the current run has no terms the script only skips, and report.py embeds any existing file (optional=True).
Evidence: results/enrichment_STRING_full.csv has 0 rows of category RCTM or WikiPathways; logs/enrichment.log: "No significant terms for RCTM; skipping plot." / "...WikiPathways; skipping plot."; plots/reactome.png and wikipathways.png mtime 2026-11-19 02:33, top_table.csv 05:35, enrichment_combined.png 05:38; reports/report.html contains alt="reactome.png" and alt="wikipathways.png". reactome.png shows ribosome/translation sets with 60-80 genes and FDR ~1e-5 (current DEG list: 169 genes, no Reactome term at all). Both PNGs are git-tracked (commit 76370ea).
Recommendation: delete the two PNGs, rebuild the report; in 03 unlink every optional plot at start (or declare them as outputs with placeholders); check published page.

[COD-002] Agent: code-reviewer | Severity: High | Confidence: High
Category: bug
Projects affected: all 6 (shared de/03)
Location: scripts/de/03_enrichment.R:280-283; results/edges_PPI.csv; report.py:249-253
Description: Every PPI edge is written twice (STRINGdb get_interactions returns duplicated rows), so all reported edge counts are exactly doubled and Cytoscape tables have duplicate edges.
Evidence: unique unordered (from,to) pairs vs rows: TX 235/470, 178 11/22, 216 493/986, 236 42/84, 267 3/6, 325 1/2. Reports print 470, 22, 986, 84...; GSE216146 README "986 edges", GSE236404 README and CLAUDE.md "84 edges".
Recommendation: unique()/distinct on the sorted pair before writing; rerun enrichment + report; fix docs.

[COD-003] Agent: code-reviewer | Severity: High | Confidence: High
Category: reproducibility
Projects affected: all 6
Location: */Snakefile rules prepare/differential/enrichment (no config params or config.yaml input); scripts read snakemake@config
Description: Changing analysis settings in config.yaml does not rerun the analysis, only the report. report.py then applies the new padj/lfc to the old top_table and GSEA/STRING results (mixed, internally inconsistent report). Also edits to the sourced scripts/de/00_common.R (deg_criterion, build_coldata) are invisible to Snakemake's code trigger (inference, confidence Medium for this part).
Evidence: `snakemake -n --use-conda --configfile alt_config.yaml` in bulk_rna_seq_tximport with padj 0.01, lfc 1.0, exclude_samples [SRR33247678], string_score 400 -> "Job stats: report 1" only (reason: params changed). Scratch file code-reviewer/alt_config.yaml.
Recommendation: pass the relevant config sections as params of prepare/differential/enrichment (or config.yaml as input), and 00_common.R as an input.

[COD-004] Agent: code-reviewer | Severity: High | Confidence: High
Category: interpretation
Projects affected: all 6 (shared report.py, 02 scripts)
Location: scripts/de/report.py:181-184; 02_deseq:200-207; 02_limma:227-233
Description: The report section "P-value diagnostics" says a well-behaved test gives a flat p-value histogram and captions fdr_histogram.png "Histogram of p-values", but the plot is the histogram of adjusted p-values (aes(x = padj)). BH-adjusted p-values are not flat under the null (they pile up near 1), so readers cannot diagnose calibration and may draw wrong conclusions.
Evidence: code `ggplot(tt, aes(x = padj))`, title "FDR distribution", vs caption/text.
Recommendation: plot raw pvalue.

[COD-005] Agent: code-reviewer | Severity: Medium | Confidence: High
Category: reproducibility
Projects affected: all 6
Location: scripts/de/03_enrichment.R:52 (seed = TRUE)
Description: config `seed` does not control the GSEA permutations. DOSE 4.4.0 GSEA_fgsea runs `if (seed) set.seed(.Random.seed)`, which seeds with the first element of .Random.seed (the RNG-kind code 10403), a constant whatever the config says. Results are reproducible, but the documented claim ("seed: 123 from config") is false and a seed-sensitivity check through config would do nothing.
Evidence: printed DOSE function; test: set.seed(123); set.seed(.Random.seed) == set.seed(999); set.seed(.Random.seed) == set.seed(10403).
Recommendation: seed = FALSE and set.seed(cfg$seed) immediately before gseGO and GSEA.

[COD-006] Agent: code-reviewer | Severity: Medium | Confidence: High
Category: data
Projects affected: GSE178812, meta_analysis
Location: scripts/de/01_prepare_geo.R:23-63; GSE178812 results/top_table.csv
Description: 22 gene symbols of the GEO xlsx are Excel date serials (Septin and March families, e.g. 44442 = 3-Sep). They stay as numbers, so they are missing from GO/KEGG GSEA, STRING and the meta-analysis. None is currently significant (min padj 0.63), but several are highly expressed (baseMean up to 21,668).
Evidence: code-reviewer/x.py: SYMBOL matching ^4\d{4}$ -> 22 rows with dates 2021-03-01..2021-09-15 equivalents.
Recommendation: convert serials back to Septin*/Marchf* in 01_prepare_geo.R and document.

[COD-007] Agent: code-reviewer | Severity: Medium | Confidence: High
Category: method
Projects affected: GSE178812, GSE216146 (SYMBOL projects)
Location: scripts/de/03_enrichment.R:46-57,144
Description: Outdated symbols are not alias-mapped for GO/KEGG (the meta-analysis does it, enrichment does not), so they are silently outside every gene set.
Evidence: code-reviewer/al.R: 178: 956 symbols not current in org.Mm (884 recoverable as alias, 22 of them in the top 500 |stat|, 1 DEG); 216: 747 not current (430 recoverable), 35 of 723 DEGs.
Recommendation: reuse the alias logic of gene_map.R in the prepare/enrichment step.

[COD-008] Agent: code-reviewer | Severity: Medium | Confidence: High
Category: bug
Projects affected: meta_analysis
Location: scripts/meta/collect_degs.R:74-96
Description: If any dataset has zero DEGs the rule crashes: ifelse() on zero-length input returns logical(0), which bind_rows cannot combine with character (direction, symbol). GSE325554 has only 4 DEGs.
Evidence: code-reviewer/e.R: "Can't combine `..1$direction` <character> and `..2$direction` <logical>."
Recommendation: dplyr::if_else or return NULL for empty sets.

[COD-009] Agent: code-reviewer | Severity: Medium | Confidence: High
Category: reproducibility
Projects affected: GSE325554, GSE216146 (also GEO download projects)
Location: GSE325554/Snakefile rule prepare (no input:); config input.raw_url
Description: No rule downloads the raw files of GSE325554 (raw_url is never read) or the matrix/genes/cells of GSE216146; manual, undocumented-in-workflow step. GSE325554 prepare declares no input, so changed/replaced raw files never trigger a rerun. Downloads in GSE178812/236404/267844 happen inside scripts, are not declared, have no checksum.
Evidence: grep of raw_url: only config.yaml; diff of the 216 and 325 Snakefiles.
Recommendation: download rules (curl + checksum) and declare the raw files as inputs.

[COD-010] Low | High | bug/docs | all 6 | report.py:90,103,58: "v12.0", "score >= 700", fitType "local", GSEA padj<0.05 hard-coded instead of config (would misreport if config changes).
[COD-011] Low | High | docs | Snakefile report params (all 6), raw/report.py:~95-175 | numbers/claims typed in prose against the "computed from tables" rule (Xist 15 vs 14,000-25,000; "14-20 million"; "Q30 ... last cycle of read 2"; "No sample is a clear outlier"; per-tile "every file"). Checked true today: Xist values, Q<30 only at position 100-101 of read 2, per-tile FAIL 22/22.
[COD-012] Low | High | method/docs | all 6 | 03:50-51: GSEA_*_full.csv contain only p.adjust<=0.05 sets (pvalueCutoff), despite the "_full" name; non-significant results are lost (matters for cross-study GSEA comparison).
[COD-013] Low | High | docs | config | input.raw_url and visium.region never read; de.method does not choose the DE script; meta config duplicates gene_id_type/orgdb/species of the projects.
[COD-014] Low | High | method | meta | gene_map.R:41 reads is_high_confidence but never filters: 1,357 of 12,437 rat one2one pairs used are low confidence; no current meta DEG affected.
[COD-015] Low | Medium | interpretation | all 6 | 03:270-274: plot_network(add_summary=TRUE) prints a PPI-enrichment p-value on rede_PPI.png computed against the whole-genome background (set_background is called later, line 291), unlike the stated "all tested genes" background.
[COD-016] Low | High | method | meta, all 6 | GSEA/STRING annotation snapshots (KEGG cache date, org.db) are only in logs, not in results/report; delete-and-rerun drifts silently.
[COD-017] Low | Medium (not executed) | bug | edge cases: plots.py empty shared-DEG matrix -> imshow error; DS_COLORS has 6 entries (7th dataset -> KeyError); 01_prepare_visium: a marker with zero variance in a section gives NaN scores/NA keys; 02 marker plot errors if no marker passes the filter; collect/scrna composition plot NA level if a sample is in exclude_samples; 03 with an empty STRING enrichment response would fail at filter(category...).
[COD-018] Low | High | method | raw | raw/qc_plots.py:22-23 and raw/report.py hard-code groups Saline/AC-T and study text, against the dataset-agnostic rule.
[COD-019] Cosmetic | High | visual | DE | MA plot coord_cartesian(ylim=c(-3,3)) hides points without notice (TX 2, 216 6, 325 7, 267 1).
