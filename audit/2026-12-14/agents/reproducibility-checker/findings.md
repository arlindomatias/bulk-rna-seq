# reproducibility-checker (REP) findings

[REP-001] Agent: reproducibility-checker | Severity: High | Confidence: High
Category: bug
Projects affected: GSE236404 (cause is in shared scripts/de/03_enrichment.R and report.py: all 6 DE projects exposed)
Location: analysis_from_geo_data/GSE236404/plots/{reactome,wikipathways}.png; scripts/de/03_enrichment.R:36-39, 318-324; scripts/de/report.py (optional=True figures, pathview glob)
Description: The published GSE236404 report shows Reactome and WikiPathways figures left over from an earlier, different analysis. The current run has no significant Reactome/WikiPathways term; the script only skips writing the PNG and never deletes the old one, and report.py embeds whatever exists. The Reactome figure lists translation/ribosome/respiratory-chain terms with up to ~80 genes at gene ratio ~0.08 (implies ~1,000 input genes; the current list has 163 mapped), consistent with the rejected arrayWeights run (2,974 genes).
Evidence: ls --time-style: reactome.png and wikipathways.png 2026-11-19 02:33:22; enrichment_STRING_full.csv 05:38:35. logs/enrichment.log: "No significant terms for RCTM; skipping plot. / No significant terms for WikiPathways; skipping plot." results/enrichment_STRING_full.csv (fdr<0.05) categories: Process, PMID, Component, Keyword, KEGG, Function, COMPARTMENTS, NetworkNeighborAL, TISSUES only. md5 of embedded report images equals the files on disk.
Recommendation: unlink all optional figures (and plots/pathview/*) at the start of 03_enrichment.R; delete the two PNGs, rebuild and commit the report; show "no significant terms" text instead.
Related: REP-004

[REP-002] Agent: reproducibility-checker | Severity: High | Confidence: High
Category: reproducibility
Projects affected: raw_reads_processing (then bulk_rna_seq_tximport and meta_analysis downstream)
Location: raw_reads_processing/.snakemake metadata vs envs/{salmon,sratools}.yaml (edited in bc3547e)
Description: A plain dry-run (the command documented in CLAUDE.md/README) schedules the whole pipeline: 73 jobs including 11 SRA downloads, index build, 11 fasterq-dump, FastQC, Salmon and tximport. Env YAMLs got a `name:` line / translated comment after the outputs were produced. With --rerun-triggers mtime only `report` + `all` run.
Evidence: dryrun_raw_reads_processing.txt: total 73; 12x "reason: Software environment definition has changed since last execution" (download_sra, salmon_index); mtime section: total 2. Recorded salmon env in metadata is the old Portuguese-comment version.
Recommendation: decide deliberately: record the current env state (e.g. snakemake --cleanup-metadata/--touch by the user) or document that raw must be run with --rerun-triggers mtime.
Related: REP-003

[REP-003] Agent: reproducibility-checker | Severity: Low | Confidence: High
Category: reproducibility
Projects: raw_reads_processing
Location: raw_reads_processing/reports/report.html; scripts/html_report.py
Description: Report is older than html_report.py (changed in 5795c25), so it reruns with either trigger set ("Updated input files: ../scripts/html_report.py"). Change only affects multi-file session info, so content should be unchanged. Also 6 jobs (fasterq_dump, multiqc, tx2gene, tximport) have no provenance metadata; kegg_annotation has none in bulk_rna_seq_tximport, GSE267844, GSE325554.
Evidence: dryrun_*.txt. Other 7 projects: "Nothing to be done" with both trigger sets.
Recommendation: rebuild the raw report and commit.

[REP-004] Agent: reproducibility-checker | Severity: Medium | Confidence: High
Category: reproducibility
Projects: all 6 DE projects (shared scripts/de)
Location: */Snakefile rule enrichment / report
Description: The enrichment figures (dotplot, ridge, emaplot, cnet, gsea, KEGG equivalents, rede_PPI, enrichment_combined, reactome, wikipathways, pathview maps) are not declared outputs nor report inputs; save_plot() swallows errors and report.py uses optional=True. A deleted/failed figure is silently missing and a stale one is silently kept, against the repo convention "report takes the plots it embeds as inputs".
Evidence: Snakefile enrichment outputs list only tables + sessionInfo; report input plots= filtered from rules.differential.output only.
Recommendation: declare always-produced figures as outputs; clean optional ones at script start.
Related: REP-001

[REP-005] Agent: reproducibility-checker | Severity: Medium | Confidence: High
Category: reproducibility
Projects: all 8
Location: */envs/
Description: 12 environment files have no pin lock: envs/report.yaml in all 8 projects and qc, salmon, sratools, tximport in raw_reads_processing (with report: 5 unpinned there). python/pandas/numpy are only minor-pinned; r-readr, r-jsonlite, r-base=4.5 loose. R yaml files leave almost everything unpinned (lock covers it) and rna-seq/limma list r-ggtangle twice. Python versions of the report env are recorded nowhere (no session info).
Evidence: env.py / shell loop: "pin NO". All existing locks agree with their yaml and with sessionInfo*.txt (128/41/31 packages, 0 mismatches); copies are byte-identical.
Recommendation: add <name>.linux-64.pin.txt for report and raw envs.

[REP-006] Agent: reproducibility-checker | Severity: Medium | Confidence: High
Category: reproducibility
Projects: GSE216146, GSE325554 (URLs); all (checksums/dates)
Location: GSE216146/config.yaml input; GSE325554/config.yaml input.raw_url
Description: $DATA inputs were fetched by hand: GSE216146 has no URL at all for matrix/genes/cell table; GSE325554 has a raw_url no rule uses (download + extraction undocumented as a step). No checksum or download date for any GEO, SRA-derived or GENCODE input (transcriptome only gzip -t; ENA md5 in samples.tsv unused). Reports name accessions but not file checksum/date. A fresh clone cannot run these two projects end to end.
Recommendation: download rules (or a documented command) + md5 table in config, printed in the report.

[REP-007] Agent: reproducibility-checker | Severity: Medium | Confidence: High
Category: reproducibility
Projects: 6 DE projects
Location: scripts/de/03_enrichment.R (KEGG message ~l.160; STRINGdb l.248; string_db$get_enrichment / plot_network)
Description: Annotation snapshots and determinism are not recorded/controlled. KEGG download date (2026-11-12/14/19/21) only reaches git-ignored logs, no report states it; tximport, GSE267844, GSE325554 caches were copied (no kegg_annotation log). STRING enrichment table and network image come live from the STRING server (not cached), pathview fetches KGML/PNG online; reports embed today's date; ggrepel positions vary (noted in CLAUDE.md). A rerun is therefore not byte-identical and a fresh clone may get different KEGG/STRING results. Seeds themselves are set from config (seed: 123 in 6 configs, set.seed in 00_common.R, GSEA seed=TRUE): OK.
Evidence: grep "KEGG annotation:" in reports: 0 hits; logs/enrichment.log contains the dates; cache listing.
Recommendation: write KEGG download date/md5 and STRING access date into results/ and show them in the report.

[REP-008] Agent: reproducibility-checker | Severity: Low | Confidence: High
Category: docs
Projects: repo-wide
Description/Evidence (stale or wrong statements; counts themselves are correct):
- CLAUDE.md:43 "A change in scripts/de/ affects both DE projects" (6); meta notes "three DE projects".
- README.md "Shared methods": says only GSE236404 uses limma (GSE267844 too); "KEGG mmu", "Wald statistic", "STRING Mus musculus 10090" while rat projects use rno/10116/moderated t; filtering k listed for 2 of 6; "Requirements" lists only 3 locks; "Each has its own ... README" but raw_reads_processing has no README.
- meta_analysis/README.md: "treatments differ (AC-T vs doxorubicin)" (also docetaxel, paclitaxel); "2-3 studies" (2-5).
- GSE178812/README.md: "R (>= 4.0)"; tree omits reports detail; hot-linked screenshots (github user-attachments) predate the unified pipeline (to confirm).
- bulk_rna_seq_tximport/README.md compares only with GSE178812.

[REP-009] Agent: reproducibility-checker | Severity: Low | Confidence: High
Category: docs
Projects: all DE reports
Description: DE reports do not link downstream to meta_analysis (convention: upstream/downstream links). GSE178812, GSE236404, GSE267844, GSE216146 reports have no report link at all; tximport links only upstream. All existing links resolve.
Evidence: struct.py href list.

[REP-010] Agent: reproducibility-checker | Severity: Low | Confidence: High
Category: reproducibility
Projects: raw_reads_processing
Location: raw_reads_processing/logs/ (79 tracked files, 193 KB); .gitignore
Description: Run logs are versioned (other projects ignore logs/) and contain local user name, host name and absolute paths; published report.html files also contain /home/<user> paths (sessionInfo BLAS path).
Evidence: git ls-files raw_reads_processing/logs | wc -l = 79. No credentials found.
Recommendation: ignore logs/ and untrack; optionally strip paths from sessionInfo.

[REP-011] Agent: reproducibility-checker | Severity: Low | Confidence: High
Category: reproducibility
Projects: meta_analysis
Location: meta_analysis/Snakefile rule report
Description: scripts/meta/report.py is not listed in the report inputs (DE and raw do list theirs), so with the recommended --rerun-triggers mtime an edit to it is not detected.

[REP-012] Agent: reproducibility-checker | Severity: Low | Confidence: High
Category: docs
Projects: raw, DE (hard-coded values/claims in report prose)
Location: scripts/raw/report.py:~90-100,159; DE Snakefile params (design/notes)
Description: Convention says numbers come from tables. Hard-coded: "Q30", "drops only at the last cycle of read 2", "fail mostly in read 2", "No sample is a clear outlier"; tximport notes "Xist 15 counts vs 14,000-25,000" (currently correct: 15 vs 14.5-25k); GSE236404 "14-20 million".

[REP-013] Agent: reproducibility-checker | Severity: Cosmetic | Confidence: High
Category: visual
Projects: GSE236404, GSE267844, meta
Description: (a) limma reports show a "Sample weights (arrayWeights)" bar chart where every bar is 1 (weights off) with a caption implying weights were used; (b) GSE267844 "STRING functional enrichment" section is empty with no "no terms" statement; (c) meta report: "GSE236404, GSE267844 has no gene" grammar.

[REP-014] Agent: reproducibility-checker | Severity: Cosmetic | Confidence: High
Category: reproducibility
Description: Stray ignored files: GSE178812/.RData (49 bytes) and .Rhistory (512 lines, never tracked, no home paths or credential keywords), bulk_rna_seq_tximport/logs_run.txt (old path). Tracked files >5 MB: six report.html (13-18 MB), raw data/tx2gene.tsv (9.4 MB), GSE267844 xlsx, meta_random_effects.csv, gene_map.csv, length_gene.tsv; .git is 318 MB and grows with every report rebuild.
