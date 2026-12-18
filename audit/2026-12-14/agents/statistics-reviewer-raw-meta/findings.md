# statistics-reviewer-raw-meta findings: raw processing, meta-analysis, cross-dataset questions

Scripts and outputs: m.py (weights), null.py (vectorised REML + permutations + simulations), sens.R (GSE295281 checks),
path.R -> gobp_nes.csv (GO BP fgsea on all six datasets). All in this folder. null.py and m.py run from
bulk-rna-seq/ (null.py) or meta_analysis/ (m.py). The vectorised REML matches results/meta_random_effects.csv
(99% of |log10 p| differences < 0.002; the largest estimate difference is 0.13, an isolated convergence case).

[SCI-101] Agent: statistics-reviewer-raw-meta | Severity: Critical | Confidence: High
Category: interpretation
Projects affected: meta_analysis (shared scripts/meta/meta_random_effects.R, report.py, plots.py)
Location: results/meta_random_effects.csv (meta_deg); scripts/meta/report.py "Random-effects meta-analysis" text
Description: The 29 "meta DEGs" are mostly not evidence of agreement between studies. (a) 22 of 29 are tested in only 2 datasets, 28 include GSE295281, which carries the largest weight in 21; in 24 one study has >= 50% of the weight (18 have >= 70%); 21 of 29 fail leave-one-out. (b) A permutation null that breaks the cross-study gene matching (each dataset's (log2FC, SE) pairs shuffled among genes of similar SE) gives on average 19 meta DEGs (up to 28 in 50 runs) against 29 observed: empirical false-replication rate about 65%, not 5%. The excess is real only for genes in all 5 datasets (3 observed vs 0.2 null; padj < 0.05: 151 vs 55) and there is none at k=2 beyond modest (22 vs 15). (c) Gene-level log2FC of the five studies are essentially uncorrelated (Spearman -0.13 to 0.06 for all pairs except GSE178812-GSE236404, 0.31); same sign in all 5 datasets: 7.5% of k=5 genes vs 6.3% expected for independent studies.
Evidence: m.py; null.py ("obs metaDEG by k [22, 3, 1, 3] null mean [14.7 3.3 0.8 0.2] null total 19.02 P(null>=obs) 0.02").
Recommendation: require k >= 3 (better: present k = n_all as primary) and a replication condition (same sign and nominal p < 0.05 in >= 2 studies, or LOO robust); report max study weight; add the permutation FDR to the report; rephrase the report ("small but consistent changes that no single study detected" is not supported: the three genes are k=2, two of them fail LOO).
Related: SCI-102, SCI-103

[SCI-102] Agent: statistics-reviewer-raw-meta | Severity: High | Confidence: High
Category: method
Projects affected: meta_analysis
Location: scripts/meta/meta_random_effects.R (fit_rma test="z"; BH over mixed k=2..5); meta_analysis/config.yaml min_datasets: 2; report.py robustness text
Description: The DEG call uses the REML z test with k=2-5. tau2 is not estimable at this k (tau2 = 0 in 66% of k=2 and 37% of k=5 genes; 83% of meta DEGs), and then the model is a fixed-effect inverse-variance average. When true heterogeneity exists the z test is anti-conservative: simulation with the observed SEs and tau = 0.1 gives type I error 6-11% at nominal 5% and 1.2-1.5% at nominal 0.1% (k=3,5). With Knapp-Hartung (plain or truncated/modified) NO gene survives BH (0 of 15,254), for REML and DL; DL-z gives 210 padj / 28 DEGs (estimator choice is unimportant; the test is what matters). The report says the z test "is the usual choice" and mentions the anti-conservatism only briefly.
Evidence: null.py output "REML p_hk padj<.05 0", "sim tau 0.1 k 5 type I z 0.106".
Recommendation: say plainly that no gene is significant under HKSJ; treat the z-based list as a ranking; or use a model that borrows tau2 across genes (empirical-Bayes prior on tau, e.g. bayesmeta with a half-normal prior, or metagen with a pooled tau) instead of per-gene REML.
Related: SCI-101

[SCI-103] Agent: statistics-reviewer-raw-meta | Severity: High | Confidence: High
Category: interpretation
Projects affected: meta_analysis, all DE reports (the shared "chemobrain" framing)
Location: meta_analysis report (no cross-dataset concordance beyond DEG overlap)
Description: The datasets do not show a shared transcriptomic signature, and at pathway level they split in two blocks. GO BP NES Spearman: GSE295281/178812/236404/267844 are weakly positive among themselves (0.09-0.38) and negative against GSE325554 and GSE216146 (-0.08 to -0.41), which correlate with each other (0.36). The two negative ones are the two pseudobulk datasets (Visium, scRNA), so platform/cell-capture (also n=2, weak Ctrl1; female cisplatin) cannot be separated from drug/time biology. Only 1 GO BP term is significant in the same direction in >= 4 datasets; 18 are significant in opposite directions in >= 2+2. The report never says the datasets may not measure one phenotype: design differs in drug (5), species (2), sex, age (9 wk to 10 mo), region (hippocampus, dentate gyrus, Visium hemisections), time after treatment (days to 6 months), library/quantification (tximport, counts, normalized, FPKM, pseudobulk).
Evidence: path.R output (gobp_nes.csv). Own fgsea run (GO BP, 15-500 genes, Wald/t statistic, mouse keys).
Recommendation: add a concordance section (gene-level and NES correlation matrices) BEFORE the pooled results; present a design table (dose, schedule, time to tissue, age, sex, region, platform); describe the pooled estimate as "average across heterogeneous chemotherapy exposures in rodent hippocampus", not a chemobrain signature.

[SCI-104] Agent: statistics-reviewer-raw-meta | Severity: Medium | Confidence: High
Category: method
Projects affected: meta_analysis
Location: scripts/meta/plots.py "pairwise overlap"; results/pairwise_overlap.csv
Description: (adds to code-reviewer hand-off) Direction is ignored, 10 tests are uncorrected, and DEG sets mix FDR and p<0.01 lists. GSE295281-GSE178812 is reported p = 0.039 although 3 of its 5 shared genes are discordant (Bonferroni 0.39). Direction-specific tests with BH over pairs x directions leave only GSE178812-GSE236404 down (4 genes, BH 0.005); GSE295281-GSE236404 down is 0.098, up 0.14. The universe (keys tested in both) is correct.
Evidence: directional hypergeometric on all_degs.csv/gene_map.csv.
Recommendation: up-up/down-down/discordant tests with BH, plus a threshold-free measure (Spearman/RRHO2).

[SCI-105] Agent: statistics-reviewer-raw-meta | Severity: Medium | Confidence: High
Category: method
Projects affected: meta_analysis (inputs from GSE236404, GSE267844)
Location: meta_random_effects.R (yi = log2FoldChange, sei = lfcSE, normal z)
Description: Effects are not the same estimand. limma uses difference of mean log2(x+1): for FPKM (GSE267844; 32% of genes have mean FPKM < 5) the +1 shrinks fold changes towards 0 strongly at low expression, with correspondingly small SE (and so high weight); DESeq2 gives unshrunk MLE log2FC. Limma SE are used with a normal z, ignoring df (median prior df 2.9 / 5.1): at p<0.001 the normal approximation of lfc/SE calls 139 genes in GSE267844 where moderated t calls 5 (137 vs 49 in GSE236404). The effect on the meta is moderate (SE adjusted to reproduce the t p-value: 29 -> 27 meta DEGs, padj 219 -> 187).
Evidence: null.py "t-adjusted limma SE"; limma logs (prior df).
Recommendation: inflate sei to match the t p-value (se = |lfc|/qnorm(p/2)); use a smaller pseudocount or cpm-like prior for FPKM, or a standardized effect (Hedges g) as sensitivity; note the unshrunk MLE choice.

[SCI-106] Agent: statistics-reviewer-raw-meta | Severity: Medium | Confidence: Medium (XO is inferred)
Category: data
Projects affected: raw_reads_processing, bulk_rna_seq_tximport, meta_analysis
Location: SRR33247678 (Saline, mouse 300); CLAUDE.md note "Check QC plots before excluding"
Description: The Xist-negative sample is not a male and not a label swap: it looks like a 39,X (XO) female, a known sporadic aneuploidy in C57BL/6 colonies. No Y genes (Ddx3y, Eif2s3y 0 TPM), and X-escapee dosage is that of a single X: Eif2s3x 0.63x of the other females (z -6.6), Kdm6a 0.74x (z -4.2), Kdm5c 0.75x (z -4.0), Ddx3x 0.78x. X monosomy has its own brain-expression and cognition effects; it is in the control group (n=6). Sensitivity: excluding it, DEGs 670 -> 649 with only 572 in common (15% of the list changes); Wald statistics r = 0.98.
Evidence: tpm_gene.tsv ratios; sens.R.
Recommendation: document as probable XO, decide on exclusion with the user, report both versions (the CLAUDE.md note already asks for that; no report does).
Related: data-auditor profile

[SCI-107] Agent: statistics-reviewer-raw-meta | Severity: Medium | Confidence: High
Category: decision to reconsider
Projects affected: meta_analysis
Location: meta_analysis/config.yaml datasets; CLAUDE.md "not GSE216146 yet"
Description: There are no written inclusion/exclusion criteria (species, region, time window, minimum n, data type, QC). GSE216146 is left out for timing only, while GSE325554 (n=2+2, no convincing signal, weak Ctrl1) is in. Including GSE216146 (same genes) changes the list from 29 to 21 meta DEGs (all 21 among the 29), so the conclusion depends on the inclusion set. The studies without FDR signal (236404, 267844, 325554) SHOULD stay in the pooled model (dropping them would bias the estimate), but their p<0.01 lists should not be counted as evidence in overlap results.
Evidence: null.py "with 216146 ... metaDEG 21 kept of 29 21".
Recommendation: pre-specify criteria in config/report, add GSE216146, run leave-one-dataset-out for the whole list, not only per gene.

[SCI-108] Agent: statistics-reviewer-raw-meta | Severity: Low | Confidence: High
Category: docs
Projects affected: raw_reads_processing, bulk_rna_seq_tximport (report)
Location: raw_reads_processing Snakefile salmon_index/salmon_quant; reports
Description: No trimming and no decoys are acceptable here but not justified/quantified in the report. Read 2 PolyG reads (3-6%, VIS-101) are whole-G reads that simply fail to map (mapping 91.6-93.5% of all pairs); only base 101 of Read 2 has Q ~2; Salmon selective alignment tolerates this, trimming would not change results materially. Without decoys some intronic/intergenic reads can be assigned to transcripts (mostly low-expressed genes). Independent check against the authors' count matrix (same labels): Wald statistics Spearman 0.91, log2FC Pearson 0.69 (0.83 for baseMean > 50), authors' matrix 368 DEGs vs 670 here, 305 shared, all same direction. The larger DEG count is not explained by tximport length offsets (726 without them). Cause of the difference not established.
Evidence: sens.R; FastQC per-base quality.
Recommendation: state the decoy limitation and no-trimming rationale in the report; add the comparison with the deposited matrix as a QC step. tximport use (countsFromAbundance = "no" + DESeqDataSetFromTximport) is correct.

[SCI-109] Agent: statistics-reviewer-raw-meta | Severity: Low | Confidence: High
Category: decision to reconsider
Projects affected: meta_analysis
Location: CLAUDE.md "Remaining meta-analysis steps" 3-5
Description: Assessment of the planned steps. Step 3 (Stouffer/RankProd): signed Stouffer on p-values ignores effect size and, weighted by sqrt(n), has the same single-study dominance; useful only as sensitivity, and should be combined with a replication requirement (partial conjunction r >= 2). Step 4 (Spearman + RRHO2): right and should come FIRST (it shows near-zero gene-level concordance, SCI-101). Step 5 (GSEA on meta z): the meta z is mainly a GSE295281-weighted average (Spearman of meta z with dataset z: 0.66 for 295281, 0.57/0.55 for 178812/236404, -0.02 for 325554), so it will mostly restate the larger studies; meta-analyse per-dataset NES/gene-set statistics instead.
Evidence: correlations computed from meta_random_effects.csv.
Recommendation: reorder 4 -> pathway-level meta -> 3; replace step 5.
