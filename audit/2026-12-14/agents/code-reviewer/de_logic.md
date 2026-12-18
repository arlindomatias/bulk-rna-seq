# code-reviewer hand-off: DE / enrichment / meta logic as implemented

## Sample table and design (scripts/de/00_common.R)
- group = factor(labels[condition], levels = c(reference, treatment)); rows with NA group dropped; arranged by group, sample_id; exclude_samples removed. Character covariates -> factor.
- design = ~ <covariates...> + group. Only 216 has a covariate (batch). Positive log2FC = treatment vs reference.

## DESeq2 (02_differential_expression_and_qc.R; TX, 178, 216, 325)
- Objects: TX = DESeqDataSetFromTximport (countsFromAbundance="no", length offsets); others FromMatrix (integer counts; 178 = GEO xlsx, duplicated symbols: first kept; 216 = sum of cells per sample minus Choroid Plexus/Ependymal; 325 = sum of selected Visium spots).
- Filter before fit: rowSums(counts(dds) >= min_count) >= min_samples over ALL samples (not per group); raw (rounded estimated, for tximport) counts. min_count 10; min_samples: TX null -> smallest group (5); 178 3; 216 3; 325 2.
- DESeq(dds, fitType="local") (Wald test, default Cook's filtering/replacement).
- results(contrast=c("group",trt,ref), alpha = de.padj=0.05); default lfcThreshold=0, independent filtering on, cooksCutoff default.
- lfcShrink(coef="group_<trt>_vs_<ref>", res=res, type="apeglm") -> ONLY used for column log2FoldChange_shrunk and the MA plot. DEG criterion, volcano, heatmap, STRING, GSEA colors, pathview, meta all use the UNSHRUNK MLE log2FoldChange / lfcSE.
- top_table sorted by padj, pvalue. genes_tested = nrow(top_table) (includes pvalue-NA Cook outliers and padj-NA independent-filtered genes). Cook outliers keep a non-NA Wald stat (13 genes TX, 4 in 178).

## limma (02_differential_expression_limma.R; 236, 267)
- Input: GEO normalized counts (236; rows sharing an Ensembl ID summed, 17,910 genes) or FPKM (267).
- Filter: rowSums(value >= min_count) >= min_samples (236: >=10 in >=8; 267: >=1 FPKM in >=3), over all samples.
- y = log2(value + 1). model.matrix(~group); lmFit (no voom); eBayes(trend=TRUE, robust=TRUE); arrayWeights off.
- topTable(coef="group<trt>"): log2FoldChange = logFC (difference of mean log2(x+1)), stat = moderated t, padj = BH over all filtered genes (no independent filtering), lfcSE = stdev.unscaled * sqrt(s2.post). baseMean = rowMeans(normalized values).

## DEG criterion (00_common.deg_criterion; mirrored in report.py; read back by meta from de_summary.tsv)
- if any(padj < 0.05): DEG = padj < 0.05 & |log2FC| > 0.5; else DEG = pvalue < 0.01 & |log2FC| > 0.5 (exploratory). Currently fallback in 236 and 267.
- Criterion is a data-dependent switch evaluated per dataset.

## Enrichment (03_enrichment.R; all 6)
- GSEA rank: stat (Wald or moderated t), NA removed, sorted decreasing; names = gene_id (Ensembl or symbol). All tested genes, no dedup needed. Ties left to fgsea (TX 1, 236 32, 325 48 tied values).
- GO: clusterProfiler::gseGO(ont="ALL", keyType=gene_id_type, minGSSize 10, maxGSSize 800, pvalueCutoff 0.05, BH (across all three ontologies jointly), eps=0, seed=TRUE). No simplify/redundancy reduction. Symbols: only CURRENT org.db symbols match (no alias step). Unannotated genes stay in the ranking.
- KEGG: bitr(gene_id -> ENTREZID); ordered by |stat| desc; dropped if duplicated gene_id or duplicated ENTREZID; GSEA(TERM2GENE = cached KEGG REST link table) on the Entrez-only list (so background differs from GO: unmapped genes removed). Output only significant sets (pvalueCutoff).
- Pathview: top 3 KEGG by p.adjust (any direction); gene.data = unshrunk log2FC of all Entrez-mapped genes.
- STRING: DEGs with non-NA SYMBOL, one per symbol (lowest padj/pvalue) -> map -> drop duplicated SYMBOL/STRING_id; interactions score>=700; ORA = STRING API get_enrichment on up+down DEGs together, background = all tested genes with a SYMBOL mapped to STRING. Plots keep FDR<0.05 in categories Process, Function, Component, KEGG, RCTM, WikiPathways, MPO. Needs >= 2 mapped hits.

## Meta-analysis (scripts/meta/)
- Gene key: mouse Ensembl ID. TX/325: own ID (version stripped). 178: SYMBOL -> unique Ensembl via org.Mm, then unique ALIAS for non-current symbols. Rat (236, 267): Compara 104 ortholog_one2one (is_high_confidence NOT filtered). Duplicate keys within a dataset -> NA (all dropped).
- Effects: yi = top_table log2FoldChange, sei = top_table lfcSE (DESeq2 unshrunk MLE Wald SE; limma moderated SE). Rows with NA log2FC/SE/pvalue or SE<=0 removed. Independent-filtered genes (padj NA) are kept. GSE216146 not included. 325 is DESeq2 on n=2+2.
- metafor::rma(yi, sei, method="REML", test="z"), DL only if REML errors; Knapp-Hartung as extra column; k >= 2; no df correction for within-study small n (limma t df ignored).
- BH over all 15,254 genes (mixed k 2..5). meta DEG = padj<0.05 & |estimate|>0.5.
- Leave-one-out: refit without each dataset; loo_max_pvalue = max p; loo_sign_flip = any sign change (k=2: single-study fits).
- pairwise overlap (plots.py): universe = keys tested in both; DEG sets = each project's DEGs (mixed padj/pvalue criteria); hypergeometric upper tail, ignores direction, no multiple-testing correction over the 10 pairs.
