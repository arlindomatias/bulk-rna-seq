# Doxorubicin-induced transcriptional changes in the rat dentate gyrus (GSE236404)

Differential expression and functional enrichment of the public dataset **GSE236404** (NCBI GEO,
PMID 38225896): dentate gyrus of the hippocampus of young (6-month) male F344 rats treated with
doxorubicin (**DOX**, n = 8) or vehicle (**VEH**, n = 10). The series also has a doxorubicin + ABT-263
(senolytic) group, which is not used here.

**Report:** [arlindomatias.github.io/omics-analyses/bulk-rna-seq/analysis_from_geo_data/GSE236404/reports/report.html](https://arlindomatias.github.io/omics-analyses/bulk-rna-seq/analysis_from_geo_data/GSE236404/reports/report.html)

## Why limma instead of DESeq2

GEO only has a **normalized** (non-integer) count table for this series; the raw reads are only in SRA
(PRJNA990762, Ion Torrent). DESeq2 and voom need raw counts and library sizes, so the DE step is
**limma-trend** on log2(normalized counts + 1) (`lmFit` + `eBayes(trend = TRUE, robust = TRUE)`). Enrichment,
STRING and the report are the same shared scripts used by [`../GSE178812`](../GSE178812) and
[`../../bulk_rna_seq_tximport`](../../bulk_rna_seq_tximport). Fold changes and p-values are not numerically
comparable to the DESeq2 projects, although the cutoffs are the same.

## Repository structure

```
.
├── Snakefile                         # Snakemake workflow that runs the whole pipeline
├── config.yaml                       # Dataset settings (input, groups, cutoffs, filter, enrichment, de.method)
├── envs/
│   ├── limma.yaml                    # Conda environment `limma` (rna-seq stack + org.Rn.eg.db)
│   ├── limma.linux-64.pin.txt        # Exact package versions (linux-64)
│   └── report.yaml                   # Python environment of the report rule
├── data/
│   ├── GSE236404_DOX_Normalized_Count-6-23-23.csv.gz      # Normalized table from GEO
│   ├── GSE236404_DG-DOX-Sample-Attributes-12-16-22.csv.gz # Sample sheet from GEO
│   ├── expression.csv                # Gene-level normalized counts (rows sharing a gene ID summed)
│   ├── colData.csv                   # Sample metadata used in the model
│   └── se_raw.rds, fit.rds           # SummarizedExperiment and limma fit (generated, not versioned)
├── results/
│   ├── top_table.csv                 # limma results for all tested genes
│   ├── de_summary.tsv                # Number of DEGs and cutoffs
│   ├── log2_normalized_counts.csv    # log2(normalized + 1) of the tested genes
│   ├── GSEA_GO_all_full.csv          # GSEA (GO: BP, CC, MF)
│   ├── GSEA_KEGG_full.csv            # GSEA (KEGG, rno)
│   ├── enrichment_STRING_full.csv    # STRING functional enrichment (empty when there are < 2 DEGs)
│   ├── edges_PPI.csv, nodes_PPI.csv  # PPI tables (empty when there are < 2 DEGs)
├── plots/                            # QC, DE and enrichment figures (pathview maps in plots/pathview/)
├── reports/report.html               # HTML report of the whole analysis (rule `report`)
└── cache/                            # STRING and KEGG downloads (generated, not versioned)
```

## Pipeline

| Rule | Script (`../../../scripts/de/`) | Main outputs |
|---|---|---|
| `download_*` | (curl) | Raw GEO files; the rule exists only while a file is missing, so existing raw data is never replaced |
| `download_provenance` | (Python) | `data/GSE236404_download.tsv` (URL, sha256, size and date of every raw file) |
| `prepare` | `01_prepare_geo_normalized.R` | Downloads the GEO table and sample sheet; `data/expression.csv`, `data/se_raw.rds`, `data/colData.csv` |
| `differential` | `02_differential_expression_limma.R` | `data/fit.rds`, `results/top_table.csv`, `results/de_summary.tsv`, `results/log2_normalized_counts.csv`, QC/DE plots |
| `kegg_annotation` | (curl) | KEGG gene–pathway table (`rno`) in `cache/kegg/` (downloaded once) |
| `enrichment` | `03_enrichment.R` | `results/GSEA_*.csv`, `results/*_PPI.csv`, `results/enrichment_STRING_full.csv`, `reports/sessionInfo.txt`, enrichment plots |
| `sample_qc` | `04_sample_qc.R` | `results/sample_qc.tsv` (marker scores, mitochondrial fraction, PCs per sample), `results/marker_tests.tsv`, `plots/marker_scores.png` |
| `robustness` | `05_robustness.R` | `results/camera_KEGG.csv`, `results/camera_GO_BP.csv` (correlation-aware gene-set tests), `results/sensitivity.tsv`, `results/sensitivity_camera_KEGG.csv`, `results/sensitivity_genes.csv` |
| `summary_panel` | `06_summary_panel.R` | `plots/summary_panel.png` (one-page summary: PCA, volcano, heatmap, GO BP / KEGG NES; first figure of the report) |
| `report` | `report.py` | `reports/report.html` |

`00_common.R` is sourced by every step (logging, config, sample metadata). Logs go to `logs/{rule}.log`.

## Methods summary

- **Input:** the deposited table has 24,012 rows for 17,910 Ensembl gene IDs (several features for some
  genes); 20 rows that are exact copies (same gene ID and values) are dropped, then rows that share a gene ID
  are summed. Values are on a common normalized scale (14.8–20.3 million per sample).
- **Filtering:** genes with at least 10 normalized counts in at least 8 samples (the smallest group).
- **Differential expression:** limma-trend, design `~ group` (`VEH` as reference). Contrast **DOX vs VEH**:
  a positive log2 fold change means higher expression in DOX. DEGs: `padj < 0.05` and `|log2FC| > 0.5`, the
  same rule in every project of the repository (no unadjusted-p fallback since 2026-12-14).
- **GSEA:** genes ranked by the limma moderated t statistic. GO (BP, CC, MF; Ensembl IDs, `org.Rn.eg.db`)
  and KEGG (`rno`, cached annotation) with `clusterProfiler`, Benjamini-Hochberg adjustment and a fixed seed.
- **STRING:** v12.0, *Rattus norvegicus* (taxon 10116), combined score ≥ 700, all tested genes as background.
  Only run when there are at least 2 DEGs (not the case here).
- **Reproducibility:** fixed seed (`seed` in `config.yaml`); R/package versions pinned in
  `envs/limma.linux-64.pin.txt`.

## Results

DOX vs VEH, 14,568 genes tested:

- **No DEGs.** No gene reaches `padj < 0.05` (smallest padj 0.16): within-group variability is high and the
  PCA does not separate the groups. 294 genes have an unadjusted p < 0.01, against about 146 expected by
  chance. The top-ranked genes (not significant) are in `results/top_table.csv`. STRING is skipped.
  (Until 2026-12-14 an exploratory p < 0.01 list of 169 genes was reported; it was dropped with the unified
  DEG rule.)
- **GSEA** (independent of the DEG cutoff): 328 GO terms (112 enriched in DOX, 216 in VEH) and 29 KEGG
  pathways (4 / 25) with `padj < 0.05`. Ribosome, oxidative phosphorylation and fatty-acid metabolism are lower
  in DOX; mRNA processing / splicing (spliceosome) are higher. Pathview maps: `rno03010` (ribosome),
  `rno05171` (coronavirus disease), `rno00190` (oxidative phosphorylation).
  **Caveat (audit 2026-12-14):** PC1 follows the mitochondrial read share, which differs between groups, and the
  direction of the ribosome/OXPHOS result depends on whether that share is a covariate; random sample labels
  also give about as many significant KEGG sets (audit findings AUD-02, AUD-03). Treat the GSEA as descriptive.
- **Sample weights:** limma `arrayWeights` (`de.array_weights`) was tested and is **off**. The weights
  (0.38–3.47) followed PC1, a hidden factor that does not match the groups (D5, D7 cluster with VEH; V10, V11
  with DOX), and gave 2,974 genes with padj < 0.05 with half of all genes at p < 0.1, i.e. inflated p-values.

## Running

```bash
conda activate genomic-variants      # Snakemake 9
cd bulk-rna-seq/analysis_from_geo_data/GSE236404
snakemake -n --use-conda             # dry-run
snakemake --use-conda --cores 2
```

The `enrichment` step needs internet access (STRING, pathview); the first run also downloads the GEO files and
the KEGG annotation.

## Data and citation

The analysis uses the public dataset [GSE236404](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE236404)
from NCBI GEO (PMID 38225896). Please cite the original authors when using these data.
