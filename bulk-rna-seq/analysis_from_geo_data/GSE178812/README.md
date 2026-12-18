# Doxorubicin-induced transcriptional changes: bulk RNA-seq analysis (GSE178812)

A reproducible R pipeline for bulk RNA-seq differential expression and functional enrichment analysis of the public dataset **GSE178812** (NCBI GEO), investigating transcriptional alterations induced by doxorubicin, with a focus on mechanisms relevant to chemotherapy-induced cognitive impairment ("chemobrain").

**Report:** [arlindomatias.github.io/omics-analyses/bulk-rna-seq/analysis_from_geo_data/GSE178812/reports/report.html](https://arlindomatias.github.io/omics-analyses/bulk-rna-seq/analysis_from_geo_data/GSE178812/reports/report.html)

## Overview

The pipeline downloads and prepares the data, performs quality control and differential expression analysis with DESeq2, and runs functional enrichment analyses (GO, KEGG and GSEA), including pathway-level visualization.

## Repository structure

```
.
├── Snakefile                         # Snakemake workflow that runs the whole pipeline
├── config.yaml                       # Dataset settings (groups, cutoffs, filter, enrichment)
├── envs/
│   ├── rna-seq.yaml                  # Conda environment `rna-seq` used by the pipeline
│   └── rna-seq.linux-64.pin.txt      # Exact package versions (linux-64)
├── data/
│   ├── colData.csv                   # Sample metadata
│   ├── counts.csv                    # Raw count matrix (gene symbols x GSM samples)
│   ├── dds_raw.rds, dds.rds          # DESeq2 objects (generated, not versioned)
│   ├── GSE178812_Doxo-counts.xlsx    # Original count table from GEO
│   └── GSE178812_series_matrix.txt.gz  # Series matrix from GEO (sample metadata)
├── results/
│   ├── top_table.csv                 # DESeq2 results for all tested genes (with apeglm log2FC)
│   ├── de_summary.tsv                # Number of DEGs and cutoffs
│   ├── normalized_counts.csv         # DESeq2 normalized counts
│   ├── GSEA_GO_all_full.csv          # GSEA (GO: BP, CC, MF)
│   ├── GSEA_KEGG_full.csv            # GSEA (KEGG)
│   ├── enrichment_STRING_full.csv    # STRING functional enrichment
│   ├── edges_PPI.csv                 # PPI edges (Cytoscape-ready)
│   └── nodes_PPI.csv                 # PPI node attributes (log2FC, padj)
├── plots/                            # QC, DE, enrichment and network figures (pathview maps in plots/pathview/)
├── reports/report.html               # HTML report of the whole analysis (rule `report`)
└── cache/                            # STRING and KEGG downloads (generated, not versioned)
```

The R scripts are shared with `bulk_rna_seq_tximport` and live in [`../../../scripts/de/`](../../../scripts/de).

## Pipeline

| Rule | Script (`../../../scripts/de/`) | Main outputs |
|---|---|---|
| `download_*` | (curl) | Raw GEO files; the rule exists only while a file is missing, so existing raw data is never replaced |
| `download_provenance` | (Python) | `data/GSE178812_download.tsv` (URL, sha256, size and date of every raw file) |
| `prepare` | `01_prepare_geo.R` | Downloads the GEO count table and series matrix; `data/counts.csv`, `data/dds_raw.rds`, `data/colData.csv` |
| `differential` | `02_differential_expression_and_qc.R` | `data/dds.rds`, `results/top_table.csv`, `results/de_summary.tsv`, `results/normalized_counts.csv`, QC/DE plots |
| `kegg_annotation` | (curl) | KEGG gene–pathway table in `cache/kegg/` (downloaded once) |
| `enrichment` | `03_enrichment.R` | `results/GSEA_*.csv`, `results/*_PPI.csv`, `results/enrichment_STRING_full.csv`, `reports/sessionInfo.txt`, enrichment plots |
| `sample_qc` | `04_sample_qc.R` | `results/sample_qc.tsv` (marker scores, mitochondrial fraction, PCs per sample), `results/marker_tests.tsv`, `plots/marker_scores.png` |
| `robustness` | `05_robustness.R` | `results/camera_KEGG.csv`, `results/camera_GO_BP.csv` (correlation-aware gene-set tests), `results/sensitivity.tsv`, `results/sensitivity_camera_KEGG.csv`, `results/sensitivity_genes.csv` |
| `summary_panel` | `06_summary_panel.R` | `plots/summary_panel.png` (one-page summary: PCA, volcano, heatmap, GO BP / KEGG NES; first figure of the report) |
| `report` | `report.py` | `reports/report.html` |

`00_common.R` is sourced by every step (logging, config, sample metadata). Logs go to `logs/{rule}.log`.

## Methods summary

- **Gene symbols:** the deposited Excel table had 27 symbols turned into dates (Sept1–15, March1–11, Marc1/2,
  Sep15). They are mapped back to genes when the date points to one gene (23: Septin1–14, Marchf3–11,
  Selenof); the four rows of 1-Mar and 2-Mar (March1/Marc1 and March2/Marc2) cannot be told apart and are
  dropped. Outdated symbols are then replaced by the current `org.Mm.eg.db` symbol when the alias is unique
  (e.g. *Ctgf* → *Ccn2*). Every change is listed in `results/symbol_updates.csv`.
- **Filtering:** genes with at least 10 counts in at least 3 samples are kept.
- **Differential expression:** DESeq2 with design `~ group` (`VEH` as reference) and `fitType = "local"`. Contrast: **CHEM vs VEH**, so a positive log2 fold change means higher expression in CHEM. Differentially expressed genes (DEGs) are defined as `padj < 0.05` and `|log2FC| > 0.5` on the apeglm-shrunken log2FC (the rule shared by every project). Current result: 42 DEGs (5 up, 37 down in CHEM).
- **GSEA:** genes are ranked by the DESeq2 Wald statistic. GO (BP, CC and MF) and KEGG (`mmu`) are tested with `clusterProfiler`, with Benjamini-Hochberg adjustment. A positive NES indicates enrichment in CHEM and a negative NES in VEH.
- **STRING:** DEGs are mapped to STRING v12.0 (mouse, taxon 10090, combined score >= 700). Functional enrichment uses all tested genes as the background. Literature (`PMID`) and network-neighbor categories are excluded from the significant-term tables.
- **Reproducibility:** a fixed random seed (`seed` in `config.yaml`) is passed to the GSEA permutations, and the R/package versions are pinned in `envs/rna-seq.linux-64.pin.txt`.

## Outputs

- **Quality control:** PCA (VST), normalized count density and boxplot, dispersion plot, Cook's distance
<img width="500" alt="boxplot" src="https://github.com/user-attachments/assets/bb0a4e49-9cbf-48d2-8e07-2a539bd6287c" />

- **Differential expression:** volcano plot, MA plot, heatmap, p-value histogram, QQ plot
<img width="500" alt="volcano" src="https://github.com/user-attachments/assets/52692b2d-18ab-4610-b139-f3e4234ab2da" />

- **Functional enrichment:** GO and KEGG dotplots, enrichment maps, gene-concept networks, ridgeplots, GSEA plots
<img width="500" alt="dotplot_GO" src="https://github.com/user-attachments/assets/bfb27a9e-41e2-497a-aab0-d221e8aad49b" />

- **Network analysis:** STRING PPI network of DEGs, STRING enrichment (Reactome, WikiPathways, mammalian phenotype), and edge/node tables for Cytoscape

- **Pathway visualization:** pathview maps and GSEA running-score plots of the 3 most significant pathways
<img width="500" alt="gsea_kegg" src="https://github.com/user-attachments/assets/c6e4201f-6ff2-4797-b672-87173a0fd0cc" />

## Requirements

- R (>= 4.0)
- Snakemake (>= 9)
- Conda (the R environment is created by Snakemake with `--use-conda`)
- Internet connection (GEO, STRING and KEGG are queried at run time)
- Main packages: `DESeq2`, `clusterProfiler`, `enrichplot`, `pathview`, `STRINGdb`, `ReactomePA`, `ggplot2` (the full list of versions is in [`envs/rna-seq.linux-64.pin.txt`](envs/rna-seq.linux-64.pin.txt))

## Usage

```bash
git clone git@github.com:arlindomatias/bulk-rna-seq.git
cd bulk-rna-seq/analysis_from_geo_data/GSE178812
conda activate genomic-variants   # any environment with Snakemake 9
snakemake -n --use-conda          # dry-run
snakemake --use-conda --cores 2
```

The R environment `rna-seq` is built from `envs/rna-seq.yaml`, pinned to the exact package versions in `envs/rna-seq.linux-64.pin.txt`. Logs of each step are written to `logs/`.

Run all commands from the `analysis_from_geo_data/GSE178812/` folder.
Figures are saved to `plots/` and result tables to `results/`.

## Data

The analysis uses the public dataset [GSE178812](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE178812) from NCBI GEO. Please cite the original authors when using these data.

## Author

Arlindo César Matias Pereira
