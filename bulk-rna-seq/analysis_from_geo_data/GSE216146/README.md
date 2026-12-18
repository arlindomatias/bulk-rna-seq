# Cisplatin and the mouse hippocampus: single-cell pseudobulk (GSE216146)

Differential expression and functional enrichment of the public single-cell RNA-seq dataset **GSE216146**
(NCBI GEO; Kim et al. 2024, PMID 38446899): hippocampi of 9-week-old female C57BL/6J mice injected with
cisplatin (**CIS**, chemobrain model) or PBS (**PBS**), collected on day 22 (10x Genomics, Cell Ranger 5.0.0,
mm10), n = 3 per group. The study tested 40 Hz sensory stimulation (GENUS, 1 h a day for 21 days) in both
groups; only the **unstimulated** groups are used here (cisplatin vs PBS).

**Report:** [arlindomatias.github.io/omics-analyses/bulk-rna-seq/analysis_from_geo_data/GSE216146/reports/report.html](https://arlindomatias.github.io/omics-analyses/bulk-rna-seq/analysis_from_geo_data/GSE216146/reports/report.html)

## Pseudobulk of the hippocampus

The counts of the cells of each sample are summed and analysed like bulk RNA-seq, so the result can be
compared with the bulk hippocampus datasets of this repository (`../../../scripts/de/01_prepare_scrna.R`,
settings in `scrna:` of `config.yaml`):

- Input: the raw UMI counts deposited in GEO (cells × genes, gene symbols) and the authors' cell table
  (QC-filtered cells, no predicted doublets, sample, batch and cell type `MajorCellType`). The matrix has no
  barcodes; its row order is checked against the cell table (detected genes per cell vs `n_genes_by_counts`,
  r = 0.99999). Outdated symbols are replaced by the current `org.Mm.eg.db` symbol when the alias is unique
  (`results/symbol_updates.csv`); the gene list also has 134 scanpy `-1` duplicate symbols, kept as they are.
- **Choroid plexus and ependymal cells are left out.** Their share follows the dissection (choroid plexus
  2–38% of the cells of a sample) and a few choroid plexus genes (e.g. *Ttr*) would dominate the pseudobulk.
  `plots/cell_composition.png` shows the composition of every sample.
- Samples were sequenced in two batches (replicate 1 = D20, one mouse per sample; replicates 2–3 = D21, two
  mice pooled per sample), each with every group, so the model is `~ batch + group`.

## Repository structure

```
.
├── Snakefile                         # Snakemake workflow that runs the whole pipeline
├── config.yaml                       # Dataset settings (input files, scrna columns, groups, batch, cutoffs, enrichment)
├── envs/
│   ├── rna-seq.yaml                  # Conda environment `rna-seq` (same as ../GSE178812)
│   ├── rna-seq.linux-64.pin.txt      # Exact package versions (linux-64)
│   └── report.yaml                   # Python environment of the report rule
├── data/
│   ├── GSE216146_series_matrix.txt.gz  # GEO sample sheet (accessions, titles)
│   ├── pseudobulk_counts.csv         # Pseudobulk counts (gene symbol × sample)
│   ├── colData.csv                   # Sample metadata used in the model
│   └── dds_raw.rds, dds.rds          # DESeq2 objects (generated, not versioned)
├── results/                          # pseudobulk_summary.csv, cell_composition.csv, top_table.csv, de_summary.tsv, GSEA, STRING, PPI tables
├── plots/                            # cell_composition.png, QC, DE and enrichment figures (pathview maps in plots/pathview/)
├── reports/report.html               # HTML report of the whole analysis (rule `report`)
└── cache/                            # STRING and KEGG downloads (generated, not versioned)
```

The GEO supplementary files (count matrix 127 MB, gene list, cell table, and the authors' `.h5ad`, which is not
used) are not in the repository: they live in `$DATA/GSE216146/`.

## Pipeline

| Rule | Script (`../../../scripts/de/`) | Main outputs |
|---|---|---|
| `download_*` | (curl) | Raw GEO files; the rule exists only while a file is missing, so existing raw data is never replaced |
| `download_provenance` | (Python) | `data/GSE216146_download.tsv` (URL, sha256, size and date of every raw file) |
| `prepare` | `01_prepare_scrna.R` | Pseudobulk counts; `data/dds_raw.rds`, `data/colData.csv`, `results/pseudobulk_summary.csv`, `results/cell_composition.csv`, `plots/cell_composition.png` |
| `differential` | `02_differential_expression_and_qc.R` | `data/dds.rds`, `results/top_table.csv`, `results/de_summary.tsv`, QC/DE plots |
| `kegg_annotation` | (curl) | KEGG gene–pathway table (`mmu`) in `cache/kegg/` (downloaded once) |
| `enrichment` | `03_enrichment.R` | `results/GSEA_*.csv`, `results/*_PPI.csv`, `results/enrichment_STRING_full.csv`, `reports/sessionInfo.txt`, enrichment plots |
| `sample_qc` | `04_sample_qc.R` | `results/sample_qc.tsv` (marker scores, mitochondrial fraction, PCs per sample), `results/marker_tests.tsv`, `plots/marker_scores.png` |
| `robustness` | `05_robustness.R` | `results/camera_KEGG.csv`, `results/camera_GO_BP.csv` (correlation-aware gene-set tests), `results/sensitivity.tsv`, `results/sensitivity_camera_KEGG.csv`, `results/sensitivity_genes.csv` |
| `summary_panel` | `06_summary_panel.R` | `plots/summary_panel.png` (one-page summary: PCA, volcano, heatmap, GO BP / KEGG NES; first figure of the report) |
| `report` | `report.py` | `reports/report.html` |

## Results

CIS vs PBS, 14,789 genes tested (≥ 10 pseudobulk counts in ≥ 3 samples), 965–2,612 cells and 7.0–15.9 million
UMIs per sample:

- The groups separate on the PCA; PC2 follows the batch (D20 vs D21).
- **534 DEGs** at `padj < 0.05` and `|log2FC (apeglm)| > 0.5` (308 up, 226 down in CIS); 1,329 genes at
  `padj < 0.05`. Top genes: *Vwf*, *Depp1*, *Sult1a1*, *Adm*, *Cxcl12*, *Itgad* up; *Hist1h1e*, *Cryab*,
  *Shtn1*, *Map1b* down.
- **GSEA:** 1,644 GO terms (1,078 up / 566 down in CIS) and 130 KEGG pathways (113 / 17) at `padj < 0.05`.
  Higher in CIS: blood vessel development and angiogenesis, extracellular space, cytosolic ribosome, HIF-1
  signaling; lower: synaptic membrane, synapse organization, axon, glutamatergic synapse.
- STRING: 480 of the DEGs mapped, 313 edges (score ≥ 700).

Caveats: the pseudobulk mixes cell types in the proportions captured. Endothelial cells are a larger share of the
cells in CIS (9.6–14.7% vs 5.4–9.4% in PBS), so part of the vascular signal is composition. *Vwf* (4.8-fold),
though, rises more than the endothelial share. Choroid plexus genes (*Ttr*, *Folr1*) are still higher in CIS
even without choroid plexus cells, probably ambient RNA from CN2 (38% choroid plexus cells). Neurons are few
(4.6–7.0% of the cells used), as usual in single-cell suspensions of adult brain.

## Cell-type-resolved pseudobulk (rule `celltype_de`)

Separates a change in cell composition from a cell-intrinsic expression change (audit AUD-15).
`scripts/de/07_celltype_de.R` reads the same raw files, cells, samples and symbol update as `prepare`, sums the
counts per sample **and** major cell type (sparse, no dense full matrix) and, for each type of
`celltype_de.cell_types` in `config.yaml`, runs DESeq2 `~ batch + group` with the project filter, apeglm shrinkage
and the repository DEG rule (`padj < 0.05`, `|apeglm log2FC| > 0.5`). A type is analysed only if every sample has
at least `celltype_de.min_cells` cells (20). Composition: quasi-binomial GLM of the cell counts per sample
(type vs the other cells used, `~ batch + group`), BH-adjusted over the cell types.
Outputs: `results/celltype/<type>_top_table.csv`, `results/celltype_summary.tsv` (DEGs per type and agreement
with the whole-tissue DEGs), `results/celltype_composition_test.tsv`, `plots/celltype_de.png`.

### Current result

- DEGs (up / down in CIS): Endothelial 27 / 24, Microglia 93 / 51, Astrocyte 21 / 14, Oligodendrocyte 133 / 98,
  OPC 6 / 0, Neuron 160 / 8 (cells per sample from 32 to 809; OPC and Neuron have the fewest, so few genes pass
  the filter).
- Spearman correlation of the whole-tissue and cell-type log2FC of the 534 whole-tissue DEGs (those tested in the
  type): 0.58-0.76 (Oligodendrocyte 0.76, Endothelial 0.61, Microglia 0.64).
- Composition (CIS vs PBS): endothelial share 7.2% -> 11.6% (ratio 1.6, p = 0.16, BH 0.53); no cell type is
  significant after BH (smallest p: progenitor 0.022, fibroblast 0.036, unadjusted); with n = 3 per group the test
  has little power.
- Endothelial question: within endothelial cells the pan-endothelial markers do not change (*Pecam1* -0.01, *Cldn5*
  -0.04, *Flt1* 0.00 log2FC), so their small whole-tissue increase (0.2-0.5) is explained by the larger endothelial
  share. *Vwf* (1.7), *Adm* (1.5), *Depp1* and *Sult1a1* rise inside endothelial cells (padj < 0.05), so the
  vascular signal has a cell-intrinsic part as well; *Cxcl12* (+2.9) is a DEG in oligodendrocytes, not
  endothelium. Not every whole-tissue DEG can be assigned: only 14-183 of them are tested per type.

## Reference for the deconvolution of the other datasets

The PBS, unstimulated cells of this dataset are the reference of the `deconvolution` rule of
[`../../meta_analysis`](../../meta_analysis): per-cell-type expression profiles built from these cells are fitted
by NNLS to the bulk expression of every dataset of the repository, which gives an estimated cell-type composition
per sample (`meta_analysis/results/deconvolution_*.tsv`). The raw files are read from `$DATA/GSE216146`, the same
inputs as `01_prepare_scrna.R`.

## Running

```bash
conda activate genomic-variants      # Snakemake 9
cd bulk-rna-seq/analysis_from_geo_data/GSE216146
snakemake -n --use-conda             # dry-run
snakemake --use-conda --cores 2
```

`$DATA` must point to the folder with `GSE216146/` (`GSE216146_expression_matrix.mtx.gz`,
`GSE216146_genes.tsv.gz`, `GSE216146_cell_metadata.tsv.gz`). The `prepare` step downloads the series matrix
and the `enrichment` step needs internet access (STRING, pathview).

## Data and citation

The analysis uses the public dataset [GSE216146](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE216146)
from NCBI GEO (PMID 38446899). Please cite the original authors when using these data.
