# Omics analyses: effects of chemotherapy on the brain, the blood and the peripheral nerves

Reproducible analyses of public datasets on the side effects of chemotherapy, from raw or deposited data to an HTML report. Most
datasets are about chemotherapy-induced cognitive impairment ("chemobrain") in mice and rats.

| Folder | Data type | Projects |
|---|---|---|
| [`bulk-rna-seq/`](bulk-rna-seq) | Bulk RNA-seq (and pseudobulk) | GSE295281 from raw reads; GSE178812, GSE216146, GSE236404, GSE267844 and GSE325554 from GEO; meta-analysis of the six datasets |
| [`proteomics/`](proteomics) | Label-free proteomics | Hippocampus, AC-T chemotherapy vs sham (PXD017271) |
| [`micro-rna-seq/`](micro-rna-seq) | Small RNA-seq | GSE260661: plasma of patients on FOLFOX, peripheral neuropathy |
| [`microarray/`](microarray) | Two-colour microarray | GSE27422: blood leukocytes after cyclophosphamide |
| [`spatial-transcriptomics/`](spatial-transcriptomics) | 10x Visium | GSE325554: brain sections, paclitaxel vs vehicle |
| [`single-cell-rna-seq/`](single-cell-rna-seq) | 10x single-cell RNA-seq | GSE216146: hippocampus, cisplatin vs control (notebooks) |
| [`scripts/`](scripts) | | Code shared by the projects, by role |

The meta-analysis in `bulk-rna-seq/` uses only the bulk and pseudobulk RNA-seq projects. The other folders are separate analyses.

## Reports

| Project | Report |
|---|---|
| Bulk: raw reads, GSE295281 | [SRA to count table](https://arlindomatias.github.io/omics-analyses/bulk-rna-seq/raw_reads_processing/reports/report.html) |
| Bulk: GSE295281 | [Differential expression and enrichment](https://arlindomatias.github.io/omics-analyses/bulk-rna-seq/bulk_rna_seq_tximport/reports/report.html) |
| Bulk: GSE178812 | [Differential expression and enrichment](https://arlindomatias.github.io/omics-analyses/bulk-rna-seq/analysis_from_geo_data/GSE178812/reports/report.html) |
| Bulk: GSE216146 | [Differential expression and enrichment](https://arlindomatias.github.io/omics-analyses/bulk-rna-seq/analysis_from_geo_data/GSE216146/reports/report.html) |
| Bulk: GSE236404 | [Differential expression and enrichment](https://arlindomatias.github.io/omics-analyses/bulk-rna-seq/analysis_from_geo_data/GSE236404/reports/report.html) |
| Bulk: GSE267844 | [Differential expression and enrichment](https://arlindomatias.github.io/omics-analyses/bulk-rna-seq/analysis_from_geo_data/GSE267844/reports/report.html) |
| Bulk: GSE325554 | [Differential expression and enrichment](https://arlindomatias.github.io/omics-analyses/bulk-rna-seq/analysis_from_geo_data/GSE325554/reports/report.html) |
| Bulk: meta-analysis | [Chemotherapy effects across datasets](https://arlindomatias.github.io/omics-analyses/bulk-rna-seq/meta_analysis/reports/report.html) |
| Proteomics | [Hippocampal proteome, ACT vs sham](https://arlindomatias.github.io/omics-analyses/proteomics/reports/report.html) |
| MicroRNA: GSE260661 | [Plasma microRNAs and neuropathy](https://arlindomatias.github.io/omics-analyses/micro-rna-seq/GSE260661/reports/report.html) |
| Microarray: GSE27422 | [Leukocytes after cyclophosphamide](https://arlindomatias.github.io/omics-analyses/microarray/GSE27422/reports/report.html) |
| Spatial: GSE325554 | [Spatial transcriptomics of the mouse brain](https://arlindomatias.github.io/omics-analyses/spatial-transcriptomics/GSE325554/reports/report.html) |

The single-cell results are described in the [project README](single-cell-rna-seq/single_cell_notebook/README.md).

## Layout and use

Each project folder has `data/`, `results/` (tables), `plots/`, `envs/` (conda environments with exact locks) and `reports/`, plus its own
`Snakefile` and `config.yaml`. The scripts are in [`scripts/`](scripts) and contain nothing specific to a dataset. The single-cell
project is made of notebooks: it is self-contained, with its helper functions inside it and no pipeline.

```bash
git clone https://github.com/arlindomatias/omics-analyses.git
cd omics-analyses/<folder>/<project>
export DATA=/path/to/large/storage     # raw data live outside the repository
snakemake -n --use-conda               # dry-run
snakemake --use-conda --cores 2
```

Requirements: Linux (x86-64), conda and Snakemake 9. Details, datasets and methods are in the README of each folder.

## Audits

Two parts of this repository were reviewed with [multiagent-audit](https://github.com/arlindomatias/multiagent-audit):
[bulk RNA-seq](https://github.com/arlindomatias/multiagent-audit/blob/main/audits/omics-analyses/bulk-rna-seq/2026-12-14/README.md) and [proteomics](https://github.com/arlindomatias/multiagent-audit/blob/main/audits/omics-analyses/proteomics/2026-12-18/README.md).

## Data and license

All datasets are public; please cite their original authors (see each README). Code and analysis outputs: [MIT](LICENSE) © 2026 Arlindo
César Matias Pereira.

This repository joins the former `bulk-rna-seq`, `proteomics`, `micro-rna-seq`, `microarray`, `spatial-transcriptomics` and
`single-cell-rna-seq` repositories, with their history.
