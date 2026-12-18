# Proteomics: the mouse hippocampal proteome after chemotherapy

Reproducible Snakemake + R workflow that compares the hippocampal proteome of mice treated with ACT chemotherapy
(doxorubicin + cyclophosphamide, then paclitaxel) and sham-treated mice. It is an independent re-analysis of the public
label-free data of McElroy et al. (2020), a model of chemotherapy-induced cognitive impairment ("chemobrain").

**Report:** [Hippocampal proteome: ACT vs Sham](https://arlindomatias.github.io/omics-analyses/proteomics/reports/report.html)

## Results in brief

- **No protein and no gene set differs between the groups at FDR < 0.05** (4,654 proteins; 4,432 GO and KEGG sets). The
  smallest protein FDR is 0.059 (Antkmt). It passes the cutoff in 2 of 6 alternative analyses, but permuted labels also
  give single proteins like this one.
- **This does not mean that chemotherapy has no effect.** With 4 animals per group, only changes of about 2.3 log2 units
  (5-fold) are detected reliably. About 15 animals per group would be needed to detect a 2-fold change.
- **Fold changes follow protein mass**, and the same trend appears between animals of the same group. Differences in
  sets of small proteins, such as the respiratory chain or the ribosome, cannot be assigned to the treatment.
- **Hypothesis for later studies:** chromatin and DNA-binding proteins tend to be lower in ACT. This has no support at the
  FDR level, and a difference in protein extraction could produce it.

The [report](https://arlindomatias.github.io/omics-analyses/proteomics/reports/report.html) has the figures, tables and limitations.

## Data

| | |
|---|---|
| Study | McElroy T, Brown T, Kiffer F, Wang J, Byrum SD, Oberley-Deegan RE, Allen AR. *Int J Mol Sci* 2020;21(5):1867. [doi:10.3390/ijms21051867](https://doi.org/10.3390/ijms21051867), PMID 32182883 |
| Samples | Hippocampus of 4-month-old female C57BL/6 mice, about four weeks after ACT or sham treatment; n = 4 per group |
| Input | Table S1 of the [supplementary file](https://www.mdpi.com/1422-0067/21/5/1867/s1): MaxQuant protein groups with raw iBAQ intensities. Stored as `data/ijms-730741-SI.xlsx`, SHA-256 `920fda61dda149de6cd05481bc9fa4605dc62e3bac6524246baa79de448aad2e` |
| Raw files | PRIDE [PXD017271](https://www.ebi.ac.uk/pride/archive/projects/PXD017271); only their acquisition dates are used, to define the batches |
| Scope | ACT vs Sham only. The MnBuOE groups of the study are excluded on purpose, and the authors' normalized values and statistics are not used |

The folder [bulk-rna-seq](../bulk-rna-seq) analyzes the hippocampal transcriptome in
the same chemotherapy model (GSE295281).

## Methods

1. **Filter.** iBAQ = 0 is a missing value. A protein needs at least 6 observed values in the 8 samples.
2. **Normalization.** log2, then each sample is centered on the median of the proteins quantified in all samples, so that the
   reference does not depend on the depth of the sample.
3. **Differential abundance.** `limma` on the observed values, without imputation: `~ group + batch`, `eBayes(trend = TRUE)`.
   The batch is the replicate pair (1-2 vs 3-4), acquired in different weeks. A protein is called with FDR < 0.05 and
   |log2FC| > 0.5; unadjusted P values are never used.
4. **Sensitivity.** Other normalizations, only complete proteins, 50 imputations pooled with Rubin's rules, batch weights, and
   removal of the trend with protein mass.
5. **Gene sets.** `limma::camera` on GO and KEGG, which takes the correlation between proteins into account, before and after
   removing the mass trend.
6. **Permuted labels.** The whole analysis is repeated with all 17 balanced splits that do not match the treatment, to show how
   many results appear by chance.

All parameters are in [`config/config.yaml`](config/config.yaml).

## Workflow

```
data/ijms-730741-SI.xlsx ──► prepare ──► data/processed.csv ──┬─► limma_analysis ──► results/ + plots/ ──► report ──► reports/report.html
KEGG REST ──► kegg_annotation ──► cache/kegg/ ────────────────┘
```

| Rule | Script | What it does |
|---|---|---|
| `prepare` | `../scripts/proteomics/prepare.sh` | Extracts annotation and raw iBAQ of the Sham and ACT samples from Table S1 |
| `kegg_annotation` | `../scripts/proteomics/kegg_annotation.sh` | Downloads the KEGG gene-pathway tables once; date and checksums go to `data/kegg_release.tsv` |
| `limma_analysis` | `../scripts/proteomics/ACT_mcelroy_limma_ijms730741.R` | Steps 1 to 6 above, with tables and figures |
| `report` | `../scripts/proteomics/report.py` | Self-contained HTML report (builder: `../scripts/html_report.py`) |

| Folder | Contents |
|---|---|
| `config/` | `config.yaml`, all parameters |
| `data/` | Input file and the prepared table |
| `../scripts/proteomics/` | All code, at the repository level |
| `results/` | Result tables (`.csv`) |
| `plots/` | Figures (PDF and PNG) |
| `reports/` | `report.html` and `sessionInfo.txt` |
| `envs/` | Conda environments and their exact `*.linux-64.pin.txt` locks |

| Table in `results/` | Contents |
|---|---|
| `ACT_vs_Sham_limma_all.csv` | Every tested protein |
| `ACT_vs_Sham_limma_DE.csv` | Proteins that pass the cutoffs (empty in the current run) |
| `sensitivity_models.csv` | The comparison with other methodological choices |
| `gene_sets_camera.csv` | GO and KEGG sets |
| `follow_up_sets.csv` | Chromatin and DNA-binding sets |
| `permuted_labels.csv` | Results with real and permuted labels |
| `run_summary.csv` | Key numbers read by the report |

## Running

Requirements: Linux (x86-64), Conda and Snakemake 9 (tested with 9.24.0). Each rule creates its own environment. The first run
downloads the KEGG tables (`enrichment.run_kegg: false` in the config skips them).

```bash
git clone https://github.com/arlindomatias/omics-analyses.git
cd omics-analyses/proteomics
snakemake -n                                             # dry run
snakemake --cores 1 --use-conda --conda-frontend conda   # full run (drop --conda-frontend if mamba is installed)
```

Git does not keep file times, so on a fresh clone Snakemake schedules every step. To rebuild only the report from the committed
tables and figures:

```bash
snakemake --cores 1 --use-conda --conda-frontend conda kegg_annotation
snakemake --touch --cores 1
snakemake --cores 1 --use-conda --conda-frontend conda --rerun-triggers mtime --force reports/report.html
```

## Citation and license

Please cite McElroy et al. (2020), [doi:10.3390/ijms21051867](https://doi.org/10.3390/ijms21051867), when using these data.

Code and analysis outputs: [MIT](../LICENSE) © 2026 Arlindo César Matias Pereira. The input file belongs to the original authors
([CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)).

This project was reviewed in the [multi-agent audit of 2026-12-18](https://github.com/arlindomatias/multiagent-audit/blob/main/audits/omics-analyses/proteomics/2026-12-18/README.md).
