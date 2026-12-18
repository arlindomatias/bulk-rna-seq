# Microarray: chemotherapy-induced gene expression changes

Snakemake + R workflows for differential gene expression of public GEO **microarray** datasets on the effects
of chemotherapy. Same layout and conventions as
[bulk-rna-seq](https://github.com/arlindomatias/bulk-rna-seq) and
[micro-rna-seq](https://github.com/arlindomatias/micro-rna-seq): one folder per dataset with its own
`Snakefile`, `config.yaml`, conda environments and HTML report; the scripts are shared at the repository level.

| Project | Dataset | Description |
|---|---|---|
| [`GSE27422/`](GSE27422) | [GSE27422](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE27422) | Peripheral blood leukocytes of DBA/2 mice, untreated vs 1, 2 and 5 days after cyclophosphamide; two-colour GenePix arrays (common reference), limma with duplicate spots, GSEA GO/KEGG, STRING. [Report](https://arlindomatias.github.io/microarray/GSE27422/reports/report.html) |

```
GEO .gpr (GSE27422) ──► prepare (RGList + annotation) ──► differential (limma) ──► enrichment ──► report
```

The reports are built by the `report` rule of each Snakefile (`reports/report.html`) and published with
GitHub Pages.

## Project layout

| Folder | Contents |
|---|---|
| `data/` | GEO SOFT file, `colData.csv`, probe annotation, intermediate objects (`*.rds`, not versioned) |
| `results/` | Result tables only (`.csv`/`.tsv`) |
| `plots/` | All figures |
| `envs/` | Conda environments; `envs/<name>.yaml` creates the environment `<name>`, locked by `<name>.linux-64.pin.txt` |
| `reports/` | `report.html` (self-contained, from the raw arrays to the last step) and `sessionInfo.txt` |

Raw array files (`.gpr`, `.CEL`, GEO tars) are never stored in the repository: they live under
`$DATA/<dataset>/` and are downloaded there when missing.

### Shared scripts

```
scripts/
├── html_report.py                   # HTML report builder (copy of bulk-rna-seq/scripts/html_report.py)
└── microarray/
    ├── 00_common.R                  # config, logging, DE criterion, plot helpers (sourced by every step)
    ├── 01_prepare_genepix.R         # GenePix .gpr + GEO SOFT -> RGList, array sheet, probe annotation
    ├── 02_differential_expression.R # normexp + print-tip loess, probe filter, limma (duplicate spots), QC plots
    ├── 03_enrichment.R              # GSEA GO/KEGG per contrast, NES comparison, pathview, STRING
    └── report.py                    # reports/report.html
```

A new array technology gets its own `01_prepare_<source>.R` (e.g. Affymetrix `.CEL`) writing the same contract.

## Running

```bash
conda activate genomic-variants     # Snakemake 9
export DATA=/path/to/large/storage
cd GSE27422
snakemake -n --use-conda            # dry-run
snakemake --use-conda --cores 2
```

`kegg_annotation` and `enrichment` need internet access (KEGG REST, STRING, pathview).

## Data and citation

All datasets are public on NCBI GEO. Please cite the original authors when using these data:
GSE27422 — Moschella F *et al.*, Cancer Res 2011;71:3528–39,
[doi:10.1158/0008-5472.CAN-10-4523](https://doi.org/10.1158/0008-5472.CAN-10-4523).

## License

[MIT](LICENSE)
