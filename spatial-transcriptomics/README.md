# Spatial transcriptomics: chemotherapy and the mouse brain

Reproducible Snakemake + Python workflows for spatial transcriptomics (10x Visium) of public GEO datasets on
chemotherapy-induced cognitive impairment ("chemobrain"). They go from the Space Ranger outputs to anatomical
domains, spatially variable genes, cell-type and senescence maps, spatial niches, hotspots, differential
expression inside each brain region and gene-set enrichment, always keeping the position of each spot.

This folder is the spatial companion of [bulk-rna-seq](../bulk-rna-seq),
which analyses the same dataset as a hippocampus pseudobulk.

| Folder | Dataset | Input | What it does |
|---|---|---|---|
| [`GSE325554/`](GSE325554) | [GSE325554](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE325554) | Visium Space Ranger outputs (mouse brain) | Paclitaxel vs vehicle: QC, Harmony + Leiden domains, Moran's I, signatures (cell types, SenMayo), niches, Getis-Ord hotspots, spot-level DE per domain, GSEA |

```
GEO Visium (GSE325554) ──► load ──► QC ──► domains ──┬─► spatially variable genes, neighbourhood enrichment
                                                     ├─► signatures ──► niches, hotspots
                                                     └─► spot-level DE per domain ──► GSEA ──► report
```

## Reports

| Project | Report |
|---|---|
| `GSE325554` | [GSE325554: spatial transcriptomics of the paclitaxel-treated mouse brain](https://arlindomatias.github.io/omics-analyses/spatial-transcriptomics/GSE325554/reports/report.html) |

The reports are built by the `report` rule of each Snakefile (`reports/report.html`) and published with
GitHub Pages.

## Project layout

Every project follows the same layout as the bulk RNA-seq projects (other folders, such as `logs/` or `cache/`,
are added when needed). Scripts are not inside the projects: they live in the repository-level
[`scripts/`](../scripts) folder.

| Folder | Contents |
|---|---|
| `data/` | Intermediate objects (`*.h5ad` AnnData files, per-spot tables; not versioned) |
| `results/` | Result tables only (`.csv`) |
| `plots/` | All figures |
| `envs/` | Conda environments; each `envs/<name>.yaml` creates the environment `<name>` and has a `<name>.linux-64.pin.txt` lock when pinned |
| `reports/` | `report.html`: self-contained HTML report explaining the results with figures, from the first to the last step, and `sessionInfo.txt` |

Raw Space Ranger files (count matrices, images) are never stored in the repository: they live under `$DATA`.

### Shared scripts

```
scripts/
├── html_report.py              # HTML report builder (shared by every project)
└── visium/
    ├── common.py               # config/log setup, spatial panels on the H&E image, GMT reader
    ├── 01_load.py              # Space Ranger outputs -> AnnData (positions, scale factors, images)
    ├── 02_qc.py                # spot and gene QC
    ├── 03_cluster.py           # normalization, HVG, PCA + Harmony, Leiden, UMAP, anatomical domains
    ├── 04_spatial_stats.py     # Moran's I per section, neighbourhood enrichment (squidpy)
    ├── 05_signatures.py        # cell-type, glial-reactivity and senescence scores per spot
    ├── 06_spatial_de.py        # spot-level DE inside each domain (depth equalization, consistency rule)
    ├── 07_niches_hotspots.py   # microenvironment niches (k-means) and Getis-Ord Gi* hotspots
    ├── 08_enrichment.py        # GSEA preranked per domain (gseapy, MSigDB mouse)
    └── report.py
```

Everything specific to a dataset (samples and groups, QC cutoffs, clustering, region markers, signatures,
DE rules, gene sets, seed) is in its `config.yaml`; each project keeps its own complete `Snakefile`.

## Datasets

- **GSE325554**: coronal brain hemisections of p16-3MR mice 6 months after paclitaxel (PTX, 5 mg/kg/day,
  2 cycles, n = 2) vs vehicle (Ctrl, n = 2), 10x Visium (Space Ranger 1.2.1). The series also has
  PTX + ABT263 and PTX + ganciclovir (senolytic) sections, which are not analysed here: only chemotherapy vs
  vehicle is compared.

## Running

```bash
conda activate genomic-variants      # Snakemake 9
cd spatial-transcriptomics/GSE325554
export DATA=/path/to/large/storage   # must contain GSE325554/GSE325554_RAW (GEO GSE325554_RAW.tar, extracted)
snakemake -n --use-conda             # dry-run
snakemake --use-conda --cores 4
```

The `gene_sets` rule downloads the MSigDB mouse GMT files once (internet access needed on the first run).

## License

MIT (see [LICENSE](../LICENSE)). The data are public (NCBI GEO); please cite the original authors when using them.
