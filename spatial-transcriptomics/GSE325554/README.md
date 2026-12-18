# Paclitaxel and the mouse brain: Visium spatial transcriptomics (GSE325554)

Spatial analysis of the public dataset **GSE325554** (NCBI GEO, BioProject PRJNA1440463): coronal brain
hemisections of p16-3MR mice treated with paclitaxel (**PTX**, 5 mg/kg/day, 2 cycles) or vehicle (**Ctrl**),
collected 6 months after treatment (10x Visium, Space Ranger 1.2.1), one section per mouse, n = 2 per group.

Only **chemotherapy vs vehicle** is analysed. The series also has PTX + ABT263 and PTX + ganciclovir (senolytic)
sections; they are excluded in `config.yaml` (`groups.exclude`) and no step uses them.

The analysis is **spatial and at spot level**: the counts are never summed into pseudobulk samples. (The
hippocampus pseudobulk of the same sections is in the
[bulk-rna-seq repository](https://github.com/arlindomatias/omics-analyses/tree/main/bulk-rna-seq/analysis_from_geo_data/GSE325554).)

**Report:** [arlindomatias.github.io/omics-analyses/spatial-transcriptomics/GSE325554/reports/report.html](https://arlindomatias.github.io/omics-analyses/spatial-transcriptomics/GSE325554/reports/report.html)

## Pipeline

| Rule | Script (`../../scripts/visium/`) | What it does | Main outputs |
|---|---|---|---|
| `load` | `01_load.py` | Space Ranger matrices, spot positions, scale factors, H&E images → one AnnData | `data/adata_raw.h5ad`, `results/samples.csv` |
| `qc` | `02_qc.py` | Spots: ≥ 200 UMIs, ≥ 150 genes, ≤ 30% mitochondrial; genes in ≥ 10 spots | `results/qc_summary.csv`, `plots/qc_*.png` |
| `cluster` | `03_cluster.py` | Normalization, 3,000 HVGs, PCA + Harmony (section), Leiden, UMAP; clusters labelled as anatomical domains by region markers | `results/domain_annotation.csv`, `results/cluster_markers.csv`, `results/spots.csv`, `plots/domains_spatial.png` |
| `spatial_stats` | `04_spatial_stats.py` | Moran's I per section (spatially variable genes; Ctrl vs PTX), neighbourhood enrichment of the domains (squidpy) | `results/spatially_variable_genes.csv`, `results/nhood_enrichment.csv` |
| `gene_sets` | (curl) | MSigDB mouse GMT files (Hallmark, GO BP, curated) into `cache/msigdb/` | |
| `signatures` | `05_signatures.py` | Per-spot scores: cell types, reactive astrocytes, disease-associated microglia, SenMayo, Reactome senescence, inflammatory response | `results/signature_scores.csv`, `plots/signatures_*.png` |
| `niches_hotspots` | `07_niches_hotspots.py` | Niches = k-means of the neighbourhood (2 rings) cell-type profile; Getis-Ord Gi* hotspots of the signatures | `results/niches.csv`, `results/niche_frequencies.csv`, `results/hotspots.csv` |
| `spatial_de` | `06_spatial_de.py` | PTX vs Ctrl spot by spot inside each domain (Wilcoxon), after depth equalization; DEG = padj < 0.05, \|log2FC\| > 0.25 and the same direction in all four PTX–Ctrl section pairs | `results/spatial_de.csv`, `results/spatial_de_summary.csv` |
| `enrichment` | `08_enrichment.py` | GSEA preranked per domain (Hallmark, GO BP) on the Wilcoxon statistic | `results/gsea.csv`, `plots/gsea_*.png` |
| `session_info`, `report` | `report.py` | Package versions and the HTML report | `reports/sessionInfo.txt`, `reports/report.html` |

## Key decisions

- **Low QC cutoffs**: white-matter spots have few UMIs; a 500-UMI cutoff removed the fiber tracts.
- **Domains**: 20 Leiden clusters → 8 anatomical domains (cortex, hippocampus, striatum, thalamus, hypothalamus,
  fiber tracts, ventricle/choroid plexus, meninges). A cluster of mitochondrial-dominated spots at the section
  borders is "Low quality" and excluded. One cluster (Pvalb+/Gad1+, reticular thalamic nucleus) is relabelled by
  hand (`domains.override`).
- **Depth equalization before the spot-level DE**: median UMIs per spot range from ~7 k (Ctrl1) to ~15 k (PTX1);
  without downsampling, the deeper PTX sections gave several-fold more up- than down-regulated genes everywhere.
- **Technical genes not tested**: mitochondrial, ribosomal, haemoglobin, *Malat1*, *Gm42418*, *Lars2*, *Cdr1os*.
- **Consistency across mice**: spots of one section are not independent replicates, so a DEG must also have every
  PTX section mean above (or below) every Ctrl section mean in that domain.

## Results (PTX vs Ctrl)

- 10,273 spots after QC (4 sections). Spatially variable genes are region markers (*Prkcd*, *Nrgn*, *Mbp*,
  *Slc17a7*, *Tcf7l2*…), and spots of both groups mix within domains after Harmony.
- **Hippocampus**: 18 up / 48 down consistent DEGs. Higher in PTX: astrocyte and microglia/complement genes
  (*Atp1a2*, *Kcnj10*, *Fam107a*, *Htra1*, *C1qb*, *B2m*) and *Ptgds*; lower: neuronal/synaptic genes (*Grin2b*,
  *Ddn*, *Map2*, *Camk2n1*, *Camkv*). GSEA: synapse/dendrite terms lower in PTX; coagulation/complement and
  interferon-α response higher.
- **Hotspots**: senescence (SenMayo) and reactive-astrocyte hotspots inside the hippocampus in both PTX sections
  (2–4% of the hippocampal spots) and rare or absent in the controls; the niche of reactive astrocytes +
  disease-associated microglia is more frequent in PTX (5.5–7.3% of the spots vs 2.8–4.5%).
- Oxidative phosphorylation is higher in PTX in most domains (possibly technical: tissue/RNA quality).
  Thalamus, hypothalamus and cortex have many DEGs, but these domains contain different nuclei/areas in each
  section, so part of the difference is anatomical.
- With n = 2 mice per group, all group differences are exploratory.

## Folder structure

```
.
├── Snakefile                    # Snakemake workflow (whole pipeline)
├── config.yaml                  # Samples/groups, QC, clustering, domain markers, signatures, niches, hotspots, DE, GSEA
├── envs/
│   ├── spatial.yaml             # Conda environment `spatial` (scanpy, squidpy, harmonypy, gseapy)
│   ├── spatial.linux-64.pin.txt # Exact package versions (linux-64)
│   └── report.yaml              # Python environment of the report rule
├── data/                        # AnnData objects and per-spot tables (generated, not versioned)
├── results/                     # Tables (.csv)
├── plots/                       # Figures (.png)
├── reports/                     # report.html, sessionInfo.txt
└── cache/                       # MSigDB GMT files (downloaded, not versioned)
```

Raw Space Ranger files (count matrices, spot positions, images; 371 MB) are not in the repository: they live in
`$DATA/GSE325554/GSE325554_RAW` (GEO `GSE325554_RAW.tar`, extracted).

## Running

```bash
conda activate genomic-variants      # Snakemake 9
cd spatial-transcriptomics/GSE325554
snakemake -n --use-conda             # dry-run
snakemake --use-conda --cores 4      # ~15 min
```

`$DATA` must point to the folder with `GSE325554/GSE325554_RAW`. The `gene_sets` rule needs internet access on
the first run. Changes in `config.yaml` do not trigger reruns by themselves: use `-R <rule>`.

## Data and citation

The analysis uses the public dataset [GSE325554](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE325554)
from NCBI GEO. Please cite the original authors when using these data.
