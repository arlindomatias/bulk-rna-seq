# GSE27422: cyclophosphamide and mouse peripheral blood leukocytes (two-colour microarray)

Differential expression of peripheral blood leukocytes (PBL) of DBA/2 mice, untreated vs 1, 2 and 5 days after
a single dose of cyclophosphamide (CTX, 83 mg/kg i.p.), from the raw GenePix files deposited in GEO.
[HTML report](reports/report.html).

## The paper

Moschella F, Valentini M, Aricò E, Macchia I, Sestili P, D'Urso MT, Alessandri C, Belardelli F, Proietti E.
*Unraveling cancer chemoimmunotherapy mechanisms by gene and protein expression profiling of responses to
cyclophosphamide.* Cancer Res 71 (2011) 3528–39,
[doi:10.1158/0008-5472.CAN-10-4523](https://doi.org/10.1158/0008-5472.CAN-10-4523), PMID 21444678.
GSE27422 is the blood part of SuperSeries GSE27440 (bone marrow and spleen are separate series).

- CTX modulated gene expression **early and transiently**: danger signals, pattern-recognition receptors,
  inflammatory mediators, growth factors, cytokines, chemokines and receptors, and a **Th17-related
  signature** (with more Th17, Th1 and activated CD25⁺CD4⁺Foxp3⁻ T cells).
- The authors place the best time for adoptive immunotherapy at about **day 1** after CTX.
- Authors' processing (GEO): LOWESS normalization of background-subtracted log2(Cy5/Cy3) in BRB-ArrayTools.

## Design and data

| | |
|---|---|
| Platform | GPL13209, MICROCRIBI Mouse 13K oligo array (Operon v1.1), spotted, 13,443 probes, 32 print-tip blocks (31 × 30) |
| Hybridization | Two-colour, **common reference**: sample in Cy5 (red), pool of untreated bone-marrow RNA in Cy3 (green) |
| Scanner | GenePix 4200A, GenePix Pro 6.0 (`.gpr`) |
| Groups | CTRL 4, CTX_D1 4, CTX_D2 4, CTX_D5 3 slides (one mouse per slide; day 5 replicate 2 is missing) |

**GEO shows 30 samples, but there are 15 slides.** Every probe is printed twice on each slide (same block, 15
rows apart), and GEO lists each slide twice ("Technical Replicate 1/2", files `_a`/`_b`): both GSMs carry the
**same `.gpr` file** (checked: 15/15 identical), and their VALUE columns are spot 1 and spot 2. This pipeline
reads each slide once and models the duplicate spots with `duplicateCorrelation`; using the 30 GSMs as samples
would be pseudo-replication. GEO also says the reference channel was "treated with 83 mg/kg
cyclophosphamide" in the treatment-protocol field, but describes it as a pool of **untreated** bone marrow;
the latter is taken as correct.

Raw files: `$DATA/GSE27422/GSE27422_RAW/*.gpr.gz` (30 files, 96 MB; downloaded by `prepare` when missing).

## Pipeline

| Rule | Script | Output |
|---|---|---|
| `prepare` | `../../scripts/microarray/01_prepare_genepix.R` | `data/rg_raw.rds`, `data/colData.csv`, `data/probe_annotation.csv`, `data/geo_values.csv`, `results/arrays.tsv` |
| `differential` | `../../scripts/microarray/02_differential_expression.R` | `results/de_<contrast>.csv`, `de_any_time.csv`, `de_summary.tsv`, `probe_filter.tsv`, `geo_value_check.tsv`, `normalized_M.csv`, QC/DE plots |
| `kegg_annotation` | (curl) | `cache/kegg/mmu_*.tsv` |
| `enrichment` | `../../scripts/microarray/03_enrichment.R` | `results/GSEA_GO_<contrast>.csv`, `GSEA_KEGG_<contrast>.csv`, `enrichment_STRING.csv`, `edges_PPI.csv`, `nodes_PPI.csv`, plots |
| `report` | `../../scripts/microarray/report.py` | `reports/report.html` |

Methods (all values in `config.yaml`):

1. GenePix median foreground/background; spots with flag ≤ −50 get weight 0.
2. Probe annotation: `.gpr` ID = platform Description; RefSeq (GB_LIST) → Entrez/symbol with `org.Mm.eg.db`,
   exact gene-name match as fallback (10,173 + 751 of 13,443 probes).
3. `backgroundCorrect(normexp, offset = 50)`, `normalizeWithinArrays(printtiploess)`,
   `normalizeBetweenArrays(scale)`.
4. Filter: Entrez ID and A above the 95th percentile of the empty spots (A = 7.0) in ≥ 3 arrays → 10,326 probes
   (9,846 genes).
5. limma on M with `~ 0 + group`, duplicate spots via `duplicateCorrelation` (consensus 0.33), contrasts
   CTX_Dx − CTRL, `eBayes(trend = TRUE, robust = TRUE)` (the residual SD falls with intensity, r = −0.66), plus
   an F-test across the three contrasts.
6. DE probe: FDR < 0.05 and |log2FC| > 1 (fallback to unadjusted p < 0.01 only if a contrast has no probe at FDR < 0.05).
7. GSEA (GO, KEGG) per contrast on the moderated t (one probe per Entrez ID, largest |t|); STRING v12
   (score ≥ 700) and pathview for the primary contrast (CTX_D1).

## Results (2026-11-21)

| Contrast | Probes FDR < 0.05 | DE up | DE down | GSEA GO / KEGG |
|---|---|---|---|---|
| CTX_D1 vs CTRL | 834 | 65 | 29 | 0 / 2 |
| CTX_D2 vs CTRL | 1,195 | 30 | 122 | 0 / 0 |
| CTX_D5 vs CTRL | 189 | 9 | 21 | 22 / 3 |
| F-test (any) | 1,905 | | | |

- PCA: D1 and D2 separate from the controls, D5 is back with them (early, transient response, as in the paper).
- D2 up: myeloid/neutrophil and inflammatory genes (*S100a9*, *Csf3r*, *Trem1*, *Il1rn*, *Chi3l1*, *Lrg1*,
  *Fpr2*, *Clec7a*, *Stat3*). D5 down: NK and B-cell genes (*Klrd1*, *Nkg7*, *Klra3*, *Ms4a1*, *Cd22*);
  GSEA D5: NK cytotoxicity and antigen presentation down. *Il17a* is higher at D1–D2 (paper's Th17 signature).
- Some strongly "DE" probes have non-blood gene names (e.g. *Lce1d*, *Fgf4*, *Myf6*, *Klk11*) at high
  intensity: probably cross-hybridization or outdated Operon v1.1 annotation; interpret single genes with care.
- Our probe-level M agrees with the authors' GEO values (Pearson 0.89–0.97 per array).
- GSEA finds few sets at D1/D2 although many probes are DE: the array covers ~9.8 k genes, and much of the
  D1/D2 change is small in fold change.

## Running

```bash
conda activate genomic-variants     # Snakemake 9
export DATA=/mnt/sda2/HD/Datasets   # raw files under $DATA/GSE27422/GSE27422_RAW
snakemake -n --use-conda
snakemake --use-conda --cores 2
```

Changing `de:` or `arrays:` in `config.yaml` does not trigger a rerun: use `--forcerun differential`.
