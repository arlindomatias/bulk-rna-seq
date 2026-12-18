# Chemotherapy DEGs across datasets (meta-analysis)

One table with the differentially expressed genes (DEGs) of every DE project in this repository, and
their overlap between datasets.

**Report:** [arlindomatias.github.io/omics-analyses/bulk-rna-seq/meta_analysis/reports/report.html](https://arlindomatias.github.io/omics-analyses/bulk-rna-seq/meta_analysis/reports/report.html)

| Dataset | Project | Animals | Sex | Chemo | Treatment regimen | Interval from last dose to tissue collection | DEGs (up / down) |
|---|---|---|---|---|---|---|---|
| GSE295281 | [`../bulk_rna_seq_tximport`](../bulk_rna_seq_tximport) | C57BL/6J mouse (Jackson), 12 weeks at start | female | Doxorubicin + cyclophosphamide (AC), then paclitaxel (T); saline control | DOX 2 mg/kg + CYP 50 mg/kg i.p., once weekly ×4 (days 1, 7, 14, 21); then PTX 5 mg/kg i.p., once weekly ×4 (days 28, 35, 42, 49) | 31 days (derived) <sup>1</sup> | 194 / 295 |
| GSE178812 | [`../analysis_from_geo_data/GSE178812`](../analysis_from_geo_data/GSE178812) | C57BL/6J mouse (Jackson), ~4 months at injection; euthanized at 5 months | male | Doxorubicin; sham = PBS | Single dose of 10 mg/kg i.p. | ~1 month (derived) <sup>2</sup> | 5 / 37 |
| GSE236404 | [`../analysis_from_geo_data/GSE236404`](../analysis_from_geo_data/GSE236404) | Fischer 344 rat (NIA colonies), 6 months at start | male | Doxorubicin | DOX 2 mg/kg i.p., once weekly ×4 | Not reported for the RNA-seq rats; ≈ 3 weeks (derived estimate) <sup>3</sup> | 0 / 0 |
| GSE267844 | [`../analysis_from_geo_data/GSE267844`](../analysis_from_geo_data/GSE267844) | *Rattus norvegicus*; strain and age not reported | male (derived) <sup>4</sup> | Docetaxel (Qilu) | DTX 3 mg/kg i.p., once weekly ×4 | Not reported | 0 / 0 |
| GSE325554 | [`../analysis_from_geo_data/GSE325554`](../analysis_from_geo_data/GSE325554) | p16-3MR mouse (genetic background and supplier not reported), 3 months at start; GEO: 9–10 months at collection | male | Paclitaxel (vehicle: DMSO + saline) | PTX 5 mg/kg/day i.p., two 5-day cycles separated by 7 days (17 days from first to last dose, derived) | ≈ 6 months <sup>5</sup> | 3 / 1 |
| GSE216146 | [`../analysis_from_geo_data/GSE216146`](../analysis_from_geo_data/GSE216146) | C57BL/6J mouse (Jackson), 9 weeks | female | Cisplatin (PBS control) | 2.3 mg/kg i.p., days 1–5 and 11–15, with 5 days of rest in between | 7 days (derived) <sup>6</sup> | 308 / 226 |

**Notes**

"Derived" means the value was calculated from other reported information rather than stated directly by the source.

1. Last injection on day 49, euthanasia on day 80; same cohort.
2. From age at injection (~4 months) to age at euthanasia (5 months); exact number of days not reported.
3. Fig. 1a (experiment timeline): last DOX dose at the start of week 4, euthanasia at week 7.
4. Neither the GEO record nor any linked article states the sex of the GSE267844 rats. It is inferred from the expression data: the Y-linked genes *Eif2s3y* and *Kdm5d* are expressed in all six samples (control and docetaxel), which is expected in males. *Ddx3y*, *Uty* and *Xist* are not in the deposited FPKM table, so only two genes support the inference.
5. The text says "6 months after the PTX protocol"; it is unclear whether this counts from the start or the end of the protocol.
6. Last dose on day 15, collection on the "22nd day from the first" injection; the day-counting convention may shift this by ±1 day.

Nothing is refitted here: the workflow reads each project's `results/top_table.csv` and
`results/de_summary.tsv` and applies the same DEG rule as that project (`deg_criterion`, `deg_cutoff`,
`lfc_cutoff`, `lfc_column`: padj < 0.05 and |log2FC| > 0.5 on the apeglm-shrunken log2FC for DESeq2 and the limma
logFC for limma; GSE236404 and GSE267844 have no DEGs). The meta-analysis itself uses the unshrunk log2FC and its
SE of every tested gene. The run
stops if the DEG counts differ from `de_summary.tsv`. Rerun the DE projects first when their results change.

**Current result (2026-12-15, audit stage 5; six datasets).** Before pooling, the datasets barely agree: gene-level
Spearman correlations of the DE statistic range from -0.16 to 0.35 (only the two doxorubicin datasets, GSE178812 and
GSE236404, are clearly positive) and no camera gene set is nominally significant in the same direction in three or
more datasets. With the primary rule (genes in >= 3 datasets, Knapp-Hartung test, BH, |log2FC| > 0.5, replication in
>= 2 studies) there is **no meta DEG**; the former z-test rule gives 8 genes, about what the permutation null gives
(`results/meta_permutation.tsv`). See `reports/report.html`.

**Signatures and power (2026-12-17).** Nine pre-specified signatures (senescence, microglia, astrocytes,
oligodendrocytes, neurogenesis, interferon) plus two technical controls are scored in every dataset
(`results/signature_*.tsv`); none is consistent across datasets (no signature at BH < 0.05; the smallest
Knapp-Hartung p is the oligodendrocyte-marker set, p 0.038, q 0.34). Seven of the eleven lists are published sets:
MSigDB mouse v2026.2.Mm for senescence (`SAUL_SEN_MAYO`), interferon alpha, oxidative phosphorylation,
oligodendrocyte markers (`LEIN_OLIGODENDROCYTE_MARKERS`) and the cytoplasmic ribosomal proteins, and Liddelow et
al. 2017 (Extended Data Fig. 12a) for the A1, A2 and pan-reactive astrocyte cassettes. The DAM, homeostatic
microglia and adult-neurogenesis lists are still curated subsets, flagged in `data/signatures.tsv` and in the
report: the Keren-Shaul 2017 supplementary table could not be downloaded and MSigDB has no mouse set for them.
`results/power.tsv` gives the smallest |log2FC| each dataset could detect: datasets without DEGs exclude large
changes, not moderate ones.

**Cell-type deconvolution (2026-12-17).** `deconvolution` estimates the cell-type composition of every sample of
every dataset by non-negative least squares on marker genes, with the GSE216146 PBS (unstimulated) cells as the
reference (`results/deconvolution_*.tsv`, `plots/deconvolution.png`). On simulated mixtures the estimated and true
proportions correlate at r 0.82-0.87 per dataset (per cell type, from 0.98 for oligodendrocytes down to 0.70 for
immune cells and 0.49 for progenitors). None of the 53 treated-vs-control comparisons survives BH (7 are
nominally significant, about 2.7 expected by chance); the largest are fewer endothelial cells and more neurons in
GSE295281 and more pericytes in GSE216146. Absolute fractions are biased, because dissociation-based single-cell
data under-represent neurons, so only the group contrasts are interpretable; the reference also has no thalamic or
other neighbouring-tissue type, so composition cannot be separated from the dissection.

## Outputs

| File | Contents |
|---|---|
| `results/gene_map.csv` | Every gene tested in every dataset with its cross-dataset `key` (mouse Ensembl ID), `key_symbol` and `map_status` |
| `results/all_degs.csv` | One row per gene and dataset where it is a DEG: `key`, `key_symbol`, `SYMBOL`, `ENTREZID`, `ENSEMBL`, `dataset`, `species`, `contrast`, `method`, `direction`, `log2FoldChange`, `stat`, `stat_type`, `pvalue`, `padj`, `deg_criterion`, `n_datasets`, `datasets` |
| `results/meta_random_effects.csv` | Random-effects meta-analysis of every gene tested in ≥ 2 datasets: pooled log2FC, 95% CI, z, p, BH padj, `meta_deg`, Knapp-Hartung p, τ², I², Q, leave-one-out, per-dataset log2FC/SE, DEG status in each project |
| `results/pairwise_overlap.csv` | Shared DEGs of each pair of datasets (universe = keys tested in both), hypergeometric p, same/opposite direction |
| `results/design_table.tsv` | Design of every dataset side by side (species, tissue, method, group sizes, DEG rule) |
| `results/concordance_genes.tsv`, `results/concordance_sets.tsv` | Pairwise Spearman correlation of the DE statistic between datasets, at gene level and over camera gene sets |
| `results/overlap_directional.tsv` | Directional DEG overlap of each pair of datasets (same direction only), with BH over the tests |
| `results/meta_permutation.tsv`, `results/meta_lodo.tsv` | Permutation null for the number of meta DEGs; leave-one-dataset-out meta-analysis |
| `results/power.tsv` | Smallest detectable absolute log2FC per dataset (median SE per expression decile, 80% power) |
| `results/signature_scores.tsv`, `results/signature_effects.tsv`, `results/signature_meta.tsv` | Per-sample scores, per-dataset Hedges g and random-effects meta of the pre-specified signatures in `data/signatures.tsv` |
| `results/deconvolution_proportions.tsv`, `results/deconvolution_validation.tsv`, `results/deconvolution_tests.tsv` | NNLS cell-type proportions per sample, their validation on simulated mixtures and pseudobulk, and the treated-vs-control tests |
| `plots/deg_counts.png`, `plots/shared_degs_lfc.png` | DEGs per dataset; log2FC of the genes that are DEGs in more than one dataset |
| `plots/meta_volcano.png`, `plots/meta_forest.png` | Meta-analysis volcano; forest plot of the top meta DEGs |
| `plots/concordance.png`, `plots/power.png`, `plots/signatures.png`, `plots/deconvolution.png` | Between-dataset concordance; detectable effect size; signature effects; cell-type proportions |
| `reports/report.html`, `reports/sessionInfo*.txt` | Report and R sessions |

Identifiers missing from a project's table come from `org.Mm.eg.db` / `org.Rn.eg.db`; several IDs for one
gene are joined with `;`.

**Meta-analysis.** For every gene (key) tested in at least `meta.min_datasets` datasets, the
`log2FoldChange` and `lfcSE` of each dataset are combined by `metafor::rma` (random effects, τ² by REML, z
test, BH over genes). A meta DEG has padj < `meta.padj` and |pooled log2FC| > `meta.lfc`. Robustness
columns: Knapp-Hartung p (very conservative with 2–3 studies) and leave-one-out (largest p and sign flip when
each dataset is dropped; with 2 datasets, the p of the weaker dataset alone). The log2FC scales differ
slightly (DESeq2 on counts, limma on log2(normalized + 1)) and the treatments differ (AC-T vs doxorubicin).

**Gene matching.** Genes are matched across datasets and species by `key`, the Ensembl ID of the mouse
gene. Mouse genes use their own ID (GSE178812 symbols are mapped through `org.Mm.eg.db` when a symbol has
exactly one Ensembl ID); rat genes use their 1:1 mouse ortholog (`ortholog_one2one`) from Ensembl Compara
release 104, the release of the GSE236404 and GSE267844 rat IDs (rn6). Genes without a unique key (no 1:1 ortholog,
ambiguous symbol, or a key shared by two genes of one dataset) are not matched. When the Compara mouse ID
of a rat ortholog is in no mouse dataset (an older or alternative mouse gene ID, e.g. *Rps18*, *Fdps*), the rat gene
is re-keyed to the mouse gene with the same symbol (`map_status` `ortholog_1to1_symbol`). The `orthologs` rule
downloads the Compara tables once into `cache/compara/` (internet needed on the first run; delete the folder
to refresh). Ensembl BioMart is not used: it did not answer in November 2026.
`stat` is the DESeq2 Wald statistic or the limma moderated t (`stat_type`), so it is not on the same scale
across methods.

## Structure

```
.
├── Snakefile          # orthologs (download) -> gene_map (R) -> collect_degs (R) -> concordance, meta_random_effects,
│                   #   power, signatures, deconvolution (R) -> plots, report (Python)
├── config.yaml        # datasets (project folder, species, OrgDb, gene ID type, method, design); orthologs (Compara);
│                   #   meta (primary rule); deconvolution (reference, markers, validation)
├── data/              # signatures.tsv: the pre-specified gene signatures, one row per signature and gene, with its source
├── cache/compara/     # Ensembl Compara homology tables (downloaded, git-ignored)
├── cache/signatures/  # MSigDB mouse gene-set files used to build signatures.tsv (downloaded, git-ignored)
├── envs/              # limma (R + org.Mm.eg.db + org.Rn.eg.db), metafor (R + metafor), both pinned; report (Python)
├── results/, plots/, reports/
```

Scripts: [`../../scripts/meta/`](../../scripts/meta) (`gene_map.R`, `collect_degs.R`, `concordance.R`,
`meta_random_effects.R`, `power.R`, `signatures.R`, `deconvolution.R`, `plots.py`, `report.py`).

## Running

```bash
conda activate genomic-variants   # Snakemake 9
snakemake -n --use-conda
snakemake --use-conda --cores 1
```
