# Data profile (data-auditor) — for the statistical reviewer

Genes: raw/input -> tested -> Entrez (KEGG GSEA) ; STRING = DEGs mapped / DEGs. Library = sum of the input values.
Per-sample tables: samples_<project>.tsv.

| Dataset | n (ref / trt) | Sex | Library range | Input -> tested -> Entrez | STRING | Input type |
|---|---|---|---|---|---|---|
| GSE295281 (raw + tximport) | 6 Saline / 5 ACT | female (GEO protocol) | 28.4–37.7 M assigned reads; 30–41 M pairs; mapping 91.6–93.5%, ISR | 56,065 (22,944 all zero) -> 18,767 (>=10 in >=5) -> 16,321 | 541/670 | tximport, estimated counts + lengths (countsFromAbundance="no") |
| GSE178812 | 3 VEH / 3 CHEM (+3 MitoQ excluded) | male (data: Ddx3y ~55 CPM, Xist ~0; not in GEO) | 24.7–34.9 M | 24,421 rows -> 24,419 (2 dup symbols dropped) -> 15,139 (>=10 in >=3) -> 14,183 | 56/58 | integer counts, no mt- genes |
| GSE236404 | 10 VEH / 8 DOX (+8 DOX+ABT excluded) | male (GEO) | 14.8–20.3 M (normalized) | 24,012 rows -> 17,910 -> 14,569 (>=10 in >=8) -> 12,539; 1:1 ortholog 12,166 | 163/169 | normalized, non-integer; median-ratio size factors 0.99–1.02 |
| GSE267844 | 3 NC / 3 DTX (+3 DTX-ED excluded) | male (data: Eif2s3y, Kdm5d; not in GEO) | FPKM sums 461–546 k | 24,858 -> 13,869 (FPKM>=1 in >=3) -> 11,740; 1:1 ortholog 11,377 | 50/65 | FPKM; median-ratio factors 0.95–1.04 |
| GSE325554 | 2 Ctrl / 2 PTX (ABT, GCV excluded) | male, 9–10 mo, one batch 7/29/2021 (GEO) | 0.73 / 2.27 / 4.22 / 2.27 M UMI (Ctrl1, Ctrl2, PTX1, PTX2) | 32,285 -> 11,632 (>=10 in >=2) -> 11,488 | 4/4 | integer pseudobulk sums |
| GSE216146 | 3 PBS / 3 CIS; batch D20 1+1, D21 2+2 | female, 9 wk (GEO; Xist ~1,200 CPM) | 7.0–15.9 M UMI | 32,285 -> 14,789 (>=10 in >=3) -> 14,042 | 667/723 | integer pseudobulk sums; 965–2,612 cells/sample |

## Structure / outliers / hidden factors
- GSE295281: SRR33247678 (Saline 300) has Xist 0.46 CPM (others 450–715), no Y genes, lowest mean correlation (0.989), extreme on PC2 (24.9% var). Authors' deposited matrix agrees (Xist = 0). Mito share 12–15% Saline, 10–14% ACT. Cage (first digit of mouse id) nested in group. All 11 sample labels verified against the authors' count matrix.
- GSE178812: PC1 39.8%, PC2 28.7% (DOX_3 alone on PC2); groups not separated on PC1. Choroid-plexus genes (Ttr, Enpp2, Kl, Folr1) 20–100x higher in DOX_SH2, DOX_1, DOX_3. rRNA genes Rn45s/Mir6236 2.5x higher in all 3 VEH than in all 3 CHEM (perfect separation).
- GSE236404: PC1 (30%) correlates with mito transcript share r = -0.82 (p = 3e-5), not with group (p = 0.21). Mito share DOX 8.5% vs VEH 11.9% (MWU p = 0.068). Mean ribosomal-protein and nuclear OXPHOS expression correlate with mito share (r = 0.84 / 0.79).
- GSE267844: PC1 54%, groups mixed. Mito share 24–34% (NC2, DTXmodel1 high).
- GSE325554: Ctrl1 weak (median 2,616 UMI/spot vs 11–17 k; PC1 62.5%, Ctrl1 alone). Haemoglobin 10–40x higher in PTX.
- GSE216146: mito share D20 samples 10.7/13.0% vs D21 4.3–6.1% (batch, modelled). Share of used cells, mean PBS vs CIS: endothelial 7.2 vs 11.6%, microglia 27.8 vs 25.7%, neurons 5.9 vs 5.6%.
- meta_analysis: per-dataset log2FC/SE identical to each top_table.csv (diff < 1e-15); median SE GSE295281 0.088, GSE178812 0.113, GSE236404 0.135, GSE267844 0.176, GSE325554 0.354.
