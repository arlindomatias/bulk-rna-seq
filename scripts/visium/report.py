"""HTML report of a Visium project: input -> QC -> domains -> spatial statistics -> signatures -> niches and
hotspots -> spot-level DE -> enrichment.

Run through Snakemake (rule `report`). Project-specific text comes from snakemake.params; every number is
computed from results/ and every figure is read from plots/.
"""
import os
import sys

import pandas as pd

sys.path.insert(0, os.path.join(snakemake.scriptdir, ".."))  # noqa: F821
from html_report import Report  # noqa: E402

inp, out, prm = snakemake.input, snakemake.output, snakemake.params  # noqa: F821
cfg = snakemake.config  # noqa: F821
P = "plots"
ref, trt = cfg["groups"]["reference"], cfg["groups"]["treatment"]
dcfg, ecfg = cfg["spatial_de"], cfg["enrichment"]


def read(name):
    return pd.read_csv(f"results/{name}")


samples, qc = read("samples.csv"), read("qc_summary.csv")
ann, comp = read("domain_annotation.csv"), read("domain_composition.csv")
svg, nhood = read("spatially_variable_genes.csv"), read("nhood_enrichment.csv")
sig_scores, sig_diff, sig_meta = read("signature_scores.csv"), read("signature_differences.csv"), read("signatures.csv")
niches, nfreq = read("niches.csv"), read("niche_frequencies.csv")
hot = read("hotspots.csv")
de, de_sum = read("spatial_de.csv"), read("spatial_de_summary.csv")
gsea = read("gsea.csv")

n_spots = int(qc["spots_kept"].sum())
domains = [d for d in dict.fromkeys(ann.sort_values("cluster")["domain"]) if d != "Low quality"]
tested = de_sum[de_sum["tested"]]
main = dcfg["volcano_domain"]
main_row = de_sum.set_index("domain").loc[main] if main in set(de_sum["domain"]) else None
fdr = ecfg["fdr"]

r = Report(prm.title, subtitle=prm.subtitle, code_files=list(inp.code))
r.kpis([
    (len(samples), f"sections ({', '.join(f'{(samples.group == g).sum()} {g}' for g in (ref, trt))})"),
    (f"{n_spots:,}", "spots after QC"),
    (len(domains), "anatomical domains"),
    (f"{int(tested['up'].sum()):,} / {int(tested['down'].sum()):,}", f"spot-level DEGs up / down in {trt} (all domains)"),
    (f"{int(main_row['up'])} / {int(main_row['down'])}" if main_row is not None else "-", f"DEGs up / down, {main}"),
    (f"{int((gsea['fdr'] < fdr).sum()):,}", f"GSEA domain x term hits (FDR < {fdr})"),
])

# ---------------------------------------------------------------- design
r.h2("Study design")
r.md(prm.design)
r.table(samples, "Sections used (`results/samples.csv`).")
r.md(prm.notes)
r.h3("Pipeline")
r.md(prm.pipeline)

# ---------------------------------------------------------------- QC
r.h2("Input data and quality control")
r.md(f"""
The Space Ranger outputs deposited in GEO (spots under the tissue × genes, spot positions, low-resolution H&E
image) are read for the {len(samples)} sections. A spot is kept with ≥ {cfg['qc']['min_counts']} UMIs,
≥ {cfg['qc']['min_genes']} detected genes and ≤ {cfg['qc']['max_pct_mt']}% mitochondrial UMIs; the UMI cutoff is
low on purpose, because white-matter spots (fiber tracts) have few UMIs and a stricter cutoff removes the whole
region. Genes detected in fewer than {cfg['qc']['min_spots_gene']} spots are dropped
({int(qc['genes_kept'].iloc[0]):,} genes kept). {n_spots:,} of {int(qc['spots_in_tissue'].sum()):,} spots pass.
""")
r.table(qc, "Spot QC per section (`results/qc_summary.csv`).")
depth = qc.set_index("sample")["median_umis"]
r.md(f"""
> **Depth differs between sections**: the median UMIs per spot go from {depth.min():,} ({depth.idxmin()}) to
> {depth.max():,} ({depth.idxmax()}). Spot-level tests favour the deeper sections, so the DE step downsamples all
> sections to the same median depth first (see *Spot-level differential expression*).
""")
r.figure(f"{P}/qc_violin.png", "UMIs, genes, % mitochondrial and % haemoglobin UMIs per spot; dashed lines are the QC cutoffs.")
r.figure(f"{P}/qc_spatial.png", "Depth of each spot on the tissue; red circles are spots removed by QC.")

# ---------------------------------------------------------------- domains
r.h2("Clustering and anatomical domains")
c = cfg["clustering"]
r.md(f"""
Counts are normalized to {c['target_sum']:,} per spot and log-transformed. {c['n_top_genes']:,} highly variable
genes (Seurat v3, per section) go into a {c['n_pcs']}-component PCA, corrected for the section with Harmony (each
section is one mouse, cut at a different level and angle). Leiden clustering (resolution {c['resolution']}) on the
kNN graph gives {len(ann)} clusters. Each cluster is labelled with the brain region whose marker set scores
highest in it (`domains.markers` in `config.yaml`); clusters whose top markers are mostly mitochondrial genes are
labelled *Low quality* (damaged tissue at the section borders) and left out of the comparisons.
{int(ann['overridden'].sum())} cluster(s) were relabelled by hand (`domains.override`).
""")
r.figure(f"{P}/umap.png", "UMAP of the spots after Harmony, coloured by domain, section and group. Sections and groups mix within domains.")
r.figure(f"{P}/clusters_spatial.png", "Leiden clusters on the H&E image of each section.")
r.figure(f"{P}/domain_scores.png", "Mean standardized marker score of each region in each cluster; the box marks the automatic label.")
r.table(ann[["cluster", "domain", "auto_domain", "overridden", "n_spots", "top_markers"]],
        "Cluster annotation (`results/domain_annotation.csv`).")
r.figure(f"{P}/domains_spatial.png", "Anatomical domains on the tissue.")
r.figure(f"{P}/cluster_markers_dotplot.png", "Top three markers of each cluster (Wilcoxon, `results/cluster_markers.csv`).")
piv = comp.pivot(index="domain", columns="sample", values="spots")
r.figure(f"{P}/domain_composition.png", "Fraction of the spots of each section in each domain.")
r.md("""
The sections do not contain the same regions in the same proportions (different cutting levels), so any
comparison between groups is done **inside a domain**, never on whole sections.
""")
r.table(piv.reset_index(), "Spots per domain and section (`results/domain_composition.csv`).", collapsed=True)

# ---------------------------------------------------------------- SVG
r.h2("Spatially variable genes")
sc = cfg["spatial"]
n_sig = int(svg["sig_all_sections"].sum())
r.md(f"""
Moran's I measures how similar the expression of a gene is between neighbouring spots (Visium grid,
{sc['n_rings']} ring). It was computed for the {len(svg):,} highly variable genes in each section separately;
{n_sig:,} genes are significant (BH FDR < 0.05) in every section. The top genes are region markers (thalamus,
cortex, white matter, striatum), which shows that the spatial structure is captured.
""")
r.figure(f"{P}/svg_spatial.png", "Top spatially variable genes (mean Moran's I) on every section.")
r.table(svg.head(20)[["gene", "mean_I", f"mean_I_{ref}", f"mean_I_{trt}", "delta_I", "sig_all_sections"]],
        "Top 20 spatially variable genes (`results/spatially_variable_genes.csv`).")
d_up = svg.nlargest(10, "delta_I")[["gene", f"mean_I_{ref}", f"mean_I_{trt}", "delta_I"]]
d_dn = svg.nsmallest(10, "delta_I")[["gene", f"mean_I_{ref}", f"mean_I_{trt}", "delta_I"]]
r.md(f"""
**Change of spatial pattern after paclitaxel.** Comparing the mean Moran's I of the {trt} and {ref} sections shows
genes whose spatial organisation differs between groups. Most genes lie on the diagonal. The genes far from it are
mostly markers of small nuclei (e.g. {', '.join(f'*{g}*' for g in d_up['gene'].head(4))} higher in {trt};
{', '.join(f'*{g}*' for g in d_dn['gene'].head(4))} higher in {ref}), which are present in some sections and not
in others. They reflect the cutting level more than the treatment.
""")
r.figure(f"{P}/svg_moran_groups.png", f"Mean Moran's I in the {ref} vs {trt} sections; labelled genes have the largest differences.")
r.table(pd.concat([d_up, d_dn]), f"Largest differences of Moran's I ({trt} − {ref}).", collapsed=True)
r.h3("Neighbourhood enrichment of the domains")
r.md("Permutation z-scores of how often spots of two domains touch, compared with random labels (all sections). Positive values on the diagonal mean compact domains.")
r.figure(f"{P}/nhood_enrichment.png", "Neighbourhood enrichment of the anatomical domains (`results/nhood_enrichment.csv`).")

# ---------------------------------------------------------------- signatures
r.h2("Cell types, glial reactivity and senescence")
r.md("""
Visium spots (55 µm) hold several cells, so cell types are estimated per spot by gene-set scores (scanpy
`score_genes`: mean expression of the set minus a matched random set). Cell types use short marker lists; the
senescence and inflammation scores use MSigDB mouse sets (SenMayo = `SAUL_SEN_MAYO`, Reactome cellular
senescence, Hallmark inflammatory response). The mean score of the spots of a domain in each section is the
unit of comparison: one value per mouse.
""")
r.table(sig_meta, "Signatures and genes found in the data (`results/signatures.csv`).")
r.figure(f"{P}/cell_types_domains.png", "Cell-type scores per domain (z across domains): the expected cell types dominate each region.")
r.figure(f"{P}/signatures_spatial.png", "Senescence (SenMayo), reactive astrocyte and disease-associated microglia scores and single genes on the tissue.")
r.figure(f"{P}/signatures_by_domain.png", f"Mean score per section in each domain ({ref} blue, {trt} red).")
sd = sig_diff.copy()
sd = sd[sd["domain"].isin(domains)]
big = sd.reindex(sd["diff"].abs().sort_values(ascending=False).index).head(12)
r.table(big, f"Largest differences of the group means ({trt} − {ref}) of the section scores (`results/signature_differences.csv`). "
        "With two sections per group these are descriptive.")

# ---------------------------------------------------------------- niches
r.h2("Spatial niches")
ncfg = cfg["niches"]
r.md(f"""
A niche describes the **microenvironment** of a spot rather than the spot itself: the cell-type scores are
averaged over the spot and its neighbours within {ncfg['n_rings']} rings of the Visium grid (~19 spots,
~0.4 mm across), and the profiles of all spots are clustered into {ncfg['n_niches']} niches (k-means).
Niches cut across the anatomical domains (e.g. glia-rich borders, vascular/meningeal surfaces).
""")
r.figure(f"{P}/niches_spatial.png", "Niches on the tissue.")
r.figure(f"{P}/niche_profiles.png", "Left: niche centroids (neighbourhood cell-type scores). Right: niche composition of each domain.")
r.table(niches, "Niches (`results/niches.csv`).")
nf = nfreq.pivot(index="niche", columns="sample", values="fraction")
nf[f"mean_{ref}"] = nfreq[nfreq["group"] == ref].groupby("niche")["fraction"].mean()
nf[f"mean_{trt}"] = nfreq[nfreq["group"] == trt].groupby("niche")["fraction"].mean()
nf["diff"] = nf[f"mean_{trt}"] - nf[f"mean_{ref}"]
r.figure(f"{P}/niche_frequencies.png", "Fraction of the spots of each section in each niche.")
r.table(nf.reset_index().round(4), "Niche frequencies per section and group means (`results/niche_frequencies.csv`). "
        "Differences in niche frequencies also follow the regions present in each section.")
r.figure(f"{P}/niche_nhood_groups.png", f"Neighbourhood enrichment of the niches in the {ref} and {trt} sections and their difference "
         "(`results/niche_nhood_enrichment.csv`).")

# ---------------------------------------------------------------- hotspots
r.h2("Hotspots of senescence and glial reactivity")
hcfg = cfg["hotspots"]
whole = hot[hot["domain"] == "Whole section"].pivot(index="signature", columns="sample", values="fraction")
whole[f"mean_{ref}"] = whole[[s for s in whole.columns if s in set(samples.loc[samples.group == ref, 'sample'])]].mean(axis=1)
whole[f"mean_{trt}"] = whole[[s for s in whole.columns if s in set(samples.loc[samples.group == trt, 'sample'])]].mean(axis=1)
r.md(f"""
The local Getis-Ord Gi\\* statistic finds **clusters of spots with high scores** (hotspots), not just high spots:
for each spot it compares the sum of the score over the spot and its neighbours ({hcfg['n_rings']} ring) with the
section mean. Spots with a one-sided BH FDR < {hcfg['fdr']} are hotspots. The fraction of spots in hotspots is
compared per section and per domain.
""")
r.figure(f"{P}/hotspots_spatial.png", "Hotspots (pink) of each signature on each section.")
r.table((100 * whole).round(2).reset_index(), "% of the spots of each section in hotspots (`results/hotspots.csv`).")
r.figure(f"{P}/hotspot_fractions.png", f"% of spots in hotspots per domain and section ({ref} blue, {trt} red).")

# ---------------------------------------------------------------- DE
r.h2("Spot-level differential expression")
r.md(f"""
{trt} and {ref} are compared **inside each anatomical domain, spot by spot** (no pseudobulk):

1. **Depth equalization**: the counts of each section are downsampled to the median UMIs per spot of the shallowest
   section, then normalized again. Without it, the deeper {trt} sections gave several-fold more up- than
   down-regulated genes in every domain.
2. **Genes tested**: expressed in ≥ {100 * dcfg['min_pct']:.0f}% of the domain spots of either group. Mitochondrial, ribosomal,
   haemoglobin and technical transcripts (`spatial_de.exclude_genes`, e.g. *Malat1*, *Gm42418*) are not tested:
   in a first run they dominated the results (tissue quality and blood content, not biology).
3. **Test**: Wilcoxon rank-sum of the spots ({trt} vs {ref}); log2FC of the spot means.
4. **DEG**: padj < {dcfg['padj']}, |log2FC| > {dcfg['lfc']} **and** consistent across mice: the domain mean of every {trt}
   section is above (up) or below (down) that of every {ref} section. The spots of one section are not independent
   replicates, so the spot p-values alone overstate the evidence; the consistency rule asks every one of the four
   {trt}–{ref} section pairs to agree.

A domain is tested when every section has ≥ {dcfg['min_spots']} spots in it.
""")
r.table(de_sum, "DEGs per domain (`results/spatial_de_summary.csv`). `padj_lfc_only`: genes passing padj and log2FC before the consistency rule.")
r.figure(f"{P}/spatial_de_counts.png", "Consistent DEGs per domain.")
r.figure(f"{P}/spatial_de_volcano.png", "Volcano plots per domain; coloured genes are consistent DEGs.")
r.figure(f"{P}/spatial_de_genes.png", f"Top DEGs of the {main} on the tissue (only the domain spots are coloured).")
cols = ["gene", "log2FC", "padj", f"pct_{ref}", f"pct_{trt}", "consistent"]
for dom in tested["domain"]:
    d = de[(de["domain"] == dom) & (de["DEG"] != "no")]
    if d.empty:
        continue
    up = d[d["DEG"] == "up"].nsmallest(15, "padj")[cols]
    dn = d[d["DEG"] == "down"].nsmallest(15, "padj")[cols]
    r.h3(f"DEGs: {dom}")
    r.md(f"{(d['DEG'] == 'up').sum()} up and {(d['DEG'] == 'down').sum()} down in {trt}. Up: "
         + ", ".join(f"*{g}*" for g in up["gene"].head(12)) + ". Down: " + ", ".join(f"*{g}*" for g in dn["gene"].head(12)) + ".")
    r.table(pd.concat([up, dn]), f"Top consistent DEGs in the {dom} (`results/spatial_de.csv`).", collapsed=dom != main)

# ---------------------------------------------------------------- enrichment
r.h2("Gene-set enrichment")
r.md(f"""
Within each tested domain, all tested genes are ranked by the Wilcoxon statistic ({trt} vs {ref}) and analysed by
GSEA preranked (gseapy, {ecfg['permutations']} permutations, set size {ecfg['min_size']}–{ecfg['max_size']}) against
the MSigDB mouse Hallmark and GO biological process collections (release {ecfg['msigdb_release']}).
""")
cnt = (gsea[gsea["fdr"] < fdr].assign(direction=lambda x: (x["NES"] > 0).map({True: f"up in {trt}", False: f"down in {trt}"}))
       .groupby(["collection", "domain", "direction"]).size().unstack(fill_value=0).reset_index())
r.table(cnt, f"Gene sets at FDR < {fdr} per domain (`results/gsea.csv`).")
r.figure(f"{P}/gsea_hallmark.png", "Hallmark NES per domain.")
r.figure(f"{P}/gsea_go.png", "Top GO biological process terms per domain.")
if main in set(gsea["domain"]):
    g = gsea[(gsea["domain"] == main) & (gsea["fdr"] < fdr)].sort_values("fdr")
    r.table(g[["collection", "term", "NES", "fdr", "tag_pct"]].head(30), f"Gene sets at FDR < {fdr} in the {main} (top 30).")

# ---------------------------------------------------------------- interpretation
r.h2("Interpretation and limitations")
r.md(prm.interpretation)
r.md(prm.links)

r.appendix(
    outputs=[
        ("results/samples.csv, results/qc_summary.csv", "Sections and spot QC"),
        ("results/cluster_markers.csv, results/domain_annotation.csv", "Cluster markers and anatomical labels"),
        ("results/spots.csv", "Every spot: section, position, QC metrics, cluster, domain"),
        ("results/domain_composition.csv", "Spots per domain and section"),
        ("results/spatially_variable_genes.csv", "Moran's I per section and group"),
        ("results/nhood_enrichment.csv", "Neighbourhood enrichment of the domains"),
        ("results/signature_scores.csv, results/signature_differences.csv", "Signature scores per section and domain"),
        ("results/niches.csv, results/niche_frequencies.csv, results/niche_nhood_enrichment.csv", "Spatial niches"),
        ("results/hotspots.csv", "Gi* hotspot fractions per section and domain"),
        ("results/spatial_de.csv, results/spatial_de_summary.csv", "Spot-level DE per domain"),
        ("results/gsea.csv", "GSEA per domain"),
        ("data/*.h5ad, data/spot_scores.csv, data/spot_niches_hotspots.csv", "Intermediate objects (not versioned)"),
    ],
    env_files=list(inp.envs),
    config_files=list(inp.config),
    session_file=inp.session,
)
r.write(out.html)
