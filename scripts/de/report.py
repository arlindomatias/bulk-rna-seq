"""HTML report for a DE (DESeq2 or limma) + enrichment project: input → QC → DE → GSEA → STRING.

Run through Snakemake (`script:` directive, rule `report`). Everything specific to a project comes
from `snakemake.params` (title, design text, cutoffs, notes) and the config (`de.method`, organism),
so the same script is used by bulk_rna_seq_tximport, GSE178812 (DESeq2) and GSE236404 (limma).
It only reads plots/ and results/.
"""
import glob
import os
import sys

import pandas as pd

# Shared report module: <repository>/scripts/html_report.py (this script lives in scripts/de/).
sys.path.insert(0, os.path.join(snakemake.scriptdir, ".."))  # noqa: F821
from html_report import Report  # noqa: E402
from annotation_snapshots import de_snapshots  # noqa: E402

inp, out, prm = snakemake.input, snakemake.output, snakemake.params  # noqa: F821
P = "plots"
padj_cut, lfc_cut = float(prm.padj), float(prm.lfc)
trt, ref = prm.treatment, prm.reference
cfg = snakemake.config  # noqa: F821
ecfg = cfg.get("enrichment", {})
n_gsea_plot = ecfg.get("gsea_plot_top_n", 3)
limma = cfg.get("de", {}).get("method", "deseq2") == "limma"
value_name = cfg.get("input", {}).get("value_name", "normalized counts")  # limma projects: FPKM, normalized counts
kegg_org = ecfg.get("organism_kegg", "mmu")
species = ecfg.get("species_name", "Mus musculus")


def read_csv(path):
    try:
        return pd.read_csv(path)
    except (pd.errors.EmptyDataError, FileNotFoundError):
        return pd.DataFrame()


coldata = read_csv(inp.coldata)
tt = read_csv(inp.top_table)
go = read_csv(inp.go)
kegg = read_csv(inp.kegg)
string = read_csv(inp.string)
nodes = read_csv(inp.nodes)
edges = read_csv(inp.edges)

tested = len(tt)  # every gene in top_table was tested (padj is NA after independent filtering)
# Same rule as deg_criterion() in 00_common.R: padj < cutoff and |log2FC| > cutoff, with the apeglm-shrunken
# fold change for DESeq2 and the limma logFC for limma. No fallback: no gene at padj < cutoff = no DEGs.
lfc_col = "log2FoldChange" if limma else "log2FoldChange_shrunk"
lfc_text = "log2FC" if limma else "log2FC (apeglm)"
deg = tt[(tt["padj"] < padj_cut) & (tt[lfc_col].abs() > lfc_cut)]
up = deg[deg[lfc_col] > 0]
down = deg[deg[lfc_col] < 0]
padj_only = int((tt["padj"] < padj_cut).sum())


def sig(df, col="p.adjust"):
    return df[df[col] < 0.05] if len(df) and col in df else df.iloc[0:0]


go_sig, kegg_sig = sig(go), sig(kegg)


def read_input(name, **kw):
    """Optional input of the report rule (absent in older Snakefiles)."""
    path = getattr(inp, name, None)
    if not path:
        return pd.DataFrame()
    try:
        return pd.read_csv(path, **kw)
    except (pd.errors.EmptyDataError, FileNotFoundError):
        return pd.DataFrame()


marker_tests = read_input("marker_tests", sep="\t")
cam_kegg, cam_go = read_input("camera_kegg"), read_input("camera_go")
sens = read_input("sensitivity", sep="\t")
sens_cam = read_input("sensitivity_camera")
string_sig = sig(string, "fdr")
groups = coldata["group"].value_counts() if "group" in coldata else pd.Series(dtype=int)

# Contrast and group sizes, added to the caption of every DE and enrichment figure.
contrast_n = f"{trt} (n = {groups.get(trt, 0)}) vs {ref} (n = {groups.get(ref, 0)})"
covariates = cfg.get("covariates") or []
shape_text = f" Point shape: {covariates[0]} (covariate of the model)." if covariates else ""
annot_text = f" Annotated with the group and {', '.join(covariates)}." if covariates else ""

r = Report(prm.title, subtitle=prm.subtitle, code_files=list(inp.code))
r.kpis([
    (len(coldata), "samples"),
    (f"{tested:,}", "genes tested"),
    (f"{len(up):,}", f"up in {trt}"),
    (f"{len(down):,}", f"down in {trt}"),
    (f"{len(go_sig):,} / {len(kegg_sig):,}", "GSEA terms GO / KEGG (padj < 0.05)"),
    (f"{len(nodes):,}", "DEGs mapped to STRING"),
])

# ---------------------------------------------------------------- summary
summary_panel = getattr(inp, "summary_panel", None)
if summary_panel:
    r.h2("Summary")
    r.figure(summary_panel, f"One-page summary of {trt} vs {ref}: (A) PCA, (B) volcano and (C) heatmap with the DEG rule "
             "of every project, (D, E) the top GO BP and KEGG sets of the preranked GSEA by NES. The caption under D/E "
             "gives the camera result and any composition warning; the sections below explain each part.",
             optional=True, code=["summary_panel"])

# ---------------------------------------------------------------- design
r.h2("Study design")
r.md(prm.design)
r.md("\n".join(f"* **{g}**: {groups.get(g, 0)} samples." for g in (ref, trt)))
if prm.notes:
    r.md(prm.notes)

if limma:
    model_name, rank_stat = "limma-trend", "moderated t statistic"
    weights = " with sample quality weights (`arrayWeights`)" if cfg.get("de", {}).get("array_weights") else ""
    model_text = (f"`lmFit` on log2({value_name} + 1){weights} and `eBayes(trend = TRUE, robust = TRUE)` "
                  "(the prior variance follows the mean-variance trend)")
else:
    model_name, rank_stat = "DESeq2", "Wald statistic"
    model_text = f'`fitType = "{cfg.get("de", {}).get("fit_type", "parametric")}"`'

r.h2("Pipeline")
r.md(prm.pipeline)
r.md(f"""
Shared settings:

* **Filter:** {prm.filter_text}
* **{model_name}:** {model_text}, {ref} as reference. Positive log2FC = higher in **{trt}**.
  DEGs: `padj < {padj_cut}` and `|{lfc_text}| > {lfc_cut}`, the same rule in every project of the repository.
  The fold-change cut is a magnitude filter, not a tested hypothesis.
* **GSEA:** genes ranked by the {rank_stat}; GO (BP, CC, MF) and KEGG (`{kegg_org}`) with clusterProfiler,
  Benjamini-Hochberg adjustment, fixed seed. Positive NES = enriched in {trt}.
* **STRING:** v{ecfg.get("string_version")}, *{species}*, combined score ≥ {ecfg.get("string_score")}, all tested
  genes as background.
""")

# ---------------------------------------------------------------- input
r.h2("Input data")
r.md(prm.input_text)
if prm.upstream_qc and os.path.exists(prm.upstream_qc):
    up_qc = pd.read_csv(prm.upstream_qc, sep="\t", dtype={"mouse_id": str})
    r.table(up_qc[["run", "condition", "mouse_id", "num_processed", "percent_mapped", "library_type"]],
            "Read pairs and Salmon mapping rate per sample (from the upstream project).", digits=4)
# Optional input-step table and figure (e.g. the Visium spot selection of the pseudobulk projects).
input_table = getattr(prm, "input_table", "")
if input_table and os.path.exists(input_table):
    r.table(pd.read_csv(input_table), getattr(prm, "input_table_caption", ""), digits=3)
input_figure = getattr(prm, "input_figure", "")
if input_figure and os.path.exists(input_figure):
    r.figure(input_figure, getattr(prm, "input_figure_caption", ""))
show_cols = [c for c in coldata.columns if c not in ("fastq_1", "fastq_2", "md5_1", "md5_2")]
r.table(coldata[show_cols], "Samples used in the model (`data/colData.csv`).", collapsed=True)

# ---------------------------------------------------------------- QC
r.h2("Quality control")
r.md("""
These plots check the normalized data before testing. Samples should have similar count
distributions, and replicates of the same group should be close in the PCA and distance heatmap.
""")
r.h3("Count distributions")
r.figure(f"{P}/density_counts.png", "Density of normalized log counts per sample.", optional=True)
r.figure(f"{P}/boxplot.png", "Normalized log counts per sample, colored by group.", optional=True)
r.h3("Sample similarity")
if limma:
    r.figure(f"{P}/pca.png", f"PCA of log2({value_name} + 1), 500 most variable genes.{shape_text}",
             width="80%", optional=True)
    r.figure(f"{P}/sample_distances.png", f"Euclidean distances between samples (log2 {value_name}).{annot_text}",
             width="75%", optional=True)
else:
    r.figure(f"{P}/pca_vst.png", f"PCA of variance-stabilized counts (VST).{shape_text}", width="80%", optional=True)
    r.figure(f"{P}/sample_distances.png", f"Euclidean distances between samples (VST).{annot_text}", width="75%", optional=True)
if snakemake.config.get("plots", {}).get("marker_genes"):  # noqa: F821
    r.h3("Marker genes")
    r.figure(f"{P}/marker_genes.png",
             "Normalized counts of sex and cell-type marker genes per sample.", optional=True)
r.h3("Model fit")
if limma:
    if cfg.get("de", {}).get("array_weights"):   # all weights are 1 when it is off: nothing to show
        r.figure(f"{P}/sample_weights.png", "Sample weights used in the limma fit (arrayWeights; "
                 "1 = average quality, lower = less consistent with its group).", width="75%", optional=True)
    r.figure(f"{P}/mean_variance.png", "limma-trend: residual standard deviation (sqrt sigma) vs average "
             "log2 expression, with the fitted prior trend.", width="70%", optional=True)
else:
    r.figure(f"{P}/dispersion_plot.png", "DESeq2 dispersion estimates and fitted trend.", width="70%", optional=True)
    r.figure(f"{P}/cooks_distance.png", "Cook's distance per sample (outlier counts).", optional=True)

r.h3("Sample composition QC")
r.md("""
A difference between groups in which tissue the samples contain appears as differential expression. Each
sample is scored for marker sets of the regions next to the hippocampus and of common contaminants (mean
z-score of the log expression of the set's genes; sets in `qc.marker_sets` of `config.yaml`), and the scores
are compared between groups with a Welch t test. The mitochondrial read fraction, PCs and cell-type fractions
of the same samples are in `results/sample_qc.tsv`.
""")
r.figure(f"{P}/marker_scores.png", "Marker scores per sample and group (* = BH-adjusted p < 0.05 with at least 3 "
         "genes; † = the two groups do not overlap, which with few samples also happens by chance).",
         optional=True, code=["marker_scores"])
if len(marker_tests):
    flagged = marker_tests[marker_tests["flag"].astype(bool)]
    nominal = marker_tests[(marker_tests["welch_p"] < 0.05) & ~marker_tests["flag"].astype(bool)]
    if len(flagged):
        names_f = ", ".join(f"**{s}**" for s in flagged["marker_set"])
        r.md(f"""
> **Warning: marker sets that differ between groups:** {names_f} (BH-adjusted Welch p < 0.05 over the
> marker sets, at least 3 genes). DEGs and enriched terms
> that belong to these tissues may reflect sample composition rather than expression changes inside the
> hippocampus; see the sensitivity analyses below.
""")
    else:
        r.md("No marker set (with at least 3 genes) differs between the groups after BH adjustment.")
    if len(nominal):
        r.md("Nominal differences only (Welch p < 0.05, not after BH or fewer than 3 genes): "
             + ", ".join(nominal["marker_set"]) + ".")
    sep_only = marker_tests[marker_tests["groups_separated"].astype(bool) & ~marker_tests["flag"].astype(bool)]
    if len(sep_only):
        r.md("Groups do not overlap, without a BH-significant difference: " + ", ".join(sep_only["marker_set"])
             + ". With few samples per group this also happens by chance and is only a hint.")
    skipped = [s for s in cfg.get("qc", {}).get("marker_sets", {}) if s not in set(marker_tests["marker_set"])]
    if skipped:
        r.md("Marker sets not scored (fewer than 2 of their genes passed the expression filter): "
             + ", ".join(skipped) + ".")
    r.table(marker_tests[["marker_set", "genes_found", "mean_score_reference", "mean_score_treated",
                          "difference", "median_log2FC", "welch_p", "welch_padj", "groups_separated"]],
            f"Marker-set scores: mean per group ({ref}, {trt}), difference, median log2FC of the set's genes "
            "and Welch t test with BH over the sets (`results/marker_tests.tsv`).", digits=3)

# ---------------------------------------------------------------- DE


def de_figure(path, caption, **kw):
    """Figure of the treated-vs-control comparison: the caption names the contrast and the group sizes."""
    r.figure(path, f"{caption} {contrast_n}.", **kw)


r.h2("Differential expression")
if not len(deg):
    n_p01 = int((tt["pvalue"] < 0.01).sum())
    r.md(f"""
> **No differentially expressed genes.** {tested:,} genes were tested and none reaches `padj < {padj_cut}`
> with `|{lfc_text}| > {lfc_cut}` (smallest padj: {tt["padj"].min():.3g}; {padj_only:,} gene{"" if padj_only == 1 else "s"} at
> `padj < {padj_cut}` without the fold-change cut). For reference, {n_p01:,} genes have an unadjusted
> p < 0.01, against about {round(0.01 * tested):,} expected by chance. With the sample size of this dataset the
> test cannot separate gene-level changes from noise, which is not the same as showing that there is no
> effect. The heatmap shows the top-ranked genes only for orientation, the STRING analysis is skipped, and
> GSEA (below) uses the full ranking, not a DEG list.
""")
else:
    r.md(f"""
{tested:,} genes were tested. **{len(deg):,} genes** pass `padj < {padj_cut}` and `|{lfc_text}| > {lfc_cut}`:
**{len(up):,} up** and **{len(down):,} down** in {trt}. Without the fold-change cutoff,
{padj_only:,} genes have `padj < {padj_cut}`.
""")
de_figure(f"{P}/volcano.png", f"Volcano plot: {lfc_text} vs adjusted p-value; colors = DEGs.", optional=True)
if limma:
    de_figure(f"{P}/MAplot.png", "MA plot: average log2 expression vs log2 fold change.", optional=True)
    de_figure(f"{P}/heatmap.png", ("DEGs" if len(deg) >= 2 else "Top-ranked genes by p-value (fewer than 2 DEGs)")
             + f", row z-scores of log2 {value_name}.", optional=True)
else:
    de_figure(f"{P}/MAplot.png", "MA plot: mean expression vs shrunken log2 fold change.", optional=True)
    de_figure(f"{P}/heatmap.png", ("DEGs" if len(deg) >= 2 else "Top-ranked genes by p-value (fewer than 2 DEGs)")
             + ", row z-scores of VST counts.", optional=True)
r.h3("P-value diagnostics")
r.md("Under the null hypothesis unadjusted p-values are uniform: the histogram is flat at the dashed line, "
     "and true effects add a peak near zero. A QQ plot that follows the diagonal for most genes and lifts "
     "off at the end shows the same thing.")
de_figure(f"{P}/pvalue_histogram.png", "Histogram of unadjusted p-values (dashed line: expected count per bin "
         "under the null).", width="70%", optional=True)
de_figure(f"{P}/QQPlot.png", "QQ plot of p-values.", width="60%", optional=True)

r.h3("Top genes")
gene_col = "SYMBOL"
cols = [c for c in ["gene_id", gene_col, "baseMean", "log2FoldChange", "log2FoldChange_shrunk",
                    "pvalue", "padj"] if c in tt]
if len(deg):
    r.table(up.sort_values("padj")[cols], f"Top up-regulated genes in {trt} (by padj).", max_rows=15)
    r.table(down.sort_values("padj")[cols], f"Top down-regulated genes in {trt} (by padj).", max_rows=15)
else:
    r.table(tt.sort_values("pvalue")[cols], "Top-ranked genes by unadjusted p-value (none is significant).",
            max_rows=15)
r.md("The full table is `results/top_table.csv`.")

# ---------------------------------------------------------------- GSEA
r.h2("Gene set enrichment (GSEA)")
if len(go):
    n_go_up = int((go_sig["NES"] > 0).sum())
    r.md(f"""
GSEA uses all tested genes, so it also catches pathways where many genes change a little.
**{len(go_sig):,} GO terms** have `padj < 0.05` ({n_go_up} enriched in {trt}, {len(go_sig) - n_go_up} in {ref}).
""")
r.h3("GO")
de_figure(f"{P}/dotplot_GO.png", "Top 10 GO terms per ontology and direction (activated: NES > 0, higher in the treated group; suppressed: NES < 0).", optional=True)
de_figure(f"{P}/ridge.png", f"Distribution of the ranking statistic ({rank_stat}) of the core genes of each term.",
         optional=True)
de_figure(f"{P}/emaplot.png", "Enrichment map: terms that share genes are linked.", optional=True)
de_figure(f"{P}/cnet.png", f"Gene-concept network of the top terms; genes colored by log2 fold change "
         f"(red = higher in {trt}, blue = lower).", optional=True)
de_figure(f"{P}/gsea.png", f"Running enrichment score of the {n_gsea_plot} most significant GO terms.", optional=True)
gsea_cols = [c for c in ["ONTOLOGY", "ID", "Description", "setSize", "NES", "p.adjust"] if c in go]


def top_by_direction(df, cols, n=10):
    if not len(df):
        return df
    pos = df[df["NES"] > 0].sort_values("p.adjust").head(n)
    neg = df[df["NES"] < 0].sort_values("p.adjust").head(n)
    return pd.concat([pos, neg])[cols]


if len(go_sig):
    r.table(top_by_direction(go_sig, gsea_cols),
            f"Top 10 GO terms per direction (NES > 0: enriched in {trt}).")

r.h3("KEGG")
if len(kegg):
    n_k_up = int((kegg_sig["NES"] > 0).sum())
    r.md(f"**{len(kegg_sig):,} KEGG pathways** have `padj < 0.05` ({n_k_up} enriched in {trt}, "
         f"{len(kegg_sig) - n_k_up} in {ref}).")
de_figure(f"{P}/dotplot_kegg.png", "Top KEGG pathways, split by direction.", optional=True)
de_figure(f"{P}/ridge_kegg.png", f"Distribution of the ranking statistic ({rank_stat}) of the core genes per pathway.",
         optional=True)
de_figure(f"{P}/ema_kegg.png", "Enrichment map of KEGG pathways.", optional=True)
de_figure(f"{P}/cnet_kegg.png", f"Gene-concept network of the top KEGG pathways; genes colored by log2 fold "
         f"change (red = higher in {trt}, blue = lower).", optional=True)
de_figure(f"{P}/gsea_kegg.png", f"Running enrichment score of the {n_gsea_plot} most significant KEGG pathways.", optional=True)
if len(kegg_sig):
    r.table(top_by_direction(kegg_sig, [c for c in ["ID", "Description", "setSize", "NES", "p.adjust"] if c in kegg]),
            f"Top 10 KEGG pathways per direction (NES > 0: enriched in {trt}).")

pv = sorted(glob.glob(f"{P}/pathview/*.pathview.png") + glob.glob(f"{P}/*.pathview.png"))
if pv:
    r.h3("Pathway maps (pathview)")
    r.md(f"Nodes are colored by {lfc_text} (red = higher in {trt}, blue = lower; the scale saturates at ±1). All "
         "tested genes are colored, not only the DEGs. A node that stands for a gene family shows the member with "
         "the largest absolute fold change.")
    names = dict(zip(kegg["ID"], kegg["Description"])) if len(kegg) else {}
    for f in pv:
        pid = os.path.basename(f).split(".")[0]
        de_figure(f, f"KEGG {pid}: {names.get(pid, '')}.")

# ---------------------------------------------------------------- cell types (single-cell pseudobulk projects)
ct_sum = read_input("celltype_summary", sep="\t")
if len(ct_sum):
    ct_comp = read_input("celltype_composition", sep="\t")
    r.h2("Cell-type-resolved differential expression")
    r.md("""
The whole-tissue pseudobulk mixes cell types, so a DEG can come from a change in cell proportions or from a
change inside cells. Here each major cell type is summed per sample and tested separately with the same model
and DEG rule; the composition test compares cell-type proportions between groups (quasi-binomial GLM with the same
covariates, BH over types). The Spearman column compares the whole-tissue and cell-type log2FC of the whole-tissue
DEGs tested in that type: a gene that changes inside one cell type keeps its fold change there, while a pure
composition effect does not.
""")
    r.figure(f"{P}/celltype_de.png", "Cell-type composition, DEGs per cell type and log2FC of selected whole-tissue "
             "DEGs in each cell type.", optional=True, code=["celltype_de"])
    r.table(ct_sum, "DEGs per cell type (`results/celltype_summary.tsv`; tables in `results/celltype/`).", digits=3)
    if len(ct_comp):
        r.table(ct_comp, "Cell-type proportions by group (`results/celltype_composition_test.tsv`).", digits=3)

# ---------------------------------------------------------------- camera
r.h2("Correlation-aware gene-set tests")
if len(cam_kegg):
    def n_fdr(df, col):
        return int((df[col] < 0.05).sum()) if len(df) and col in df else 0
    n_ck, n_cg = n_fdr(cam_kegg, "FDR"), n_fdr(cam_go, "FDR")
    n_ck1, n_cg1 = n_fdr(cam_kegg, "FDR_cor0.01"), n_fdr(cam_go, "FDR_cor0.01")
    r.md(f"""
The GSEA above ranks genes and permutes genes, so it treats genes as independent. Genes of a pathway are
correlated, and with few samples per group such tests report many "significant" sets even when the sample labels
are random. `limma::camera` instead estimates the correlation between the genes of each set and tests the group
coefficient of the same design as the DE model (VST for DESeq2, the log2 values for limma). Same sets as the
GSEA: KEGG and GO biological process. Two variants are given: the correlation estimated within each set
(conservative) and the limma default of a small fixed correlation (0.01), which is less conservative.

| | camera, estimated correlation | camera, fixed correlation 0.01 | preranked GSEA |
|---|---|---|---|
| KEGG sets at FDR < 0.05 | {n_ck:,} of {len(cam_kegg):,} | {n_ck1:,} | {len(kegg_sig):,} |
| GO BP sets at FDR < 0.05 | {n_cg:,} of {len(cam_go):,} | {n_cg1:,} | {len(go_sig):,} (BP, CC and MF) |

Pathways reported by the GSEA but not by camera should be read as descriptive patterns of the ranking, not as
evidence of a treatment effect.
""")
    cam_cols = [c for c in ["ID", "Description", "NGenes", "Direction", "PValue", "FDR", "FDR_cor0.01"]
                if c in cam_kegg]
    r.table(cam_kegg[cam_cols].head(10), "Top 10 KEGG sets by camera p-value (`results/camera_KEGG.csv`).",
            digits=3)
    r.table(cam_go[cam_cols].head(10), "Top 10 GO BP sets by camera p-value (`results/camera_GO_BP.csv`).",
            digits=3)

# ---------------------------------------------------------------- sensitivity
r.h2("Sensitivity analyses")
if len(sens) > 1:
    r.md("""
The DE model refitted with extra covariates (marker scores, mitochondrial fraction, PCs or cell-type fractions
from `results/sample_qc.tsv`, scaled) or without some samples (`sensitivity` in `config.yaml`). A result that
holds only in the main model depends on that factor. When the covariate is strongly correlated with the group,
the adjusted model cannot separate the two: it shows what the data can attribute to the group beyond the
covariate, not that there is no group effect.
""")
    show = sens[["model", "description", "design", "samples", "genes_tested", "padj_below_cutoff", "deg_up",
                 "deg_down", "main_degs_kept", "spearman_stat_vs_main", "camera_kegg_fdr05"]
                + [c for c in ["camera_kegg_fdr05_cor0.01"] if c in sens]]
    r.table(show, "Main and sensitivity models: genes at padj < cutoff, DEGs (same rule), DEGs of the main "
            "model kept, Spearman correlation of the test statistic with the main model, KEGG sets at camera "
            "FDR < 0.05, estimated and fixed 0.01 correlation (`results/sensitivity.tsv`).", digits=3)
    if len(sens_cam) and len(kegg_sig):
        top_ids = list(kegg_sig.sort_values("p.adjust")["ID"].head(8))
        sc = sens_cam[sens_cam["ID"].isin(top_ids)].copy()
        sc["camera"] = sc["Direction"] + " (p " + sc["PValue"].map(lambda v: f"{v:.2g}") + ")"
        piv = sc.pivot_table(index=["ID", "Description"], columns="model", values="camera", aggfunc="first")
        piv = piv.reindex(columns=list(sens["model"])).reset_index()
        r.table(piv, "The most significant KEGG pathways of the preranked GSEA, tested with camera in each "
                f"model (Up = higher in {trt}; `results/sensitivity_camera_KEGG.csv`).")
else:
    r.md("No sensitivity model is configured for this dataset (`sensitivity` in `config.yaml`).")

# ---------------------------------------------------------------- STRING
r.h2("Protein-protein interactions (STRING)")
if len(deg) < 2:
    r.md(f"Skipped: STRING needs at least two DEGs and this dataset has {len(deg)}.")
else:
    linked = len(set(edges["from"]).union(edges["to"])) if len(edges) else 0
    r.md(f"""
The {len(deg):,} DEGs were mapped to STRING: **{len(nodes):,}** proteins were found, **{linked:,}** of them with at
least one interaction (**{len(edges):,}** edges, score ≥ {ecfg.get("string_score")}). Edge and node tables for Cytoscape are
`results/edges_PPI.csv` and `results/nodes_PPI.csv`.
""")
    de_figure(f"{P}/rede_PPI.png", "STRING network of the DEGs (image from the STRING server).", width="85%", optional=True)
    r.h3("STRING functional enrichment")
    r.md("Over-representation of the DEGs against all tested genes (FDR < 0.05).")
    de_figure(f"{P}/enrichment_combined.png", "Top terms per category (−log10 FDR).", optional=True)
    de_figure(f"{P}/reactome.png", "Reactome pathways.", optional=True, code=["plot_enrichment", "reactome"])
    de_figure(f"{P}/wikipathways.png", "WikiPathways.", optional=True, code=["plot_enrichment", "reactome"])
    if len(string_sig):
        cnt = string_sig["category"].value_counts().rename_axis("category").reset_index(name="terms (FDR < 0.05)")
        r.table(cnt, "Significant STRING terms per category.")
        keep = ["Process", "KEGG", "RCTM", "WikiPathways", "MPO"]
        top_s = (string_sig[string_sig["category"].isin(keep)].sort_values("fdr")
                 .groupby("category", sort=False).head(5))
        r.table(top_s[["category", "term", "description", "number_of_genes", "fdr"]],
                "Top 5 terms per category.")
    else:
        r.md("No STRING term reaches FDR < 0.05.")

# ---------------------------------------------------------------- interpretation
limitations = getattr(prm, "limitations", "")
if limitations:
    r.h2("Limitations")
    r.md(limitations)
original_study = getattr(prm, "original_study", "")
if original_study:
    r.h2("Comparison with the original study")
    r.md(original_study)

# ---------------------------------------------------------------- appendix
r.appendix(
    outputs=[
        ("results/top_table.csv", f"{model_name} results for every tested gene"),
        ("results/GSEA_GO_all_full.csv", "Full GSEA table, GO (BP, CC, MF)"),
        ("results/GSEA_KEGG_full.csv", "Full GSEA table, KEGG"),
        ("results/enrichment_STRING_full.csv", "STRING enrichment of the DEGs"),
        ("results/edges_PPI.csv", "PPI edges for Cytoscape"),
        ("results/nodes_PPI.csv", "PPI node attributes (log2FC, padj)"),
        ("data/fit.rds", "Fitted limma model (MArrayLM)") if limma else ("data/dds.rds", "Fitted DESeq2 object"),
    ],
    env_files=sorted(inp.envs),
    config_files=list(inp.config),
    session_file=inp.session,
    snapshots=de_snapshots(cfg, [inp.session]),
)

r.write(out.html)
