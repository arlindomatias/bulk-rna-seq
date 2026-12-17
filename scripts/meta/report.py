"""HTML report for meta_analysis: DEGs of every DE project of the repository in one table.

Run through Snakemake (`script:` directive, rule `report`). Uses the figures in plots/ and the
tables in results/; every number is computed from them.
"""
import os
import sys

import pandas as pd

# Shared report module: <repository>/scripts/html_report.py (this script lives in scripts/meta/).
sys.path.insert(0, os.path.join(snakemake.scriptdir, ".."))  # noqa: F821
from html_report import Report  # noqa: E402
from annotation_snapshots import meta_snapshots  # noqa: E402

inp, out, cfg = snakemake.input, snakemake.output, snakemake.config  # noqa: F821
ds = cfg["datasets"]
treatments_text = "; ".join(f"{n}: {d.get('treatment', '?')}" for n, d in ds.items())
limma_ds = [n for n, d in ds.items() if d["method"].startswith("limma")]
rat_ds = [n for n, d in ds.items() if d["species"] != "Mus musculus"]
mouse_ds = [n for n, d in ds.items() if d["species"] == "Mus musculus"]

degs = pd.read_csv(inp.degs)
overlap = pd.read_csv(inp.overlap)
summaries = {name: pd.read_csv(path, sep="\t").iloc[0] for name, path in zip(ds, inp.summaries)}
design = pd.read_csv(inp.design, sep="\t")
conc_g = pd.read_csv(inp.conc_genes, sep="\t")
conc_s = pd.read_csv(inp.conc_sets, sep="\t")
ovl = pd.read_csv(inp.overlap_dir, sep="\t")
perm = pd.read_csv(inp.permutation, sep="\t")
lodo = pd.read_csv(inp.lodo, sep="\t")

gene_map = pd.read_csv(inp.gene_map, dtype=str)
ortho = cfg["orthologs"]
degs["label"] = degs["key_symbol"].fillna(degs["SYMBOL"])
n_genes = degs["key"].nunique() + int(degs["key"].isna().sum())
shared = degs[degs.n_datasets > 1]
n_shared = shared["key"].nunique()
max_n = int(degs["n_datasets"].max())

r = Report("Chemotherapy DEGs across datasets",
           subtitle="Meta-analysis · DEG table of every DE project in the repository",
           code_files=list(inp.code))

r.kpis([
    (len(ds), "datasets"),
    (f"{len(degs):,}", "rows (gene × dataset)"),
    (f"{n_genes:,}", "distinct genes"),
    (n_shared, "genes that are DEGs in > 1 dataset"),
    (max_n, "most datasets for one gene"),
    (int(pd.read_csv(inp.meta, usecols=["meta_deg"])["meta_deg"].sum()), "meta DEGs (primary rule)"),
])

# ---------------------------------------------------------------- datasets
r.h2("Datasets and design")
links = [f"* **{name}**: [project report]({os.path.join('..', d['report'])})" for name, d in ds.items()]
r.md(f"""
This project fits no expression model. It reads the results each DE project of the repository already
reports (`results/top_table.csv`, `results/de_summary.tsv`, the camera gene-set tables) and asks two questions:
**do the datasets agree** (concordance, before any pooling) and **which genes change consistently** (random-effects
meta-analysis). DEGs use the rule shared by every project: padj < 0.05 and |log2FC| > 0.5.

**Inclusion criteria** (decision of 2026-12-14): rodent; systemic chemotherapy vs vehicle (intervention or rescue
arms are out of scope: the aim is the effect of chemotherapy alone); hippocampus or a hippocampal subregion;
gene-level data; at least 2 samples per group. All {len(ds)} DE projects of the repository meet them. The design
differs widely between datasets (drug, species, sex, age, region, time after treatment and platform), so a pooled
estimate is an average over heterogeneous exposures, not a single "chemobrain" signature.

{chr(10).join(links)}
""")
dcols = [c for c in ["dataset", "species", "treatment", "drug_class", "sex", "age", "region", "time_after",
                     "platform", "method", "n_per_group", "genes_tested", "deg_up", "deg_down"] if c in design]
r.table(design[dcols], "Design of each dataset (`results/design_table.tsv`; DEGs from each `de_summary.tsv`).")

# ---------------------------------------------------------------- power
power_path = getattr(inp, "power", None)
if power_path:
    pw = pd.read_csv(power_path, sep="\t")
    pa = pw[pw["expression_decile"].astype(str) == "all"].copy()
    r.h2("What each dataset could detect")
    lfc_cut = pa["lfc_cutoff"].iloc[0] if "lfc_cutoff" in pa else 0.5
    best = pa.sort_values("median_MDE_strict").iloc[0]
    worst = pa.sort_values("median_MDE_strict").iloc[-1]
    r.md(f"""
"No DEG" is not "no effect". For every tested gene, the standard error of its log2FC gives the smallest change
the dataset could detect with 80% power (`MDE = (z(1 - alpha/2) + z(0.8)) x SE`; for limma the SE implied by the
moderated-t p-value). The strict alpha is the largest raw p-value that reached padj < 0.05 in the dataset, or
Bonferroni when no gene did. At that level the median detectable |log2FC| ranges from
{best['median_MDE_strict']:.2f} ({best['dataset']}) to {worst['median_MDE_strict']:.2f} ({worst['dataset']}); the
share of genes whose MDE is below the DEG cutoff of {lfc_cut} goes from {pa['frac_MDE_strict_below_lfc_cutoff'].max():.0%}
down to {pa['frac_MDE_strict_below_lfc_cutoff'].min():.0%}. Datasets without DEGs therefore exclude large changes,
not moderate ones, and low-expressed genes could only be detected with very large changes everywhere.
""")
    r.figure(inp.power_plot, "Median minimum detectable |log2FC| (strict alpha, 80% power) by expression decile; "
             f"dashed line: the DEG cutoff {lfc_cut}.", width="70%", code=["power"])
    r.table(pa[[c for c in ["dataset", "n_per_group", "genes", "median_SE", "median_MDE_nominal",
                            "median_MDE_strict", "frac_MDE_strict_below_lfc_cutoff", "alpha_strict",
                            "alpha_strict_source"] if c in pa]],
            "Detectable effect per dataset (`results/power.tsv` has the values per expression decile).", digits=3)

# ---------------------------------------------------------------- concordance
r.h2("Concordance between datasets")
pos = conc_g.sort_values("spearman_stat", ascending=False).iloc[0]
neg = conc_g.sort_values("spearman_stat").iloc[0]
cs_pair = conc_s[conc_s["row_type"] == "pair"]
cs_sum = conc_s[conc_s["row_type"] == "summary"]
n_cons = {r_["collection"]: int(r_["n_sets_p05_same_direction_ge3"]) for _, r_ in cs_sum.iterrows()}
n_ovl_sig = int((ovl["padj_BH"] < 0.05).sum())
r.md(f"""
Before pooling, the datasets are compared with each other without any cutoff:

* **Gene level:** Spearman correlation of the DE test statistic over the genes tested in both datasets (matched
  by key). It ranges from {conc_g['spearman_stat'].min():.2f} to {conc_g['spearman_stat'].max():.2f}; the
  highest pair is {pos['dataset_a']}–{pos['dataset_b']} ({pos['spearman_stat']:.2f}) and the lowest
  {neg['dataset_a']}–{neg['dataset_b']} ({neg['spearman_stat']:.2f}).
* **Gene-set level:** Spearman correlation of signed camera scores (KEGG and GO BP, from each project's
  `results/camera_*.csv`). Sets with nominal camera p < 0.05 in the same direction in at least 3 datasets:
  {", ".join(f"{k} {v}" for k, v in n_cons.items())}.
* **DEG overlap by direction** (up-up, down-down and the discordant pairs; hypergeometric test, BH over the whole
  table): {n_ovl_sig} of {len(ovl)} tests have padj < 0.05.

Weak or negative correlations mean that the datasets do not share a transcriptomic response; the pooled results
below should be read with that in mind.
""")
r.figure(inp.conc_plot, "Spearman correlation between datasets: DE statistic of the shared genes (left) and signed "
         "camera score of the shared KEGG sets (right).", width="90%", code=["concordance"])
r.table(conc_g.rename(columns={"spearman_stat": "Spearman stat", "stat_ci_low": "95% CI low",
                               "stat_ci_high": "95% CI high", "spearman_lfc": "Spearman log2FC"}),
        "Gene-level concordance for every pair (`results/concordance_genes.tsv`; bootstrap CI).", digits=3)
piv = cs_pair.pivot_table(index=["dataset_a", "dataset_b"], columns="collection", values="spearman_score").reset_index()
r.table(piv, "Gene-set-level concordance: Spearman of the signed camera scores (`results/concordance_sets.tsv`).",
        digits=3)
r.table(ovl[ovl["n"] > 0].sort_values("p_value"), "DEG overlap by direction, pairs with at least one shared DEG "
        "(`results/overlap_directional.tsv` has every test).", digits=3, collapsed=True)

# ---------------------------------------------------------------- signatures
sig_meta_path = getattr(inp, "sig_meta", None)
if sig_meta_path:
    sm_ = pd.read_csv(sig_meta_path, sep="\t")
    se_ = pd.read_csv(inp.sig_effects, sep="\t")
    bio = sm_[sm_["class"] != "control"] if "class" in sm_ else sm_[~sm_["signature"].str.endswith("_control")]
    ctrl = sm_[~sm_.index.isin(bio.index)]
    n_sig = int((bio["padj"] < 0.05).sum())
    lowest = bio.sort_values("p_knha").iloc[0]
    strong = se_[(se_["p"] < 0.05) & ~se_["signature"].str.endswith("_control")]
    r.h2("Pre-specified gene signatures")
    r.md(f"""
A few gene signatures chosen before looking at the data, relevant to chemotherapy-induced cognitive impairment
(senescence, microglial activation, reactive astrocytes, myelin, neurogenesis, interferon response), plus ribosomal
and OXPHOS genes as technical controls (`data/signatures.tsv`). Each sample gets the mean z-score of the log
expression of the signature's genes (genes matched across species by key; a signature needs at least 5 genes in a
dataset); the group difference is a standardized effect (Hedges g) from the project's own model (covariates
included), and the datasets are combined with a random-effects model (Knapp-Hartung, BH over the
{len(bio)} biological signatures). Few tests and no gene-level cutoff make this more sensitive than DEG overlap.

**{n_sig} of {len(bio)} signatures** have padj < 0.05. The lowest p is {lowest['signature']} (pooled g
{lowest['g']:.2f}, p {lowest['p_knha']:.2g}). {len(strong)} dataset-level effects reach p < 0.05
({", ".join(sorted(set(strong["dataset"]))) or "none"}), so single-dataset effects exist but do not
replicate across datasets.

Sources (the exact source of every list is in the `source` column of `data/signatures.tsv`): SenMayo
(`SAUL_SEN_MAYO`), interferon-alpha and OXPHOS (Hallmark), oligodendrocyte markers (`LEIN_OLIGODENDROCYTE_MARKERS`,
Lein et al. 2007) and the ribosomal-protein control (`WP_CYTOPLASMIC_RIBOSOMAL_PROTEINS`) are complete published
mouse gene sets from MSigDB (v2026.2.Mm). The three astrocyte cassettes (pan-reactive, A1, A2) are the gene lists
of Liddelow et al. 2017 (Extended Data Fig. 12a). The disease-associated microglia (DAM) list, the homeostatic
microglia list and the neurogenesis list are still curated subsets that have not been checked against the
supplementary tables of their papers (Keren-Shaul et al. 2017 Table S3 could not be downloaded); read those three
as exploratory.
""")
    r.figure(inp.sig_plot, "Hedges g (95% CI) of each signature in each dataset and the pooled random-effects "
             "estimate; technical controls in the shaded block.", width="85%", code=["signatures"])
    cols = [c for c in ["signature", "k", "n_genes", "g", "ci_lb", "ci_ub", "p_knha", "padj", "I2", "n_same_sign"]
            if c in sm_]
    r.table(sm_[cols], "Random-effects meta-analysis of the signatures (`results/signature_meta.tsv`; per-dataset "
            "effects in `results/signature_effects.tsv`).", digits=3)

# ---------------------------------------------------------------- deconvolution
dc_path = getattr(inp, "deconv_props", None)
if dc_path:
    dprop = pd.read_csv(dc_path, sep="\t")
    dval = pd.read_csv(inp.deconv_val, sep="\t")
    dtest = pd.read_csv(inp.deconv_tests, sep="\t")
    dc = cfg["deconvolution"]
    ref_name = os.path.basename(dc["reference_project"])
    allv = dval[dval["cell_type"] == "ALL"]
    sim_all = allv[allv["kind"] == "simulated"]
    pb_all = allv[allv["kind"] == "pseudobulk"]
    ctv = dval[(dval["kind"] == "simulated") & (dval["cell_type"] != "ALL")]
    med_r = ctv.groupby("cell_type")["r"].median().sort_values()
    weak = ", ".join(f"{c} (median r {v:.2f})" for c, v in med_r.head(3).items())
    tt = dtest.dropna(subset=["p_value"])
    n_bh = int((tt["padj"] < 0.05).sum())
    n_nom = int((tt["p_value"] < 0.05).sum())
    key_types = ["Endothelial", "Microglia", "Neuron", "Oligodendrocyte", "Astrocyte"]
    kt = dtest[dtest["cell_type"].isin(key_types)].copy()
    kt["diff_pp"] = 100 * kt["diff"]
    kt["control_%"] = 100 * kt["mean_control"]
    kt["treated_%"] = 100 * kt["mean_treated"]
    cols = ["dataset", "cell_type", "control_%", "treated_%", "diff_pp", "p_value", "padj"]
    r.h2("Cell-type deconvolution")
    r.md(f"""
Bulk differences can come from a change in cell composition (or from dissection differences between animals) instead
of a change of expression inside cells. Every dataset was therefore deconvolved with non-negative least squares
against a reference built from the {ref_name} scRNA-seq cells of the PBS, unstimulated group
({", ".join(dc["cell_types"])}; choroid plexus and ependymal cells excluded). Markers of each cell type
(top {dc["markers"]["n_per_type"]} by log2 ratio to the other types, with CPM of at least {dc["markers"]["min_cpm"]}
and a log2 ratio of at least {dc["markers"]["min_log2fc"]}) are fitted on the genes each dataset shares with the reference (genes matched by
key; rat through 1:1 orthologs, so rat datasets have fewer markers for some types). mRNA fractions are converted to
cell fractions with the mean UMIs per cell of each type and sum to 1. For {ref_name} itself the reference is rebuilt
without the sample being estimated.

**Validation.** Simulated mixtures of a held-out PBS sample ({dc["validation"]["n_mixtures"]} mixtures x
{dc["validation"]["mixture_cells"]} cells per sample, Dirichlet cell-type proportions; reference without that sample)
recover the true cell fractions with pooled r = {sim_all["r"].min():.2f} to {sim_all["r"].max():.2f} (RMSE
{sim_all["rmse"].min():.3f} to {sim_all["rmse"].max():.3f}) across the gene universes of the datasets; pseudobulk of the
{ref_name} samples gives r = {pb_all["r"].min():.2f} to {pb_all["r"].max():.2f}. The weakest cell types are {weak}
(`results/deconvolution_validation.tsv`).

**Tests.** Treated vs control proportions (Welch t, BH over {len(tt)} tests): {n_bh} test(s) with BH < 0.05 and
{n_nom} with nominal p < 0.05 (about {0.05 * len(tt):.1f} expected by chance).
""")
    r.figure(inp.deconv_plot, "A: simulated mixtures (true vs estimated cell fraction). B: estimated composition of "
             "every sample. C: treated minus control in percentage points.", width="95%", code=["deconvolution"])
    r.table(kt[cols].sort_values(["cell_type", "dataset"]), "Estimated cell fractions (%) of the main cell types, "
            "control vs treated (`results/deconvolution_tests.tsv` has every cell type).", digits=3)
    r.md("""
Caveats. (1) One reference: a single scRNA-seq dataset (female C57BL/6J, 9 weeks, cisplatin study, whole hippocampus
cell suspension). Dissociation depletes neurons and enriches glia and endothelial cells, so absolute fractions of the
bulk datasets (mostly neuronal tissue) are biased and only the contrast between groups is informative. (2) Rat datasets
use mouse markers through 1:1 orthologs, with fewer markers per type. (3) The reference contains no thalamic or
other neighbouring-tissue cell types, so a punch that includes neighbouring tissue (the composition axis of the
GSE295281 punches, thalamic vs hippocampal markers) is absorbed by the closest hippocampal types; a change in
estimated composition cannot separate a real tissue change from a different dissection. (4) The groups are small
(2 to 10 per group) and the proportions are compositional, so a rise of one type lowers the others.
""")

# ---------------------------------------------------------------- DEG table
r.h2("DEG table")
n_no_entrez = int(degs["ENTREZID"].isna().sum())
n_no_ens = int(degs["ENSEMBL"].isna().sum())
r.md(f"""
`results/all_degs.csv` has one row per gene and dataset where the gene is a DEG (a gene that is a DEG in two
datasets has two rows): identifiers (`SYMBOL`, `ENTREZID`, `ENSEMBL`; {n_no_entrez} rows without Entrez ID and
{n_no_ens} without Ensembl ID), `dataset`, `species`, `contrast`, `method`, `deg_criterion`, `direction`,
`log2FoldChange` (the fold change of the DEG rule: apeglm-shrunken for DESeq2, limma logFC), `stat`, `stat_type`,
`pvalue`, `padj`, the cross-dataset `key` and `key_symbol`, and `n_datasets`/`datasets` (where the gene is a DEG).
{n_shared} genes are DEGs in more than one dataset.
""")
r.figure(inp.deg_counts, "DEGs per dataset, by direction.", width="60%")
r.figure(inp.shared_lfc, "log2FC of the genes that are DEGs in more than one dataset (blank = not a DEG there).",
         width="55%")

# ---------------------------------------------------------------- gene matching
r.h2("Matching genes across datasets and species")
status_names = {
    "ensembl": "own Ensembl ID", "symbol": "symbol → one Ensembl ID",
    "alias": "outdated symbol (alias) → one Ensembl ID",
    "ortholog_1to1": "1:1 mouse ortholog",
    "ortholog_1to1_symbol": "1:1 ortholog re-keyed by symbol (Compara mouse ID in no mouse dataset)",
    "ambiguous_symbol": "symbol → several Ensembl IDs",
    "no_ensembl": "symbol without Ensembl ID", "not_1to1": "only 1:n or n:m orthologs",
    "no_ortholog": "no mouse ortholog", "duplicate_key": "key shared by several genes",
}
st = (gene_map.groupby(["dataset", "map_status"]).size().unstack(fill_value=0)
      .reindex(index=list(ds), fill_value=0))
st = st[[c for c in status_names if c in st.columns]]
st.insert(0, "genes tested", st.sum(axis=1))
st.insert(1, "with key", gene_map.dropna(subset=["key"]).groupby("dataset").size().reindex(list(ds)))
st = st.rename(columns=status_names).reset_index()
keys = {d: set(gene_map.loc[(gene_map.dataset == d) & gene_map.key.notna(), "key"]) for d in ds}
n_all = len(set.intersection(*keys.values()))
r.md(f"""
Every tested gene (`results/gene_map.csv`) gets a `key`: the Ensembl gene ID of the mouse gene. Mouse genes use
their own Ensembl ID (symbol tables are mapped through `org.Mm.eg.db`, aliases only when unique). Rat genes use
their 1:1 mouse ortholog from Ensembl Compara release {ortho['release']} (`ortholog_one2one`); when the Compara
mouse ID is in no mouse dataset, the rat gene is re-keyed to the mouse gene with the same symbol. Genes without a
unique key are not matched. {n_all:,} keys are tested in all {len(ds)} datasets.
""")
r.table(st, "Genes tested per dataset and how they got their key.", digits=0)

# ---------------------------------------------------------------- random-effects meta-analysis
r.h2("Random-effects meta-analysis")
meta = pd.read_csv(inp.meta)
mcfg = cfg["meta"]
rep_ = mcfg.get("replication", {})
kc = meta["k"].value_counts().sort_index()
k_text = ", ".join(f"{n:,} in {k}" for k, n in kc.items())
md_ = meta[meta["meta_deg"].astype(bool)]
n_up, n_down = int((md_.direction == "up").sum()), int((md_.direction == "down").sum())
n_knha = int((meta["padj_knha"] < mcfg["padj"]).sum())
n_z = int(meta["meta_deg_z"].astype(bool).sum())
n_padj_z = int((meta["padj"] < mcfg["padj"]).sum())
obs = perm[perm["perm"] == 0].iloc[0]
null = perm[perm["perm"] > 0]
z_null_mean, z_null_max = null["meta_deg_z"].mean(), int(null["meta_deg_z"].max())
p_null_mean, p_null_max = null["meta_deg_primary"].mean(), int(null["meta_deg_primary"].max())
fdr_z = z_null_mean / obs["meta_deg_z"] if obs["meta_deg_z"] else float("nan")
dom = int((md_["max_weight"] >= 0.5).sum()) if len(md_) else 0
limma_txt = ", ".join(limma_ds)
r.md(f"""
For every gene (key) tested in at least {mcfg['min_datasets']} datasets ({len(meta):,} genes: {k_text} datasets),
the unshrunk `log2FoldChange` of each dataset and its standard error are combined in a **random-effects model**
(`metafor::rma`, τ² by {mcfg['method']}). For the limma datasets ({limma_txt}) the standard error is rescaled so that
a normal z reproduces their moderated-t p-value. Note that the per-project DEG lists use the apeglm-shrunken
log2FC of DESeq2, while the meta-analysis needs the unshrunk estimate that goes with its standard error.

**Primary rule** (decision of 2026-12-14): Knapp-Hartung test (`pvalue_knha`), which accounts for the uncertainty
of τ² with so few studies, BH over the analysed genes (`padj_knha`); a **meta DEG** has padj_knha < {mcfg['padj']},
|pooled log2FC| > {mcfg['lfc']} and **replication**: at least {rep_.get('min_studies', 2)} datasets with nominal
p < {rep_.get('p', 0.05)} and the sign of the pooled effect.

* **{len(md_):,} meta DEGs** with the primary rule ({n_up} up / {n_down} down); {n_knha:,} genes have
  padj_knha < {mcfg['padj']} at any effect size.
* For comparison, the former z-test rule (`meta_deg_z`, no replication) gives {n_z:,} genes ({n_padj_z:,} at z padj
  < {mcfg['padj']} with any effect size).
* **Permutation null** ({len(null)} permutations, `results/meta_permutation.tsv`): each dataset's log2FC/SE pairs
  are shuffled among genes of similar SE, which keeps every dataset's own signal but breaks cross-study gene
  matching. The z rule gives {z_null_mean:.1f} genes on average (max {z_null_max}) against {int(obs['meta_deg_z'])}
  observed with the same estimator, i.e. an empirical false-replication rate of about {fdr_z:.0%}; the primary
  rule gives {p_null_mean:.1f} (max {p_null_max}) against {int(obs['meta_deg_primary'])}.
* **Leave one dataset out** (`results/meta_lodo.tsv`): the number of meta DEGs when each dataset is dropped, below.
""" + (f"* {dom} of the {len(md_)} meta DEGs get at least half of their weight from one dataset (`max_weight`).\n"
       if len(md_) else ""))
if len(md_) == 0:
    interp = ("No gene passes the primary rule: with these small, heterogeneous studies, gene-level changes that "
              "are consistent across chemotherapy regimens are not detectable.")
else:
    interp = (f"{len(md_)} genes pass the primary rule; check `max_weight` and the leave-one-out columns before "
              "reading them as shared responses.")
interp += (f" For the z-test list, the permutation null produces on average {fdr_z:.0%} as many genes as observed, "
           "so that list is a ranking of candidates rather than a list of replicated genes." if obs["meta_deg_z"] else "")
r.md(f"**Interpretation.** {interp}")
r.table(lodo, "Meta DEGs when each dataset is left out (`dropped`; `none` = all datasets). Primary rule and z "
        "rule, computed with the vectorised estimator used for the permutations.", digits=0)
r.figure(inp.meta_volcano, "Pooled log2FC and Knapp-Hartung p-value of every analysed gene. Dashed lines: the "
         "|log2FC| cutoff and the p-value of the last gene at padj_knha < " + str(mcfg["padj"]) + ".", width="60%")
forest_txt = (f"The {min(int(mcfg['forest_top_n']), len(md_))} meta DEGs with the smallest p" if len(md_)
              else f"The {int(mcfg['forest_top_n'])} top-ranked genes (no meta DEG)")
r.figure(inp.meta_forest, forest_txt + ": log2FC ± 95% CI in each dataset and the pooled estimate (diamond).",
         width="65%")
top_cols = ["key_symbol", "k", "estimate", "ci_lb", "ci_ub", "pvalue_knha", "padj_knha", "pvalue", "padj",
            "n_replicating", "max_weight", "I2", "deg_in"]
r.table(meta.nsmallest(30, "pvalue_knha")[top_cols].rename(columns={"key_symbol": "gene", "estimate": "pooled log2FC"}),
        "The 30 top-ranked genes by Knapp-Hartung p (`results/meta_random_effects.csv` has every gene, per-dataset "
        "log2FC/SE, heterogeneity and leave-one-out columns).", digits=3, collapsed=True)

# ---------------------------------------------------------------- appendix
r.appendix(
    outputs=[
        ("results/gene_map.csv", "Every tested gene of every dataset with its cross-dataset key"),
        ("results/all_degs.csv", "DEGs of every dataset, one row per gene × dataset"),
        ("results/design_table.tsv", "Design of each dataset"),
        ("results/concordance_genes.tsv", "Gene-level concordance between datasets"),
        ("results/concordance_sets.tsv", "Gene-set-level concordance (camera scores)"),
        ("results/overlap_directional.tsv", "DEG overlap by direction, hypergeometric test, BH"),
        ("results/pairwise_overlap.csv", "Pairwise DEG overlap ignoring direction (former table)"),
        ("results/meta_random_effects.csv", "Random-effects meta-analysis of every gene in >= min_datasets datasets"),
        ("results/meta_permutation.tsv", "Permutation null of the meta-analysis"),
        ("results/power.tsv", "Minimum detectable |log2FC| per dataset and expression decile"),
        ("results/signature_scores.tsv", "Signature score of every sample"),
        ("results/signature_effects.tsv", "Signature effect (Hedges g) per dataset"),
        ("results/signature_meta.tsv", "Random-effects meta-analysis of the signatures"),
        ("results/deconvolution_proportions.tsv", "Estimated cell-type proportions per sample"),
        ("results/deconvolution_validation.tsv", "Deconvolution validation (simulated mixtures, pseudobulk)"),
        ("results/deconvolution_tests.tsv", "Treated vs control cell-type proportions"),
        ("plots/deconvolution.png", "Deconvolution validation, composition and group differences"),
        ("results/meta_lodo.tsv", "Leave-one-dataset-out meta-analysis"),
        ("plots/concordance.png", "Concordance heatmaps"),
        ("plots/meta_volcano.png", "Meta-analysis volcano"),
        ("plots/meta_forest.png", "Forest plot of the top meta DEGs"),
        ("plots/deg_counts.png", "DEGs per dataset"),
        ("plots/shared_degs_lfc.png", "log2FC of the shared DEGs"),
        ("reports/sessionInfo.txt", "R session of the table step"),
        ("reports/sessionInfo_metafor.txt", "R session of the meta-analysis"),
    ],
    env_files=list(inp.envs),
    config_files=[inp.config],
    session_file=list(inp.session),
    snapshots=meta_snapshots(cfg, list(inp.session)),
)
r.write(out.html)
