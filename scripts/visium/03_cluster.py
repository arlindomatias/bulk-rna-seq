"""STEP 03: normalization, integration, clustering and anatomical domains.

1. Library-size normalization (clustering.target_sum) and log1p; raw counts stay in layers["counts"].
2. Highly variable genes (Seurat v3 on counts, per section), PCA, Harmony on the section (each section is one
   mouse, cut at a different level), kNN graph, Leiden clusters and UMAP.
3. Cluster markers (Wilcoxon, one cluster vs the rest).
4. Anatomical domain of each cluster: every marker set in domains.markers is scored per spot (scanpy
   score_genes); a cluster gets the region whose score, standardized across spots, has the highest mean in it.
   Clusters whose top markers are mostly mitochondrial genes are labelled "Low quality"; domains.override
   fixes clusters by hand. Clusters with the same label form one domain.
Writes data/adata_clustered.h5ad, cluster/domain tables and figures.
"""
import re
import sys

sys.path.insert(0, snakemake.scriptdir)  # noqa: F821
from common import *  # noqa: E402,F401,F403

import anndata as ad  # noqa: E402
import scanpy as sc  # noqa: E402

cfg, log = setup(snakemake)  # noqa: F821
c = cfg["clustering"]
out = snakemake.output  # noqa: F821
seed = cfg.get("seed", 0)
adata = ad.read_h5ad(snakemake.input.adata)  # noqa: F821

# Gene symbols as names (Ensembl IDs kept in var["gene_id"]).
adata.var_names = adata.var["symbol"].astype(str).to_numpy()
adata.var_names_make_unique()

# ---- 1-2. normalization, HVG, PCA, Harmony, clustering ---------------------------------------------
sc.pp.normalize_total(adata, target_sum=c["target_sum"])
sc.pp.log1p(adata)
sc.pp.highly_variable_genes(adata, flavor="seurat_v3", n_top_genes=c["n_top_genes"], layer="counts",
                            batch_key="sample")
log.info("Highly variable genes: %d", adata.var["highly_variable"].sum())
hv = adata[:, adata.var["highly_variable"]].copy()
sc.pp.scale(hv, max_value=10)
sc.tl.pca(hv, n_comps=c["n_pcs"], random_state=seed)
adata.obsm["X_pca"] = hv.obsm["X_pca"]
adata.uns["pca"] = hv.uns["pca"]
rep = "X_pca"
if c.get("harmony", True):
    import harmonypy
    ho = harmonypy.run_harmony(adata.obsm["X_pca"], adata.obs, "sample", random_state=seed, verbose=False)
    Z = np.asarray(ho.Z_corr)
    adata.obsm["X_pca_harmony"] = Z if Z.shape[0] == adata.n_obs else Z.T
    rep = "X_pca_harmony"
sc.pp.neighbors(adata, n_neighbors=c["n_neighbors"], use_rep=rep, random_state=seed)
sc.tl.leiden(adata, resolution=c["resolution"], key_added="cluster", flavor="igraph", n_iterations=2,
             random_state=seed)
sc.tl.umap(adata, random_state=seed)
clusters = adata.obs["cluster"].cat.categories.tolist()
log.info("Leiden clusters: %d", len(clusters))

# ---- 3. cluster markers --------------------------------------------------------------------------------
sc.tl.rank_genes_groups(adata, "cluster", method="wilcoxon", pts=True)
mk = sc.get.rank_genes_groups_df(adata, group=None)
mk = mk.rename(columns={"group": "cluster", "names": "gene", "logfoldchanges": "log2FC", "pvals_adj": "padj",
                        "pvals": "pvalue", "pct_nz_group": "pct_in", "pct_nz_reference": "pct_out"})
mk = mk[(mk["padj"] < 0.05) & (mk["log2FC"] > 0)]
mk = mk.groupby("cluster", observed=True).head(c["n_markers"])

# ---- 4. anatomical domains ------------------------------------------------------------------------------
dcfg = cfg["domains"]
score_cols = {}
for region, genes in dcfg["markers"].items():
    genes = [g for g in genes if g in adata.var_names]
    col = "dom_" + re.sub(r"\W+", "_", region)
    sc.tl.score_genes(adata, genes, score_name=col, random_state=seed)
    adata.obs[col] = (adata.obs[col] - adata.obs[col].mean()) / adata.obs[col].std()
    score_cols[region] = col
z = adata.obs.groupby("cluster", observed=True)[list(score_cols.values())].mean()
z.columns = list(score_cols.keys())
label = z.idxmax(axis=1)
top10 = mk.groupby("cluster", observed=True)["gene"].apply(lambda g: g.head(10).str.startswith("mt-").mean())
low_q = top10[top10 >= dcfg.get("mt_marker_fraction", 0.5)].index.astype(str)
label[label.index.isin(low_q)] = "Low quality"
override = {str(k): v for k, v in (dcfg.get("override") or {}).items()}
for k, v in override.items():
    label[k] = v
ann = z.round(2).copy()
ann.insert(0, "domain", label)
ann.insert(1, "auto_domain", z.idxmax(axis=1).where(~z.index.isin(low_q), "Low quality"))
ann.insert(2, "overridden", ann.index.isin(list(override)))
ann.insert(3, "n_spots", adata.obs["cluster"].value_counts().reindex(ann.index).to_numpy())
top = mk.groupby("cluster", observed=True)["gene"].apply(lambda g: ", ".join(g.head(8)))
ann.insert(4, "top_markers", top.reindex(ann.index).fillna(""))
ann.index.name = "cluster"
adata.obs["domain"] = adata.obs["cluster"].map(label).astype("category")
# domains ordered by the region list in the config
dom_order = ([d for d in dcfg["markers"] if d in set(label)]
             + sorted(set(label) - set(dcfg["markers"]) - {"Low quality"})
             + (["Low quality"] if "Low quality" in set(label) else []))
adata.obs["domain"] = adata.obs["domain"].cat.reorder_categories(dom_order)
log.info("\n%s", ann[["domain", "auto_domain", "n_spots", "top_markers"]].to_string())

palette = plt.get_cmap("tab20").colors
dom_colors = {d: matplotlib.colors.to_hex(palette[2 * i % 20 + (2 * i // 20)]) for i, d in enumerate(dom_order)}
if "Low quality" in dom_colors:
    dom_colors["Low quality"] = "#bdbdbd"
cl_colors = {k: matplotlib.colors.to_hex(plt.get_cmap("tab20").colors[i % 20] if len(clusters) <= 20
             else plt.get_cmap("gist_ncar")(i / len(clusters))) for i, k in enumerate(clusters)}
adata.uns["domain_colors"] = [dom_colors[d] for d in dom_order]
adata.uns["cluster_colors"] = [cl_colors[k] for k in clusters]

comp = (adata.obs.groupby(["sample", "domain"], observed=False).size().rename("spots").reset_index())
comp["group"] = comp["sample"].map(adata.obs.drop_duplicates("sample").set_index("sample")["group"])
comp["fraction"] = comp["spots"] / comp.groupby("sample", observed=False)["spots"].transform("sum")

# ---- figures -----------------------------------------------------------------------------------------------
gcol = group_colors(cfg)
# <figure name="umap">
fig, axes = plt.subplots(1, 3, figsize=(17, 5))
emb = adata.obsm["X_umap"]
order = np.random.default_rng(seed).permutation(adata.n_obs)
for ax, (key, cmap, title) in zip(axes, [("domain", dom_colors, "Anatomical domain"),
                                         ("sample", None, "Section"), ("group", gcol, "Group")]):
    cats = adata.obs[key].cat.categories
    cmap = cmap or {s: matplotlib.colors.to_hex(plt.get_cmap("Set2").colors[i]) for i, s in enumerate(cats)}
    ax.scatter(emb[order, 0], emb[order, 1], c=adata.obs[key].iloc[order].map(cmap).to_list(), s=2, linewidths=0)
    for k in cats:
        ax.scatter([], [], c=cmap[k], label=k, s=25)
    ax.legend(frameon=False, fontsize=8, markerscale=1, loc="center left", bbox_to_anchor=(1, 0.5))
    ax.set_title(title)
    ax.set_xticks([]); ax.set_yticks([])
    ax.set_xlabel("UMAP1"); ax.set_ylabel("UMAP2")
fig.tight_layout()
fig.savefig(out.umap)
plt.close(fig)
# </figure>


def draw(key, colors):
    def fn(ax, sub, s):
        ax.scatter(sub.obs["x_lowres"], sub.obs["y_lowres"], c=sub.obs[key].map(colors).to_list(), s=s,
                   linewidths=0)
    return fn


# <figure name="domains_spatial">
fig, axes = spatial_panels(adata, cfg, draw("domain", dom_colors), panel_size=4.2)
handles = [plt.Line2D([], [], marker="o", ls="", color=dom_colors[d], label=d) for d in dom_order]
fig.legend(handles=handles, loc="lower center", ncol=min(len(dom_order), 7), frameon=False,
           bbox_to_anchor=(0.5, -0.06))
fig.tight_layout()
fig.savefig(out.domains_spatial)
plt.close(fig)
# </figure>

# <figure name="clusters_spatial">
fig, axes = spatial_panels(adata, cfg, draw("cluster", cl_colors), panel_size=4.2)
handles = [plt.Line2D([], [], marker="o", ls="", color=cl_colors[k], label=f"{k}: {label[k]}") for k in clusters]
fig.legend(handles=handles, loc="lower center", ncol=5, frameon=False, fontsize=8, bbox_to_anchor=(0.5, -0.12))
fig.tight_layout()
fig.savefig(out.clusters_spatial)
plt.close(fig)
# </figure>

# <figure name="domain_scores">
fig, ax = plt.subplots(figsize=(1.0 + 0.55 * z.shape[1], 0.9 + 0.32 * z.shape[0]))
im = ax.imshow(z.to_numpy(), cmap="RdBu_r", vmin=-2, vmax=2, aspect="auto")
ax.set_xticks(range(z.shape[1]), z.columns, rotation=50, ha="right")
ax.set_yticks(range(z.shape[0]), [f"{k}: {label[k]}" for k in z.index])
for i, k in enumerate(z.index):
    j = list(z.columns).index(z.loc[k].idxmax())
    ax.add_patch(plt.Rectangle((j - 0.5, i - 0.5), 1, 1, fill=False, ec="black", lw=1.2))
plt.colorbar(im, ax=ax, fraction=0.04, label="mean standardized marker score")
ax.set_xlabel("Region marker set"); ax.set_ylabel("Leiden cluster: domain")
fig.tight_layout()
fig.savefig(out.domain_scores)
plt.close(fig)
# </figure>

# <figure name="cluster_markers_dotplot">
top3 = mk.groupby("cluster", observed=True).head(3)
genes = list(dict.fromkeys(top3["gene"]))
dp = sc.pl.dotplot(adata, genes, groupby="cluster", standard_scale="var", show=False, return_fig=True)
dp.savefig(out.markers_dotplot, bbox_inches="tight")
plt.close("all")
# </figure>

# <figure name="domain_composition">
piv = comp.pivot(index="sample", columns="domain", values="fraction").reindex(sample_order(adata, cfg))
fig, ax = plt.subplots(figsize=(8, 0.6 + 0.55 * len(piv)))
left = np.zeros(len(piv))
for d in piv.columns:
    ax.barh(piv.index, piv[d], left=left, color=dom_colors[d], label=d)
    left += piv[d].to_numpy()
ax.invert_yaxis()
ax.set_xlabel("Fraction of spots")
ax.legend(frameon=False, fontsize=8, loc="center left", bbox_to_anchor=(1, 0.5))
fig.tight_layout()
fig.savefig(out.composition)
plt.close(fig)
# </figure>

# ---- outputs ----------------------------------------------------------------------------------------------
adata.uns["domain_order"] = dom_order
write_csv(mk, out.markers)
write_csv(ann.reset_index(), out.annotation)
write_csv(comp, out.composition_table)
spots = adata.obs[["sample", "group", "barcode", "array_row", "array_col", "x_lowres", "y_lowres",
                   "total_counts", "n_genes_by_counts", "pct_counts_mt", "cluster", "domain"]]
write_csv(spots.reset_index(names="spot"), out.spots)
adata.write_h5ad(out.adata, compression="gzip")
