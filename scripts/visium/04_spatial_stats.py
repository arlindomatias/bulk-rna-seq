"""STEP 04: spatial statistics (squidpy).

1. Spatial graph: Visium hexagonal grid neighbours (spatial.n_rings rings), built within each section.
2. Spatially variable genes: Moran's I of the highly variable genes (log-normalized expression), computed in
   each section separately; genes are ranked by the mean I across sections. The mean I of the control and
   chemotherapy sections is compared (a gene whose spatial pattern is lost or gained after paclitaxel would
   move away from the diagonal).
3. Neighbourhood enrichment of the anatomical domains (permutation z-scores, all sections pooled).
Writes results/spatially_variable_genes.csv, results/nhood_enrichment.csv and figures.
"""
import sys

sys.path.insert(0, snakemake.scriptdir)  # noqa: F821
from common import *  # noqa: E402,F401,F403

import anndata as ad  # noqa: E402
import squidpy as sq  # noqa: E402

cfg, log = setup(snakemake)  # noqa: F821
scfg = cfg["spatial"]
out = snakemake.output  # noqa: F821
seed = cfg.get("seed", 0)
ref, trt = cfg["groups"]["reference"], cfg["groups"]["treatment"]
adata = ad.read_h5ad(snakemake.input.adata)  # noqa: F821
samples = sample_order(adata, cfg)
group_of = adata.obs.drop_duplicates("sample").set_index("sample")["group"].astype(str).to_dict()

genes = adata.var_names[adata.var["highly_variable"]].tolist()[: scfg["svg_genes"]]

# ---- 2. Moran's I per section ----------------------------------------------------------------------
res = []
for s in samples:
    sub = adata[adata.obs["sample"] == s].copy()
    sq.gr.spatial_neighbors(sub, coord_type="grid", n_neighs=6, n_rings=scfg["n_rings"])
    sq.gr.spatial_autocorr(sub, mode="moran", genes=genes, n_perms=None, n_jobs=1)
    m = sub.uns["moranI"][["I", "pval_norm_fdr_bh"]].rename(columns={"I": f"I_{s}", "pval_norm_fdr_bh": f"fdr_{s}"})
    res.append(m)
    log.info("%s: Moran's I computed for %d genes (median I %.3f)", s, len(m), m[f"I_{s}"].median())
svg = pd.concat(res, axis=1)
icols = [f"I_{s}" for s in samples]
svg["mean_I"] = svg[icols].mean(axis=1)
svg[f"mean_I_{ref}"] = svg[[f"I_{s}" for s in samples if group_of[s] == ref]].mean(axis=1)
svg[f"mean_I_{trt}"] = svg[[f"I_{s}" for s in samples if group_of[s] == trt]].mean(axis=1)
svg["delta_I"] = svg[f"mean_I_{trt}"] - svg[f"mean_I_{ref}"]
svg["sig_all_sections"] = (svg[[f"fdr_{s}" for s in samples]] < 0.05).all(axis=1)
svg = svg.sort_values("mean_I", ascending=False)
svg.index.name = "gene"

# ---- 3. neighbourhood enrichment ---------------------------------------------------------------------
sq.gr.spatial_neighbors(adata, coord_type="grid", n_neighs=6, n_rings=scfg["n_rings"], library_key="sample")
sq.gr.nhood_enrichment(adata, cluster_key="domain", seed=seed, n_jobs=1, show_progress_bar=False)
doms = adata.obs["domain"].cat.categories.tolist()
nz = pd.DataFrame(adata.uns["domain_nhood_enrichment"]["zscore"], index=doms, columns=doms)

# ---- figures ---------------------------------------------------------------------------------------------
top = svg.index[: scfg["svg_top"]].tolist()
log.info("Top spatially variable genes: %s", ", ".join(top))
# <figure name="svg_spatial">
n_show = min(8, len(top))
fig, axes = plt.subplots(n_show, len(samples), figsize=(2.9 * len(samples), 2.9 * n_show), squeeze=False)
for i, g in enumerate(top[:n_show]):
    vmax = np.quantile(adata[:, g].X.toarray(), 0.99)
    for j, s in enumerate(samples):
        ax = axes[i, j]
        sub = adata[adata.obs["sample"] == s]
        v = sub[:, g].X.toarray().ravel()
        ax.scatter(sub.obs["x_lowres"], sub.obs["y_lowres"], c=v, cmap="magma", s=3.5, vmin=0, vmax=vmax,
                   linewidths=0)
        ax.set_aspect("equal"); ax.invert_yaxis(); ax.axis("off")
        if i == 0:
            ax.set_title(f"{s} ({group_of[s]})", fontsize=10)
        if j == 0:
            ax.text(-0.05, 0.5, g, transform=ax.transAxes, rotation=90, va="center", ha="right", fontsize=11,
                    style="italic")
fig.tight_layout()
fig.savefig(out.svg_spatial)
plt.close(fig)
# </figure>

# <figure name="svg_moran_groups">
fig, ax = plt.subplots(figsize=(5.2, 5))
ax.scatter(svg[f"mean_I_{ref}"], svg[f"mean_I_{trt}"], s=4, c="0.6", linewidths=0)
lim = [min(svg[f"mean_I_{ref}"].min(), svg[f"mean_I_{trt}"].min()), svg[["mean_I_" + ref, "mean_I_" + trt]].max().max()]
ax.plot(lim, lim, color="black", lw=0.7, ls="--")
lab = pd.concat([svg.nlargest(6, "delta_I"), svg.nsmallest(6, "delta_I"), svg.head(4)])
lab = lab[~lab.index.duplicated()]
ax.scatter(lab[f"mean_I_{ref}"], lab[f"mean_I_{trt}"], s=10, c="#CC0000")
for g, r in lab.iterrows():
    ax.annotate(g, (r[f"mean_I_{ref}"], r[f"mean_I_{trt}"]), fontsize=7, style="italic", xytext=(3, 2),
                textcoords="offset points")
ax.set_xlabel(f"Moran's I, mean of {ref} sections")
ax.set_ylabel(f"Moran's I, mean of {trt} sections")
ax.set_title("Spatial autocorrelation of the HVGs")
fig.tight_layout()
fig.savefig(out.svg_groups)
plt.close(fig)
# </figure>

# <figure name="nhood_enrichment">
fig, ax = plt.subplots(figsize=(1.5 + 0.55 * len(doms), 1.2 + 0.5 * len(doms)))
v = np.nanmax(np.abs(nz.to_numpy()))
im = ax.imshow(nz.to_numpy(), cmap="RdBu_r", vmin=-v, vmax=v)
ax.set_xticks(range(len(doms)), doms, rotation=50, ha="right")
ax.set_yticks(range(len(doms)), doms)
plt.colorbar(im, ax=ax, fraction=0.04, label="neighbourhood enrichment z-score")
fig.tight_layout()
fig.savefig(out.nhood)
plt.close(fig)
# </figure>

write_csv(svg.reset_index().round(5), out.svg)
write_csv(nz.round(3).reset_index(names="domain"), out.nhood_table)
