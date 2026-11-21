"""STEP 02: spot and gene quality control.

Per spot: UMIs, detected genes, % mitochondrial (mt-) and % haemoglobin (Hb*) UMIs. Spots below qc.min_counts
UMIs or qc.min_genes genes, or above qc.max_pct_mt % mitochondrial UMIs, are removed; genes detected in fewer
than qc.min_spots_gene spots are removed. Writes data/adata_qc.h5ad (raw counts), results/qc_summary.csv and
the QC figures.
"""
import sys

sys.path.insert(0, snakemake.scriptdir)  # noqa: F821
from common import *  # noqa: E402,F401,F403

import anndata as ad  # noqa: E402
import scanpy as sc  # noqa: E402

cfg, log = setup(snakemake)  # noqa: F821
q = cfg["qc"]
out = snakemake.output  # noqa: F821
adata = ad.read_h5ad(snakemake.input.adata)  # noqa: F821

adata.var["mt"] = adata.var["symbol"].str.startswith("mt-")
adata.var["hb"] = adata.var["symbol"].str.match(r"^Hb[ab]-")
sc.pp.calculate_qc_metrics(adata, qc_vars=["mt", "hb"], percent_top=None, log1p=False, inplace=True)
adata.obs["pass_qc"] = ((adata.obs["total_counts"] >= q["min_counts"])
                        & (adata.obs["n_genes_by_counts"] >= q["min_genes"])
                        & (adata.obs["pct_counts_mt"] <= q["max_pct_mt"]))

# ---- summary per section -----------------------------------------------------------------------
o = adata.obs
summary = o.groupby("sample", observed=True).agg(
    group=("group", "first"),
    spots_in_tissue=("pass_qc", "size"),
    spots_kept=("pass_qc", "sum"),
    median_umis=("total_counts", "median"),
    median_genes=("n_genes_by_counts", "median"),
    median_pct_mt=("pct_counts_mt", "median"),
    median_pct_hb=("pct_counts_hb", "median"),
).reset_index()
summary["spots_removed"] = summary["spots_in_tissue"] - summary["spots_kept"]
for c in ["median_umis", "median_genes"]:
    summary[c] = summary[c].round().astype(int)
for c in ["median_pct_mt", "median_pct_hb"]:
    summary[c] = summary[c].round(2)

# ---- figures -----------------------------------------------------------------------------------------
cols = group_colors(cfg)
samples = sample_order(adata, cfg)
metrics = [("total_counts", "UMIs per spot", q["min_counts"]), ("n_genes_by_counts", "Genes per spot", q["min_genes"]),
           ("pct_counts_mt", "% mitochondrial UMIs", q["max_pct_mt"]), ("pct_counts_hb", "% haemoglobin UMIs", None)]
# <figure name="qc_violin">
fig, axes = plt.subplots(1, 4, figsize=(15, 3.8))
for ax, (col, lab, cut) in zip(axes, metrics):
    data = [o.loc[o["sample"] == s, col].to_numpy() for s in samples]
    parts = ax.violinplot(data, showmedians=True, widths=0.85)
    for body, s in zip(parts["bodies"], samples):
        body.set_facecolor(cols[o.loc[o["sample"] == s, "group"].iloc[0]])
        body.set_alpha(0.65)
    if cut is not None:
        ax.axhline(cut, color="0.3", ls="--", lw=0.8)
    ax.set_xticks(range(1, len(samples) + 1), samples, rotation=45, ha="right")
    ax.set_title(lab)
    if col == "total_counts":
        ax.set_yscale("log")
fig.tight_layout()
fig.savefig(out.violin)
plt.close(fig)
# </figure>

# <figure name="qc_spatial">
fig, axes = plt.subplots(2, len(samples), figsize=(3.4 * len(samples), 7), squeeze=False)
for j, s in enumerate(samples):
    sub = adata[adata.obs["sample"] == s]
    for i, (col, lab) in enumerate([("total_counts", "UMIs (log10)"), ("n_genes_by_counts", "genes")]):
        ax = axes[i, j]
        v = np.log10(sub.obs[col] + 1) if col == "total_counts" else sub.obs[col]
        ax.imshow(adata.uns["spatial"][s]["images"]["lowres"], alpha=0.5)
        sca = ax.scatter(sub.obs["x_lowres"], sub.obs["y_lowres"], c=v, s=2.2, cmap="viridis", linewidths=0)
        bad = ~sub.obs["pass_qc"].to_numpy()
        ax.scatter(sub.obs["x_lowres"][bad], sub.obs["y_lowres"][bad], s=4, facecolors="none", edgecolors="red",
                   linewidths=0.4)
        x, y = sub.obs["x_lowres"], sub.obs["y_lowres"]
        ax.set_xlim(x.min() - 10, x.max() + 10)
        ax.set_ylim(y.max() + 10, y.min() - 10)
        ax.set_aspect("equal")
        ax.axis("off")
        plt.colorbar(sca, ax=ax, fraction=0.04, pad=0.01, label=lab)
        if i == 0:
            ax.set_title(f"{s} ({sub.obs['group'].iloc[0]})")
fig.suptitle("Spot depth on the tissue (red circles: spots removed by QC)", y=1.0)
fig.tight_layout()
fig.savefig(out.spatial)
plt.close(fig)
# </figure>

# ---- filtering -------------------------------------------------------------------------------------
n0 = adata.n_obs
adata = adata[adata.obs["pass_qc"]].copy()
detected = np.asarray((adata.X > 0).sum(axis=0)).ravel()
g0 = adata.n_vars
adata = adata[:, detected >= q["min_spots_gene"]].copy()
log.info("Spots: %d -> %d; genes: %d -> %d", n0, adata.n_obs, g0, adata.n_vars)
adata.layers["counts"] = adata.X.copy()
adata.write_h5ad(out.adata, compression="gzip")
summary["genes_kept"] = adata.n_vars
write_csv(summary, out.summary)
log.info("\n%s", summary.to_string())
