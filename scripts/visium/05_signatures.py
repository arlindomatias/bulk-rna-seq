"""STEP 05: per-spot signature scores (cell types, glial reactivity, senescence).

Each signature in signatures.cell_types (marker lists) and signatures.gene_sets (MSigDB sets read from the
GMT files of the gene_sets rule) is scored per spot with scanpy score_genes (mean expression of the set minus
a random control set with matched expression). The section mean of each score per domain is the unit of
comparison between groups (one value per mouse); with n = 2 sections per group the comparison is descriptive.
Writes results/signature_scores.csv (section x domain x signature), data/spot_scores.csv (every spot) and
figures.
"""
import re
import sys

sys.path.insert(0, snakemake.scriptdir)  # noqa: F821
from common import *  # noqa: E402,F401,F403

import anndata as ad  # noqa: E402
import scanpy as sc  # noqa: E402

cfg, log = setup(snakemake)  # noqa: F821
scfg = cfg["signatures"]
out = snakemake.output  # noqa: F821
seed = cfg.get("seed", 0)
ref, trt = cfg["groups"]["reference"], cfg["groups"]["treatment"]
gcol = group_colors(cfg)
adata = ad.read_h5ad(snakemake.input.adata)  # noqa: F821
samples = sample_order(adata, cfg)
group_of = adata.obs.drop_duplicates("sample").set_index("sample")["group"].astype(str).to_dict()

gmt = read_gmt(list(snakemake.input.gmt))  # noqa: F821
sigs = dict(scfg["cell_types"])
for name in scfg["gene_sets"]:
    if name not in gmt:
        raise KeyError(f"Gene set {name} not found in the GMT files")
    sigs[name] = gmt[name]

rows = []
for name, genes in sigs.items():
    present = [g for g in genes if g in adata.var_names]
    col = "sig_" + re.sub(r"\W+", "_", name)
    sc.tl.score_genes(adata, present, score_name=col, random_state=seed)
    rows.append({"signature": name, "column": col, "genes_in_set": len(genes), "genes_used": len(present),
                 "kind": "cell type" if name in scfg["cell_types"] else "gene set"})
    log.info("%s: %d/%d genes", name, len(present), len(genes))
meta = pd.DataFrame(rows)

doms = [d for d in adata.obs["domain"].cat.categories if d != "Low quality"]
obs = adata.obs[adata.obs["domain"].isin(doms)]
long = []
for _, r in meta.iterrows():
    m = obs.groupby(["sample", "domain"], observed=True)[r["column"]].agg(["mean", "size"]).reset_index()
    m["signature"] = r["signature"]
    long.append(m)
scores = pd.concat(long).rename(columns={"mean": "score", "size": "spots"})
scores["group"] = scores["sample"].map(group_of)
scores = scores[["signature", "domain", "sample", "group", "spots", "score"]]

# difference of group means (descriptive), per domain and signature
wide = scores.pivot_table(index=["signature", "domain"], columns="group", values="score", aggfunc="mean")
diff = (wide[trt] - wide[ref]).rename("diff").reset_index()

# ---- figures -----------------------------------------------------------------------------------------------
# <figure name="cell_types_domains">
ct = meta[meta["kind"] == "cell type"]
mat = obs.groupby("domain", observed=True)[ct["column"].tolist()].mean()
mat.columns = ct["signature"].tolist()
mat = (mat - mat.mean()) / mat.std()
fig, ax = plt.subplots(figsize=(1.5 + 0.6 * mat.shape[1], 1.2 + 0.45 * mat.shape[0]))
im = ax.imshow(mat.to_numpy(), cmap="RdBu_r", vmin=-2, vmax=2, aspect="auto")
ax.set_xticks(range(mat.shape[1]), mat.columns, rotation=50, ha="right")
ax.set_yticks(range(mat.shape[0]), mat.index)
plt.colorbar(im, ax=ax, fraction=0.04, label="mean score (z across domains)")
fig.tight_layout()
fig.savefig(out.cell_types)
plt.close(fig)
# </figure>

# <figure name="signatures_spatial">
show = scfg["gene_sets"][:1] + ["Reactive astrocytes", "Disease-associated microglia"]
show = [s for s in show if s in set(meta["signature"])]
gene_show = [g for g in scfg.get("single_genes", []) if g in adata.var_names]
panels = [("sig", s) for s in show] + [("gene", g) for g in gene_show]
fig, axes = plt.subplots(len(panels), len(samples), figsize=(2.9 * len(samples), 2.9 * len(panels)), squeeze=False)
for i, (kind, name) in enumerate(panels):
    if kind == "sig":
        col = meta.set_index("signature").loc[name, "column"]
        allv = adata.obs[col].to_numpy()
    else:
        allv = adata[:, name].X.toarray().ravel()
    lo, hi = np.quantile(allv, [0.01, 0.99])
    for j, s in enumerate(samples):
        ax = axes[i, j]
        m = (adata.obs["sample"] == s).to_numpy()
        sub = adata.obs[m]
        ax.scatter(sub["x_lowres"], sub["y_lowres"], c=allv[m], cmap="viridis" if kind == "sig" else "magma",
                   vmin=lo, vmax=hi, s=3.5, linewidths=0)
        ax.set_aspect("equal"); ax.invert_yaxis(); ax.axis("off")
        if i == 0:
            ax.set_title(f"{s} ({group_of[s]})", fontsize=10)
        if j == 0:
            ax.text(-0.05, 0.5, name.replace("_", " ") if kind == "sig" else name, transform=ax.transAxes,
                    rotation=90, va="center", ha="right", fontsize=9, style="normal" if kind == "sig" else "italic")
fig.tight_layout()
fig.savefig(out.spatial)
plt.close(fig)
# </figure>

# <figure name="signatures_by_domain">
sig_names = meta["signature"].tolist()
fig, axes = plt.subplots(int(np.ceil(len(sig_names) / 3)), 3, figsize=(15, 3.3 * np.ceil(len(sig_names) / 3)),
                         squeeze=False)
for ax in axes.flat[len(sig_names):]:
    ax.axis("off")
for ax, name in zip(axes.flat, sig_names):
    d = scores[scores["signature"] == name]
    for k, g in enumerate([ref, trt]):
        dd = d[d["group"] == g]
        x = dd["domain"].map({dm: i for i, dm in enumerate(doms)}).to_numpy() + (k - 0.5) * 0.3
        ax.scatter(x, dd["score"], c=gcol[g], s=22, label=g, edgecolors="white", linewidths=0.4)
    ax.set_xticks(range(len(doms)), doms, rotation=45, ha="right", fontsize=8)
    ax.set_title(name.replace("_", " "), fontsize=10)
    ax.axhline(0, color="0.8", lw=0.6)
axes.flat[0].legend(frameon=False, fontsize=8)
fig.supylabel("Mean spot score per section")
fig.tight_layout()
fig.savefig(out.by_domain)
plt.close(fig)
# </figure>

write_csv(scores.round(5), out.scores)
write_csv(diff.round(5), out.diff)
write_csv(meta.drop(columns="column"), out.meta)
spot = adata.obs[meta["column"].tolist()].copy()
spot.columns = meta["signature"].tolist()
write_csv(spot.round(5).reset_index(names="spot"), out.spot_scores)
