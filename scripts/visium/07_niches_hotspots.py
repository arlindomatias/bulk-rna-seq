"""STEP 07: spatial niches and signature hotspots.

Niches: for each spot, the cell-type scores (signatures.cell_types) are averaged over the spot and its
neighbours within niches.n_rings rings of the Visium grid (its microenvironment). The standardized profiles
of all sections are clustered with k-means (niches.n_niches); each niche is named after the cell types
enriched in its centroid. Niche frequencies per section are compared between groups, and the neighbourhood
enrichment of the niches (squidpy) is computed separately in the Ctrl and PTX sections.

Hotspots: local Getis-Ord Gi* of each signature in hotspots.signatures, per section, on the grid graph
(hotspots.n_rings rings, the spot included). Gi* z-scores are tested one-sided for high values; spots with
BH FDR < hotspots.fdr are hotspots. The hotspot fraction per section and domain is the unit of comparison.
Writes results/niches.csv, results/niche_frequencies.csv, results/niche_nhood_enrichment.csv,
results/hotspots.csv and figures.
"""
import sys

sys.path.insert(0, snakemake.scriptdir)  # noqa: F821
from common import *  # noqa: E402,F401,F403

import anndata as ad  # noqa: E402
import scipy.sparse as sp  # noqa: E402
import squidpy as sq  # noqa: E402
from scipy.stats import false_discovery_control, norm  # noqa: E402
from sklearn.cluster import KMeans  # noqa: E402

cfg, log = setup(snakemake)  # noqa: F821
out = snakemake.output  # noqa: F821
seed = cfg.get("seed", 0)
ncfg, hcfg = cfg["niches"], cfg["hotspots"]
ref, trt = cfg["groups"]["reference"], cfg["groups"]["treatment"]
gcol = group_colors(cfg)
adata = ad.read_h5ad(snakemake.input.adata)  # noqa: F821
scores = pd.read_csv(snakemake.input.spot_scores, index_col="spot").loc[adata.obs_names]  # noqa: F821
samples = sample_order(adata, cfg)
group_of = adata.obs.drop_duplicates("sample").set_index("sample")["group"].astype(str).to_dict()
cell_types = list(cfg["signatures"]["cell_types"])


def grid_graph(sub, n_rings):
    """Binary adjacency (spots x spots) of the Visium grid within one section, self-loops included."""
    sq.gr.spatial_neighbors(sub, coord_type="grid", n_neighs=6, n_rings=n_rings)
    A = sub.obsp["spatial_connectivities"].copy()
    A.data[:] = 1.0
    return (A + sp.identity(A.shape[0], format="csr")).tocsr()


# ---- niches ------------------------------------------------------------------------------------------------
smooth = []
for s in samples:
    m = (adata.obs["sample"] == s).to_numpy()
    sub = adata[m].copy()
    A = grid_graph(sub, ncfg["n_rings"])
    deg = np.asarray(A.sum(axis=1)).ravel()
    S = scores.loc[sub.obs_names, cell_types].to_numpy()
    smooth.append(pd.DataFrame((A @ S) / deg[:, None], index=sub.obs_names, columns=cell_types))
smooth = pd.concat(smooth).loc[adata.obs_names]
Z = (smooth - smooth.mean()) / smooth.std()
km = KMeans(n_clusters=ncfg["n_niches"], n_init=20, random_state=seed).fit(Z.to_numpy())
cent = pd.DataFrame(km.cluster_centers_, columns=cell_types)
# niches numbered from the most to the least neuronal; named after the (up to) two most enriched cell types
order = sorted(range(len(cent)), key=lambda k: -cent.loc[k, "Neurons"])
names = {}
for rank, k in enumerate(order, start=1):
    top = cent.loc[k].sort_values(ascending=False)
    pos = [c for c, v in top.items() if v > 0][:2]
    names[k] = f"N{rank}: " + (" + ".join(pos) if pos else "low scores")
labels = [names[k] for k in order]
adata.obs["niche"] = pd.Categorical([names[k] for k in km.labels_], categories=labels)
cent.index = [names[k] for k in cent.index]
cent = cent.loc[labels]
log.info("Niches:\n%s", cent.round(2).to_string())

freq = adata.obs.groupby(["sample", "niche"], observed=False).size().rename("spots").reset_index()
freq["group"] = freq["sample"].map(group_of)
freq["fraction"] = freq["spots"] / freq.groupby("sample", observed=False)["spots"].transform("sum")
dom_niche = pd.crosstab(adata.obs["domain"], adata.obs["niche"], normalize="index")

# neighbourhood enrichment of the niches, per group
nz = {}
for g in (ref, trt):
    sub = adata[adata.obs["group"] == g].copy()
    sub.obs["niche"] = sub.obs["niche"].cat.set_categories(labels)
    sq.gr.spatial_neighbors(sub, coord_type="grid", n_neighs=6, n_rings=1, library_key="sample")
    sq.gr.nhood_enrichment(sub, cluster_key="niche", seed=seed, n_jobs=1, show_progress_bar=False)
    nz[g] = pd.DataFrame(sub.uns["niche_nhood_enrichment"]["zscore"], index=labels, columns=labels)
nz_long = pd.concat({g: z.stack() for g, z in nz.items()}, axis=1).reset_index()
nz_long.columns = ["niche_a", "niche_b", f"z_{ref}", f"z_{trt}"]

# ---- hotspots (Getis-Ord Gi*) ------------------------------------------------------------------------------
hot = pd.DataFrame(False, index=adata.obs_names, columns=hcfg["signatures"])
giz = pd.DataFrame(0.0, index=adata.obs_names, columns=hcfg["signatures"])
for s in samples:
    m = (adata.obs["sample"] == s).to_numpy()
    sub = adata[m].copy()
    A = grid_graph(sub, hcfg["n_rings"])
    n = A.shape[0]
    W = np.asarray(A.sum(axis=1)).ravel()  # binary weights: sum of w = sum of w^2
    for sig in hcfg["signatures"]:
        x = scores.loc[sub.obs_names, sig].to_numpy()
        xbar, sd = x.mean(), x.std()
        z = (A @ x - xbar * W) / (sd * np.sqrt((n * W - W ** 2) / (n - 1)))
        q = false_discovery_control(norm.sf(z))
        giz.loc[sub.obs_names, sig] = z
        hot.loc[sub.obs_names, sig] = q < hcfg["fdr"]
hs = []
obs = adata.obs[["sample", "domain"]]
for sig in hcfg["signatures"]:
    h = pd.concat([obs, hot[sig].rename("hot")], axis=1)
    t = h.groupby(["sample", "domain"], observed=True)["hot"].agg(["sum", "size"]).reset_index()
    tot = h.groupby("sample", observed=True)["hot"].agg(["sum", "size"]).reset_index()
    tot["domain"] = "Whole section"
    t = pd.concat([tot, t], ignore_index=True)
    t["signature"] = sig
    hs.append(t)
hs = pd.concat(hs).rename(columns={"sum": "hotspot_spots", "size": "spots"})
hs["fraction"] = hs["hotspot_spots"] / hs["spots"]
hs["group"] = hs["sample"].map(group_of)
hs = hs[["signature", "domain", "sample", "group", "spots", "hotspot_spots", "fraction"]]
for sig in hcfg["signatures"]:
    w = hs[(hs["signature"] == sig) & (hs["domain"] == "Whole section")].set_index("sample")["fraction"]
    log.info("Hotspots %s: %s", sig, ", ".join(f"{k} {v:.1%}" for k, v in w.items()))

# ---- figures ------------------------------------------------------------------------------------------------
pal = plt.get_cmap("Set2").colors + plt.get_cmap("Dark2").colors
ncol = {l: matplotlib.colors.to_hex(pal[i % len(pal)]) for i, l in enumerate(labels)}


def draw(ax, sub, s):
    ax.scatter(sub.obs["x_lowres"], sub.obs["y_lowres"], c=sub.obs["niche"].map(ncol).to_list(), s=s, linewidths=0)


# <figure name="niches_spatial">
fig, axes = spatial_panels(adata, cfg, draw, panel_size=4.2)
handles = [plt.Line2D([], [], marker="o", ls="", color=ncol[l], label=l) for l in labels]
fig.legend(handles=handles, loc="lower center", ncol=2, frameon=False, fontsize=9, bbox_to_anchor=(0.5, -0.16))
fig.tight_layout()
fig.savefig(out.niches_spatial)
plt.close(fig)
# </figure>

# <figure name="niche_profiles">
fig, axes = plt.subplots(1, 2, figsize=(14, 0.9 + 0.45 * len(labels)), gridspec_kw={"width_ratios": [1, 1.1]})
im = axes[0].imshow(cent.to_numpy(), cmap="RdBu_r", vmin=-2, vmax=2, aspect="auto")
axes[0].set_xticks(range(len(cell_types)), cell_types, rotation=50, ha="right")
axes[0].set_yticks(range(len(labels)), labels)
axes[0].set_title("Niche centroids (neighbourhood cell-type scores, z)")
plt.colorbar(im, ax=axes[0], fraction=0.04)
dn = dom_niche.reindex(columns=labels)
im2 = axes[1].imshow(dn.to_numpy(), cmap="Greys", vmin=0, vmax=1, aspect="auto")
axes[1].set_xticks(range(len(labels)), [l.split(":")[0] for l in labels])
axes[1].set_yticks(range(len(dn)), dn.index)
axes[1].set_title("Niches within each domain (row fractions)")
plt.colorbar(im2, ax=axes[1], fraction=0.04)
fig.tight_layout()
fig.savefig(out.profiles)
plt.close(fig)
# </figure>

# <figure name="niche_frequencies">
fig, ax = plt.subplots(figsize=(11, 4))
x = np.arange(len(labels))
w = 0.8 / len(samples)
for i, s in enumerate(samples):
    f = freq[freq["sample"] == s].set_index("niche").reindex(labels)["fraction"]
    ax.bar(x + (i - (len(samples) - 1) / 2) * w, f, width=w, color=gcol[group_of[s]],
           alpha=0.55 + 0.45 * (i % 2), edgecolor="white", label=f"{s} ({group_of[s]})")
ax.set_xticks(x, [l.replace(": ", ":\n") for l in labels], fontsize=8)
ax.set_ylabel("Fraction of spots in the section")
ax.legend(frameon=False, fontsize=8, ncol=len(samples))
fig.tight_layout()
fig.savefig(out.frequencies)
plt.close(fig)
# </figure>

# <figure name="niche_nhood_groups">
fig, axes = plt.subplots(1, 3, figsize=(18, 5.5))
v = max(np.nanmax(np.abs(nz[ref].to_numpy())), np.nanmax(np.abs(nz[trt].to_numpy())))
short = [l.split(":")[0] for l in labels]
for ax, (title, mat, vm) in zip(axes, [(ref, nz[ref], v), (trt, nz[trt], v), (f"{trt} - {ref}", nz[trt] - nz[ref], None)]):
    vm = vm or np.nanmax(np.abs(mat.to_numpy()))
    im = ax.imshow(mat.to_numpy(), cmap="RdBu_r", vmin=-vm, vmax=vm)
    ax.set_xticks(range(len(labels)), short)
    ax.set_yticks(range(len(labels)), labels if ax is axes[0] else short, fontsize=8)
    ax.set_title(f"Neighbourhood enrichment z: {title}")
    plt.colorbar(im, ax=ax, fraction=0.04)
fig.tight_layout()
fig.savefig(out.nhood_groups)
plt.close(fig)
# </figure>

# <figure name="hotspots_spatial">
sigs = hcfg["signatures"]
fig, axes = plt.subplots(len(sigs), len(samples), figsize=(2.9 * len(samples), 2.9 * len(sigs)), squeeze=False)
for i, sig in enumerate(sigs):
    for j, s in enumerate(samples):
        ax = axes[i, j]
        m = (adata.obs["sample"] == s).to_numpy()
        o = adata.obs[m]
        h = hot.loc[o.index, sig].to_numpy()
        ax.scatter(o["x_lowres"][~h], o["y_lowres"][~h], c="0.88", s=3.5, linewidths=0)
        ax.scatter(o["x_lowres"][h], o["y_lowres"][h], c="#d6336c", s=3.5, linewidths=0)
        ax.set_aspect("equal"); ax.invert_yaxis(); ax.axis("off")
        if i == 0:
            ax.set_title(f"{s} ({group_of[s]})", fontsize=10)
        if j == 0:
            ax.text(-0.05, 0.5, sig.replace("_", " ").replace("HALLMARK ", ""), transform=ax.transAxes, rotation=90,
                    va="center", ha="right", fontsize=8)
fig.suptitle("Getis-Ord Gi* hotspots (pink: FDR < %g)" % hcfg["fdr"], y=1.0)
fig.tight_layout()
fig.savefig(out.hotspots_spatial)
plt.close(fig)
# </figure>

# <figure name="hotspot_fractions">
doms = ["Whole section"] + [d for d in adata.obs["domain"].cat.categories if d != "Low quality"]
fig, axes = plt.subplots(1, len(sigs), figsize=(4.6 * len(sigs), 4.2), squeeze=False)
for ax, sig in zip(axes.flat, sigs):
    d = hs[hs["signature"] == sig]
    for k, g in enumerate([ref, trt]):
        dd = d[d["group"] == g]
        xx = dd["domain"].map({dm: i for i, dm in enumerate(doms)}).to_numpy() + (k - 0.5) * 0.3
        ax.scatter(xx, 100 * dd["fraction"], c=gcol[g], s=22, label=g, edgecolors="white", linewidths=0.4)
    ax.set_xticks(range(len(doms)), doms, rotation=50, ha="right", fontsize=8)
    ax.set_title(sig.replace("_", " "), fontsize=9)
    ax.set_ylabel("% of spots in hotspots")
axes.flat[0].legend(frameon=False, fontsize=8)
fig.tight_layout()
fig.savefig(out.hotspot_fractions)
plt.close(fig)
# </figure>

niche_tab = cent.round(3).reset_index(names="niche")
niche_tab["spots"] = adata.obs["niche"].value_counts().reindex(labels).to_numpy()
write_csv(niche_tab, out.niches)
write_csv(freq.round(5), out.niche_freq)
write_csv(nz_long.round(3), out.niche_nhood)
write_csv(hs.round(5), out.hotspots)
spot = pd.concat([adata.obs[["sample", "domain", "niche"]], giz.add_prefix("GiZ_").round(3),
                  hot.add_prefix("hot_")], axis=1)
write_csv(spot.reset_index(names="spot"), out.spot_table)
