"""STEP 06: spot-level differential expression inside each anatomical domain (PTX vs Ctrl).

No pseudobulk: for each domain, the spots of the treatment sections are compared with the spots of the
reference sections (scanpy rank_genes_groups, Wilcoxon rank-sum on log-normalized expression; log2FC of the
spot means). Because the spots of one section come from one mouse, spot p-values overstate the evidence, so
a DEG also has to be consistent across mice: in the domain, the mean expression of every treatment section
must be above (up) or below (down) the mean of every reference section (spatial_de.require_consistent).
The sections differ in sequencing depth per spot, which biases spot-level tests towards the deeper group, so
the counts are first downsampled to the same median depth in every section (spatial_de.equalize_depth).
Mitochondrial, ribosomal, haemoglobin and technical transcripts (spatial_de.exclude_genes) are not tested.
Writes results/spatial_de.csv (every tested gene), results/spatial_de_summary.csv and figures.
"""
import sys

sys.path.insert(0, snakemake.scriptdir)  # noqa: F821
from common import *  # noqa: E402,F401,F403

import anndata as ad  # noqa: E402
import scanpy as sc  # noqa: E402

cfg, log = setup(snakemake)  # noqa: F821
dcfg = cfg["spatial_de"]
out = snakemake.output  # noqa: F821
ref, trt = cfg["groups"]["reference"], cfg["groups"]["treatment"]
adata = ad.read_h5ad(snakemake.input.adata)  # noqa: F821
samples = sample_order(adata, cfg)
group_of = adata.obs.drop_duplicates("sample").set_index("sample")["group"].astype(str).to_dict()
ref_s = [s for s in samples if group_of[s] == ref]
trt_s = [s for s in samples if group_of[s] == trt]

# Depth equalization: Wilcoxon and log-scale means favour the deeper group (fewer zeros), and the sections
# differ in UMIs per spot. The counts of every spot are binomially downsampled by a section-specific factor so
# that all sections reach the median UMIs per spot of the shallowest one; then normalized again.
if dcfg.get("equalize_depth", True):
    rng = np.random.default_rng(cfg.get("seed", 0))
    C = adata.layers["counts"].tocsr().astype(np.int64)
    tot = np.asarray(C.sum(axis=1)).ravel()
    med = pd.Series(tot, index=adata.obs_names).groupby(adata.obs["sample"], observed=True).median()
    target = med.min()
    frac = (target / med).reindex(adata.obs["sample"]).to_numpy()
    C = C.astype(np.float64)
    rows = np.repeat(np.arange(C.shape[0]), np.diff(C.indptr))
    C.data = rng.binomial(C.data.astype(np.int64), frac[rows]).astype(np.float64)
    C.eliminate_zeros()
    log.info("Depth equalized to %.0f UMIs per spot (median); factors: %s", target,
             ", ".join(f"{k} {target / v:.2f}" for k, v in med.items()))
    adata.layers["counts_eq"] = C.astype(np.float32)
    adata.X = adata.layers["counts_eq"].copy()
    sc.pp.normalize_total(adata, target_sum=cfg["clustering"]["target_sum"])
    sc.pp.log1p(adata)

excl = adata.var_names.str.match(dcfg["exclude_genes"]) if dcfg.get("exclude_genes") else np.zeros(adata.n_vars, bool)
log.info("Genes excluded from the test (spatial_de.exclude_genes): %d", excl.sum())
adata = adata[:, ~excl].copy()

doms = [d for d in adata.obs["domain"].cat.categories if d != "Low quality"]
all_res, summary = [], []
for dom in doms:
    sub = adata[adata.obs["domain"] == dom].copy()
    n_per = sub.obs["sample"].value_counts().reindex(samples).fillna(0).astype(int)
    row = {"domain": dom, **{f"spots_{s}": int(n_per[s]) for s in samples}}
    if (n_per < dcfg["min_spots"]).any():
        log.info("%s: skipped (spots per section %s)", dom, n_per.to_dict())
        summary.append({**row, "tested": False, "genes_tested": 0, "up": 0, "down": 0})
        continue
    # genes expressed in >= min_pct of the spots of either group
    X = sub.X
    pct = pd.DataFrame({g: np.asarray((X[(sub.obs["group"] == g).to_numpy()] > 0).mean(axis=0)).ravel()
                        for g in (ref, trt)}, index=sub.var_names)
    keep = (pct.max(axis=1) >= dcfg["min_pct"]).to_numpy()
    sub = sub[:, keep].copy()
    sc.tl.rank_genes_groups(sub, "group", groups=[trt], reference=ref, method="wilcoxon", pts=False)
    r = sc.get.rank_genes_groups_df(sub, group=trt).rename(columns={
        "names": "gene", "scores": "stat", "logfoldchanges": "log2FC_scanpy", "pvals": "pvalue", "pvals_adj": "padj"})
    # log2FC of the spot means of normalized (not log) expression, and per-section means (log scale)
    norm = sub.X.copy()
    norm.data = np.expm1(norm.data)
    m_ref = np.asarray(norm[(sub.obs["group"] == ref).to_numpy()].mean(axis=0)).ravel()
    m_trt = np.asarray(norm[(sub.obs["group"] == trt).to_numpy()].mean(axis=0)).ravel()
    lfc = pd.Series(np.log2((m_trt + 1e-3) / (m_ref + 1e-3)), index=sub.var_names)
    sec = pd.DataFrame({s: np.asarray(sub.X[(sub.obs["sample"] == s).to_numpy()].mean(axis=0)).ravel()
                        for s in samples}, index=sub.var_names)
    r = r.set_index("gene")
    r["log2FC"] = lfc.reindex(r.index)
    r["mean_" + ref] = pd.Series(m_ref, index=sub.var_names).reindex(r.index)
    r["mean_" + trt] = pd.Series(m_trt, index=sub.var_names).reindex(r.index)
    r["pct_" + ref] = pct.loc[r.index, ref]
    r["pct_" + trt] = pct.loc[r.index, trt]
    for s in samples:
        r[f"logmean_{s}"] = sec.loc[r.index, s]
    lo_t, hi_t = sec.loc[r.index, trt_s].min(axis=1), sec.loc[r.index, trt_s].max(axis=1)
    lo_r, hi_r = sec.loc[r.index, ref_s].min(axis=1), sec.loc[r.index, ref_s].max(axis=1)
    r["consistent"] = np.where(lo_t > hi_r, "up", np.where(hi_t < lo_r, "down", "no"))
    sig = (r["padj"] < dcfg["padj"]) & (r["log2FC"].abs() > dcfg["lfc"])
    if dcfg.get("require_consistent", True):
        sig &= ((r["log2FC"] > 0) & (r["consistent"] == "up")) | ((r["log2FC"] < 0) & (r["consistent"] == "down"))
    r["DEG"] = np.where(sig, np.where(r["log2FC"] > 0, "up", "down"), "no")
    r.insert(0, "domain", dom)
    all_res.append(r.reset_index())
    n_up, n_down = int((r["DEG"] == "up").sum()), int((r["DEG"] == "down").sum())
    n_wo = int(((r["padj"] < dcfg["padj"]) & (r["log2FC"].abs() > dcfg["lfc"])).sum())
    summary.append({**row, "tested": True, "genes_tested": len(r), "padj_lfc_only": n_wo, "up": n_up, "down": n_down})
    log.info("%s: %d genes, %d pass padj/lfc, %d up / %d down after the consistency filter", dom, len(r), n_wo,
             n_up, n_down)

res = pd.concat(all_res, ignore_index=True)
summ = pd.DataFrame(summary)
tested = summ.loc[summ["tested"], "domain"].tolist()

# ---- figures -------------------------------------------------------------------------------------------
# <figure name="spatial_de_counts">
fig, ax = plt.subplots(figsize=(7, 0.6 + 0.45 * len(tested)))
s2 = summ.set_index("domain").loc[tested]
y = np.arange(len(tested))
ax.barh(y, s2["up"], color="#CC0000", label=f"up in {trt}")
ax.barh(y, -s2["down"], color="#3399FF", label=f"down in {trt}")
for yi, (u, d) in enumerate(zip(s2["up"], s2["down"])):
    ax.text(u + 0.5, yi, str(u), va="center", fontsize=8)
    ax.text(-d - 0.5, yi, str(d), va="center", ha="right", fontsize=8)
ax.set_yticks(y, tested)
ax.invert_yaxis()
ax.axvline(0, color="black", lw=0.6)
lim = max(s2["up"].max(), s2["down"].max(), 1) * 1.25
ax.set_xlim(-lim, lim)
ax.set_xlabel("DEGs (spot level, consistent in every section pair)")
ax.legend(frameon=False, fontsize=8, loc="lower right")
fig.tight_layout()
fig.savefig(out.counts)
plt.close(fig)
# </figure>

# <figure name="spatial_de_volcano">
n = len(tested)
ncols = 4
nrows = int(np.ceil(n / ncols))
fig, axes = plt.subplots(nrows, ncols, figsize=(4.2 * ncols, 3.8 * nrows), squeeze=False)
for ax in axes.flat[n:]:
    ax.axis("off")
cmap = {"up": "#CC0000", "down": "#3399FF", "no": "0.75"}
for ax, dom in zip(axes.flat, tested):
    d = res[res["domain"] == dom]
    yv = -np.log10(d["padj"].clip(lower=1e-300))
    ax.scatter(d["log2FC"], yv, c=d["DEG"].map(cmap).to_list(), s=4, linewidths=0)
    lab = d[d["DEG"] != "no"].nsmallest(8, "padj")
    for _, rr in lab.iterrows():
        ax.annotate(rr["gene"], (rr["log2FC"], -np.log10(max(rr["padj"], 1e-300))), fontsize=7, style="italic",
                    xytext=(2, 2), textcoords="offset points")
    ax.axvline(dcfg["lfc"], color="0.6", ls="--", lw=0.6)
    ax.axvline(-dcfg["lfc"], color="0.6", ls="--", lw=0.6)
    ax.axhline(-np.log10(dcfg["padj"]), color="0.6", ls="--", lw=0.6)
    ax.set_title(f"{dom} ({(d['DEG'] == 'up').sum()} up / {(d['DEG'] == 'down').sum()} down)", fontsize=10)
    ax.set_xlabel(f"log2FC ({trt} / {ref})")
    ax.set_ylabel("-log10 padj (spots)")
fig.tight_layout()
fig.savefig(out.volcano)
plt.close(fig)
# </figure>

# <figure name="spatial_de_genes">
# Top consistent DEGs of the main domain on the tissue
main = dcfg["volcano_domain"] if dcfg["volcano_domain"] in tested else (tested[0] if tested else None)
d = res[(res["domain"] == main) & (res["DEG"] != "no")].sort_values("padj")
genes = d["gene"].head(6).tolist()
if not genes:
    d = res[res["domain"] == main].sort_values("padj")
    genes = d["gene"].head(6).tolist()
fig, axes = plt.subplots(max(len(genes), 1), len(samples), figsize=(2.9 * len(samples), 2.9 * max(len(genes), 1)),
                         squeeze=False)
for i, g in enumerate(genes):
    v_all = adata[:, g].X.toarray().ravel()
    vmax = np.quantile(v_all[(adata.obs["domain"] == main).to_numpy()], 0.99) or v_all.max()
    for j, s in enumerate(samples):
        ax = axes[i, j]
        m = (adata.obs["sample"] == s).to_numpy()
        o = adata.obs[m]
        inside = (o["domain"] == main).to_numpy()
        ax.scatter(o["x_lowres"][~inside], o["y_lowres"][~inside], c="0.9", s=3.5, linewidths=0)
        ax.scatter(o["x_lowres"][inside], o["y_lowres"][inside], c=v_all[m][inside], cmap="magma", vmin=0, vmax=vmax,
                   s=3.5, linewidths=0)
        ax.set_aspect("equal"); ax.invert_yaxis(); ax.axis("off")
        if i == 0:
            ax.set_title(f"{s} ({group_of[s]})", fontsize=10)
        if j == 0:
            ax.text(-0.05, 0.5, g, transform=ax.transAxes, rotation=90, va="center", ha="right", fontsize=11,
                    style="italic")
fig.suptitle(f"Top spot-level DEGs in the {main} (domain spots coloured, others grey)", y=1.0)
fig.tight_layout()
fig.savefig(out.genes)
plt.close(fig)
# </figure>

write_csv(res.round(6), out.table)
write_csv(summ, out.summary)
