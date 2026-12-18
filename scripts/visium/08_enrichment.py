"""STEP 08: gene-set enrichment of the spot-level DE of each domain (GSEA preranked, gseapy).

Genes of each tested domain are ranked by the Wilcoxon statistic of 06_spatial_de.py (PTX vs Ctrl, positive =
higher in PTX) and tested against the MSigDB mouse collections in enrichment.gsea_collections (GMT files of
the gene_sets rule). Writes results/gsea.csv (every term with FDR, NES, leading-edge genes) and figures.
"""
import os
import sys

sys.path.insert(0, snakemake.scriptdir)  # noqa: F821
from common import *  # noqa: E402,F401,F403

import gseapy as gp  # noqa: E402

cfg, log = setup(snakemake)  # noqa: F821
ecfg = cfg["enrichment"]
out = snakemake.output  # noqa: F821
seed = cfg.get("seed", 0)
trt, ref = cfg["groups"]["treatment"], cfg["groups"]["reference"]
de = pd.read_csv(snakemake.input.de)  # noqa: F821
gmt_files = dict(zip(snakemake.params.collections, snakemake.input.gmt))  # noqa: F821
doms = list(dict.fromkeys(de["domain"]))

res = []
for coll in ecfg["gsea_collections"]:
    sets = read_gmt(gmt_files[coll])
    for dom in doms:
        rnk = de[de["domain"] == dom][["gene", "stat"]].dropna().drop_duplicates("gene")
        rnk = rnk.sort_values("stat", ascending=False).set_index("gene")["stat"]
        pre = gp.prerank(rnk=rnk, gene_sets=sets, min_size=ecfg["min_size"], max_size=ecfg["max_size"],
                         permutation_num=ecfg["permutations"], seed=seed, threads=snakemake.threads,  # noqa: F821
                         outdir=None, verbose=False)
        r = pre.res2d.rename(columns={"Term": "term", "NES": "NES", "NOM p-val": "pvalue", "FDR q-val": "fdr",
                                      "Lead_genes": "leading_edge", "Tag %": "tag_pct"})
        r = r[["term", "ES", "NES", "pvalue", "fdr", "tag_pct", "leading_edge"]].copy()
        for c in ["ES", "NES", "pvalue", "fdr"]:
            r[c] = pd.to_numeric(r[c], errors="coerce")
        r.insert(0, "domain", dom)
        r.insert(0, "collection", coll)
        res.append(r)
        log.info("%s / %s: %d sets, %d at FDR < %g (%d up, %d down)", coll, dom, len(r), (r["fdr"] < ecfg["fdr"]).sum(),
                 ecfg["fdr"], ((r["fdr"] < ecfg["fdr"]) & (r["NES"] > 0)).sum(),
                 ((r["fdr"] < ecfg["fdr"]) & (r["NES"] < 0)).sum())
res = pd.concat(res, ignore_index=True).sort_values(["collection", "domain", "fdr", "pvalue"])


def short(t, n=48):
    t = t.replace("HALLMARK_", "").replace("GOBP_", "").replace("_", " ").lower()
    return t if len(t) <= n else t[: n - 1] + "…"


def heat(coll, path, title, top_n):
    d = res[res["collection"] == coll]
    sig = d[d["fdr"] < ecfg["fdr"]]
    if coll == "hallmark":
        terms = sig["term"].unique().tolist()
    else:  # top terms by FDR in each direction, pooled over domains
        terms = list(dict.fromkeys(
            sig[sig["NES"] > 0].sort_values("fdr")["term"].head(top_n).tolist()
            + sig[sig["NES"] < 0].sort_values("fdr")["term"].head(top_n).tolist()))
    fig_h = 1.5 + 0.28 * max(len(terms), 1)
    fig, ax = plt.subplots(figsize=(1.8 + 0.7 * len(doms) + 3.2, fig_h))
    if not terms:
        ax.text(0.5, 0.5, f"No {coll} set at FDR < {ecfg['fdr']}", ha="center", va="center")
        ax.axis("off")
    else:
        nes = d.pivot_table(index="term", columns="domain", values="NES").reindex(index=terms, columns=doms)
        fdr = d.pivot_table(index="term", columns="domain", values="fdr").reindex(index=terms, columns=doms)
        order = nes.mean(axis=1).sort_values(ascending=False).index
        nes, fdr = nes.loc[order], fdr.loc[order]
        v = np.nanmax(np.abs(nes.to_numpy()))
        im = ax.imshow(nes.to_numpy(), cmap="RdBu_r", vmin=-v, vmax=v, aspect="auto")
        for i in range(nes.shape[0]):
            for j in range(nes.shape[1]):
                if fdr.iloc[i, j] < ecfg["fdr"]:
                    ax.text(j, i, "*", ha="center", va="center", fontsize=9)
        ax.set_xticks(range(len(doms)), doms, rotation=45, ha="right")
        ax.set_yticks(range(len(order)), [short(t) for t in order], fontsize=8)
        plt.colorbar(im, ax=ax, fraction=0.03, label=f"NES ({trt} vs {ref})")
        ax.set_title(title + f" (* FDR < {ecfg['fdr']})")
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)


# <figure name="gsea_hallmark">
heat("hallmark", out.hallmark, "Hallmark GSEA per domain", None)
# </figure>
# <figure name="gsea_go">
heat("go_bp", out.go, "GO biological process: top terms", ecfg["top_n_plot"])
# </figure>

write_csv(res, out.table)
