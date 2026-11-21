"""STEP 01: Space Ranger outputs (GEO) -> one AnnData with every section.

Reads, for each sample kept by the config (groups.patterns minus groups.exclude), the filtered feature-barcode
matrix (spots under the tissue), the spot positions, the scale factors and the low-resolution H&E image from
$DATA/<input.raw_dir>. Writes data/adata_raw.h5ad (raw UMI counts in X, Ensembl IDs as var_names made
unique by symbol, spatial coordinates in obsm["spatial"], images in uns["spatial"][sample]) and
results/samples.csv.
"""
import glob
import json
import gzip
import os
import re
import sys

sys.path.insert(0, snakemake.scriptdir)  # noqa: F821
from common import *  # noqa: E402,F401,F403

import anndata as ad  # noqa: E402
import scipy.io  # noqa: E402
import scipy.sparse as sp  # noqa: E402

cfg, log = setup(snakemake)  # noqa: F821
raw_dir = os.path.join(data_root(), cfg["input"]["raw_dir"])
if not os.path.isdir(raw_dir):
    raise FileNotFoundError(f"{raw_dir} not found: download and extract {cfg['input']['raw_url']}")

# ---- samples ---------------------------------------------------------------------------------------
prefixes = sorted(os.path.basename(p)[: -len("_matrix.mtx.gz")] for p in glob.glob(f"{raw_dir}/*_matrix.mtx.gz"))
patterns = cfg["groups"]["patterns"]
rows = []
for p in prefixes:
    name = re.sub(r"^GSM[0-9]+_", "", p)
    hit = [g for g, rx in patterns.items() if re.search(rx, name)]
    if not hit:
        raise ValueError(f"Sample {name} matches no pattern in groups.patterns")
    rows.append({"GEO_ID": p.split("_")[0], "sample": name, "group": hit[0], "prefix": p})
samples = pd.DataFrame(rows)
excluded = samples[samples["group"].isin(cfg["groups"].get("exclude", []))]
log.info("Samples excluded by group %s: %s", cfg["groups"].get("exclude", []), ", ".join(excluded["sample"]))
samples = samples[samples["group"].isin(group_order(cfg))].copy()
samples["g"] = samples["group"].map({g: i for i, g in enumerate(group_order(cfg))})
samples = samples.sort_values(["g", "sample"]).drop(columns="g").reset_index(drop=True)
log.info("Samples used: %s", ", ".join(f"{s} ({g})" for s, g in zip(samples["sample"], samples["group"])))


def raw(prefix, suffix):
    return os.path.join(raw_dir, f"{prefix}_{suffix}")


# ---- read every section ------------------------------------------------------------------------------
adatas = {}
features = None
for _, row in samples.iterrows():
    p, s = row["prefix"], row["sample"]
    m = scipy.io.mmread(raw(p, "matrix.mtx.gz")).T.tocsr().astype(np.float32)  # spots x genes
    feat = pd.read_csv(raw(p, "features.tsv.gz"), sep="\t", header=None, names=["gene_id", "symbol", "type"])
    if features is None:
        features = feat
    if not feat["gene_id"].equals(features["gene_id"]):
        raise ValueError(f"{s}: features differ from the first sample")
    bc = pd.read_csv(raw(p, "barcodes.tsv.gz"), header=None)[0].tolist()
    pos = pd.read_csv(raw(p, "tissue_positions_list.csv.gz"), header=None,
                      names=["barcode", "in_tissue", "array_row", "array_col", "pxl_row", "pxl_col"]).set_index("barcode")
    pos = pos.loc[bc]
    if not (pos["in_tissue"] == 1).all():
        raise ValueError(f"{s}: barcodes outside the tissue in the filtered matrix")
    with gzip.open(raw(p, "scalefactors_json.json.gz"), "rt") as f:
        sf = json.load(f)
    img = read_gz_image(raw(p, "tissue_lowres_image.png.gz"))

    a = ad.AnnData(X=sp.csr_matrix(m))
    a.obs_names = [f"{s}_{b}" for b in bc]
    a.var_names = features["gene_id"].tolist()
    a.var["gene_id"] = features["gene_id"].to_numpy()
    a.var["symbol"] = features["symbol"].to_numpy()
    a.var["feature_type"] = features["type"].to_numpy()
    a.obs["barcode"] = bc
    a.obs["sample"] = s
    a.obs["group"] = row["group"]
    a.obs["GEO_ID"] = row["GEO_ID"]
    a.obs["array_row"] = pos["array_row"].to_numpy()
    a.obs["array_col"] = pos["array_col"].to_numpy()
    # full-resolution pixel coordinates (x = column, y = row), as scanpy/squidpy expect
    a.obsm["spatial"] = pos[["pxl_col", "pxl_row"]].to_numpy().astype(float)
    a.obs["x_lowres"] = a.obsm["spatial"][:, 0] * sf["tissue_lowres_scalef"]
    a.obs["y_lowres"] = a.obsm["spatial"][:, 1] * sf["tissue_lowres_scalef"]
    a.uns["spatial"] = {s: {"images": {"lowres": img}, "scalefactors": sf,
                            "metadata": {"source": "Space Ranger 1.2.1 (GEO)"}}}
    adatas[s] = a
    log.info("%s: %d spots under the tissue, %.0f UMIs", s, a.n_obs, a.X.sum())

adata = ad.concat(adatas, join="inner", merge="first", uns_merge="unique")
adata.obs["sample"] = pd.Categorical(adata.obs["sample"], categories=samples["sample"].tolist())
adata.obs["group"] = pd.Categorical(adata.obs["group"], categories=group_order(cfg))
adata = adata[:, adata.var["feature_type"] == "Gene Expression"].copy()
log.info("Combined: %d spots x %d genes", adata.n_obs, adata.n_vars)

os.makedirs("data", exist_ok=True)
adata.write_h5ad(snakemake.output.adata, compression="gzip")  # noqa: F821
spots = adata.obs.groupby("sample", observed=True).size().rename("spots_in_tissue")
umis = pd.Series(np.asarray(adata.X.sum(axis=1)).ravel(), index=adata.obs_names).groupby(adata.obs["sample"], observed=True).sum()
samples = samples.set_index("sample").join(spots).join(umis.rename("total_umis").astype(int)).reset_index()
samples["group_label"] = samples["group"].map(cfg["groups"]["labels"])
write_csv(samples[["sample", "GEO_ID", "group", "group_label", "spots_in_tissue", "total_umis"]],
          snakemake.output.samples)  # noqa: F821
