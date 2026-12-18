"""Helpers shared by the Visium scripts (sourced through Snakemake's `script:` directive).

Every script starts with
    sys.path.insert(0, snakemake.scriptdir); from common import *
and then gets the config, the log redirection, the group order/colours and a few plotting helpers.
"""
import gzip
import io
import logging
import os
import sys
import warnings

import numpy as np
import pandas as pd

warnings.filterwarnings("ignore", category=FutureWarning)
warnings.filterwarnings("ignore", category=UserWarning)

import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

plt.rcParams.update({"figure.dpi": 100, "savefig.dpi": 110, "savefig.bbox": "tight",
                     "font.size": 10, "axes.spines.top": False, "axes.spines.right": False})


def setup(snakemake):
    """Redirects stdout/stderr to the rule log and returns (config, logger)."""
    log_file = snakemake.log[0] if len(snakemake.log) else None
    if log_file:
        os.makedirs(os.path.dirname(log_file) or ".", exist_ok=True)
        fh = open(log_file, "w", buffering=1)
        sys.stdout = sys.stderr = fh
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s", stream=sys.stdout, force=True)
    log = logging.getLogger("visium")
    cfg = snakemake.config
    np.random.seed(cfg.get("seed", 0))
    return cfg, log


def group_order(cfg):
    return list(cfg["groups"]["order"])


def group_colors(cfg):
    return dict(cfg["groups"]["colors"])


def data_root():
    root = os.environ.get("DATA", "")
    if not root:
        raise RuntimeError("Set the DATA environment variable (heavy files live in $DATA/<dataset>/)")
    return root


def read_gz_image(path):
    """Reads a gzipped PNG/JPG into a float array in [0, 1]."""
    from PIL import Image
    with gzip.open(path, "rb") as f:
        img = Image.open(io.BytesIO(f.read())).convert("RGB")
    return np.asarray(img, dtype=np.float32) / 255.0


def sample_order(adata, cfg):
    """Samples sorted by group (config order), then by name."""
    obs = adata.obs[["sample", "group"]].drop_duplicates()
    obs["g"] = obs["group"].map({g: i for i, g in enumerate(group_order(cfg))})
    return obs.sort_values(["g", "sample"])["sample"].tolist()


def spatial_panels(adata, cfg, color_fn, ncols=None, panel_size=3.6, title_fn=None, img_alpha=1.0):
    """One panel per section with the low-resolution H&E image; `color_fn(ax, sub, s)` draws the spots of
    the AnnData subset `sub` (obs columns x_lowres / y_lowres) with marker size `s` (points^2, one Visium
    spot). Returns (fig, axes)."""
    samples = sample_order(adata, cfg)
    n = len(samples)
    ncols = ncols or n
    nrows = int(np.ceil(n / ncols))
    fig, axes = plt.subplots(nrows, ncols, figsize=(panel_size * ncols, panel_size * nrows * 1.08), squeeze=False)
    for ax in axes.flat:
        ax.axis("off")
    for ax, smp in zip(axes.flat, samples):
        sub = adata[adata.obs["sample"] == smp]
        ax.imshow(adata.uns["spatial"][smp]["images"]["lowres"], alpha=img_alpha)
        x, y = sub.obs["x_lowres"].to_numpy(), sub.obs["y_lowres"].to_numpy()
        pad = 12
        span = max(x.max() - x.min(), y.max() - y.min()) + 2 * pad
        cx, cy = (x.max() + x.min()) / 2, (y.max() + y.min()) / 2
        ax.set_xlim(cx - span / 2, cx + span / 2)
        ax.set_ylim(cy + span / 2, cy - span / 2)
        ax.set_aspect("equal")
        # one spot diameter in data units -> points
        sf = adata.uns["spatial"][smp]["scalefactors"]
        diam = sf["spot_diameter_fullres"] * sf["tissue_lowres_scalef"]
        width_pt = ax.get_position().width * fig.get_size_inches()[0] * 72
        size = (diam / span * width_pt * 1.6) ** 2  # spots are 55 µm on a 100 µm grid: enlarged to tile the tissue
        color_fn(ax, sub, size)
        g = sub.obs["group"].iloc[0]
        ax.set_title(title_fn(smp, sub) if title_fn else f"{smp} ({g})", fontsize=10)
    return fig, axes


def write_csv(df, path, **kw):
    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
    df.to_csv(path, index=kw.pop("index", False), **kw)


def read_gmt(paths):
    """{gene set name: [genes]} from one or more GMT files."""
    sets = {}
    for p in [paths] if isinstance(paths, str) else paths:
        with open(p) as f:
            for line in f:
                parts = line.rstrip("\n").split("\t")
                if len(parts) > 2:
                    sets[parts[0]] = [g for g in parts[2:] if g]
    return sets
