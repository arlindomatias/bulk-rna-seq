"""Versions and dates of the annotation resources a report used (read from files that already exist)."""
import datetime
import glob
import os
import re

import pandas as pd


def _mtime(path):
    return datetime.datetime.fromtimestamp(os.path.getmtime(path)).strftime("%Y-%m-%d") if os.path.exists(path) else "not found"


def _first_line_date(log, path):
    """Date written by the download rule (`date -Iseconds` is the first log line), else the file mtime."""
    if os.path.exists(log):
        with open(log) as fh:
            first = fh.readline().strip()
        if re.match(r"\d{4}-\d{2}-\d{2}T", first):
            return first[:10]
    return _mtime(path)


def _pkg_version(session_files, pkg):
    for f in session_files:
        if f and os.path.exists(f):
            m = re.search(rf"\b{re.escape(pkg)}_([0-9][0-9.]*)", open(f, encoding="utf-8").read())
            if m:
                return m.group(1)
    for pin in glob.glob("envs/*.linux-64.pin.txt"):
        m = re.search(rf"[/-]{re.escape(pkg.lower())}-([0-9][0-9.]*)-", open(pin, encoding="utf-8").read())
        if m:
            return m.group(1) + " (from the conda pin)"
    return "not recorded"


def de_snapshots(cfg, session_files):
    """Annotation resources of a DE project (run from the project folder)."""
    e = cfg.get("enrichment", {})
    org = e.get("organism_kegg", "mmu")
    cache = e.get("string_cache", "cache/").rstrip("/")
    sp, ver = e.get("string_species", 10090), e.get("string_version", "12.0")
    links = f"{cache}/{sp}.protein.links.v{ver}.txt.gz"
    rows = [
        ("KEGG gene-pathway tables", f"downloaded {_first_line_date('logs/kegg_annotation.log', f'{cache}/kegg/{org}_link_pathway.tsv')}",
         f"`{cache}/kegg/{org}_*_pathway.tsv` (KEGG REST, live release of that date)"),
        (e.get("orgdb", "OrgDb"), f"version {_pkg_version(session_files, e.get('orgdb', ''))}", "GO terms, ID mapping, aliases (conda pin)"),
        ("STRING", f"v{ver}, taxon {sp}, score >= {e.get('string_score', 700)}",
         f"flat files cached {_mtime(links)}; enrichment and network image requested live ({_mtime('results/enrichment_STRING_full.csv')})"),
    ]
    return pd.DataFrame(rows, columns=["resource", "version / date", "notes"])


def meta_snapshots(cfg, session_files):
    o = cfg.get("orthologs", {})
    dates = sorted({_mtime(f) for f in glob.glob("cache/compara/*/*.tsv.gz")})
    orgdbs = sorted({d["orgdb"] for d in cfg.get("datasets", {}).values() if d.get("orgdb")})
    rows = [("Ensembl Compara", f"release {o.get('release', '?')}", f"{o.get('url', '')}; downloaded {', '.join(dates) or 'not found'}")]
    rows += [(db, f"version {_pkg_version(session_files, db)}", "symbol/alias to Ensembl ID mapping (conda pin)") for db in orgdbs]
    return pd.DataFrame(rows, columns=["resource", "version / date", "notes"])
