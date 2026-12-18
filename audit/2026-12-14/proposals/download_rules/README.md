# Download rules with provenance (AUD-22)

**Superseded (2026-12-18):** a revised version was applied to the five Snakefiles; do not apply these patches.

Patches (unified diff, `patch -p1` from the repository root; checked with `patch --dry-run` against the
working tree of 2026-12-16, not applied):

| Patch | Project | What |
|---|---|---|
| `GSE178812.patch` | GSE178812 | rules `download` (xlsx count table + series matrix -> `data/`) and `download_provenance`; `prepare` takes the files as input; `config.yaml` gets `downloads.series_matrix_url` |
| `GSE236404.patch` | GSE236404 | same for the normalized table and the sample sheet (URLs already in `input:`) |
| `GSE267844.patch` | GSE267844 | same for the FPKM xlsx |
| `GSE216146.patch` | GSE216146 | rule `download` for matrix/genes/cells (-> `$DATA/GSE216146`) and the series matrix (-> `data/`), `download_provenance`; `config.yaml` gets `downloads.suppl_base_url`; the series matrix moves from output of `prepare` to input (one-word change in `scripts/de/01_prepare_scrna.R`: `snakemake@output$series` -> `snakemake@input$series`) |
| `GSE325554.patch` | GSE325554 | rule `download_raw` (`directory($DATA/GSE325554/GSE325554_RAW)` from `input.raw_url`: tar -> `.part` -> sha256 sidecar -> extract -> remove tar) and `download_provenance` (sha256 of all 72 extracted files); `prepare` takes the folder as input; adds `import os` |

Common design:

* `download`: `curl -fsS --retry 5 --retry-all-errors --retry-delay 30 -m <t>` to `<file>.part`, `test -s`, `mv`;
  log in `logs/download.log`. Outputs are the existing files, so Snakemake does **not** run it while they exist.
* `download_provenance`: a `run:` block (hashlib, no extra env) writes `data/<accession>_download.tsv` with
  columns `file, url, sha256, size, date`. `date` is the mtime of the file (download time for files fetched by
  the rule; for the files already present it is the best available proxy, e.g. Mar 2026 for the Space Ranger
  files). Heavy files are referenced as `$DATA/<dir>/<name>` (no absolute path); only the small `.tsv` is versioned
  (`data/` is tracked; `.rds` ignored; the tsv is a text table).
* The `.tsv` is added to `rule all` and to the `report` inputs (so it is built and the report can show it); it
  is deliberately **not** an input of `prepare`, so creating it never invalidates scientific outputs.
* The prepare scripts are not changed (they keep their `file.exists()` fallback download), except the one-word
  change for GSE216146. Scientific behaviour is unchanged: same files, same code.
* Rules are inserted after `rule all` (first rule stays the default target).
* Not verified by running Snakemake (forbidden during the run): do a dry run after applying (below).

Checked facts: every URL answers 200 and the `Content-Length` of the GEO files matches the local size
(GSE216146 matrix 127461348, genes 746074, cells 2324969; series matrices 1857 / 2579 bytes; GSE325554 tar
388474880 bytes).

## How to adopt without a rerun

Preconditions: the pipeline run in progress has finished (the patch touches the Snakefiles that the run reads).

1. Apply: `cd ~/github/bulk-rna-seq && for p in <scratch>/downloads/*.patch; do patch -p1 < $p; done`.
2. Dry-run **with the mtime trigger only**, from each project folder, in the `genomic-variants` env:
   `snakemake -n --use-conda --rerun-triggers mtime`. Expected: only `download_provenance` (and `report`, whose
   inputs gained the tsv; plus `all`) are scheduled. `download` must not appear: its outputs exist and it has no
   inputs. `prepare` must not appear: its new inputs (the raw files) are older than its outputs; for GSE325554 the
   input is the directory `GSE325554_RAW`, whose mtime (2026-11-19) is older than `data/dds_raw.rds`.
3. Run the same command without `-n`. Only the checksums are computed (GSE216146: 127 MB; GSE325554: 72 files,
   ~390 MB) and the report is rebuilt.
4. Do **not** use plain `snakemake` (default triggers): the changed `params`/input set would schedule `prepare` and
   everything downstream (same issue as AUD-17). Do **not** use `--touch` on the download rules: it would give
   the raw files a new mtime, which would make `prepare` newer-input-than-output and rerun it.
   If a rerun of the two download rules is ever scheduled by mistake, stop and `touch` only the output files
   in the order raw files first, `data/<acc>_download.tsv` last (the tsv is the only file that may carry a new
   mtime).
5. If after step 2 `prepare` is scheduled for GSE216146: its output `data/GSE216146_series_matrix.txt.gz` moved to
   `download`; the mtime trigger does not care, but a plain dry-run would (metadata names the other rule). Stay
   with `--rerun-triggers mtime`, or use `snakemake --cleanup-metadata data/GSE216146_series_matrix.txt.gz`
   (removes metadata only, mtime unchanged) before the first run.
6. Commit the five `data/<accession>_download.tsv` files with the patches (they are small text files).

To record a checksum for a file that is not on disk (e.g. the GSE325554 tar, the h5ad of GSE216146): not done
here; the tar row appears in the tsv only after `download_raw` has run once on a clean `$DATA`.

## Decisions for the orchestrator

1. GSE325554 tar checksum: members only (default) or one 388 MB re-download to verify the local files against
   GEO and record the archive hash?
2. Replace the prepare scripts' own `download.file()` fallbacks by an error ("run the download rule")? Left as is
   to keep behaviour unchanged.
3. `date` = file mtime, not a true download time, for the existing files. Accept, or write "unknown (before
   <date of this commit>)" for those rows.
