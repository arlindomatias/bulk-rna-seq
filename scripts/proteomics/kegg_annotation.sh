#!/usr/bin/env bash
# Download the KEGG gene-pathway tables of one organism once, and record their date and checksums.
# KEGG is a live resource: the tables are kept in cache/ and reused until they are deleted.
#
# Usage: scripts/proteomics/kegg_annotation.sh <organism> <cache folder> <release.tsv>
set -euo pipefail
org="$1"; cache="$2"; release="$3"
url="https://rest.kegg.jp"
mkdir -p "$cache"
get() {
  curl -fsS --retry 5 --retry-all-errors --retry-delay 30 -m 1800 -o "$2.part" "$url/$1"
  test -s "$2.part"
}
link="$cache/${org}_link_pathway.tsv"; names="$cache/${org}_list_pathway.tsv"
get "link/$org/pathway" "$link"
get "list/pathway/$org" "$names"
get "info/pathway" "$cache/info_pathway.txt"
mv "$link.part" "$link"; mv "$names.part" "$names"; mv "$cache/info_pathway.txt.part" "$cache/info_pathway.txt"
{
  printf 'file\tkegg_last_update\tdownloaded\tlines\tsha256\n'
  rel="$(sed -nE 's/.*Last update ([0-9/]+).*/\1/p' "$cache/info_pathway.txt" | head -1)"
  for f in "$link" "$names"; do
    printf '%s\t%s\t%s\t%s\t%s\n' "$(basename "$f")" "${rel:-not stated}" "$(date +%F)" \
      "$(wc -l < "$f")" "$(sha256sum "$f" | cut -d' ' -f1)"
  done
} > "$release"
