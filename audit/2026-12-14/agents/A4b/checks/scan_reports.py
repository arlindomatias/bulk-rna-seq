"""Extract headings, figure order, captions, alt text, pixel size and byte size from the reports."""
import base64
import html
import re
import struct
import sys

ROOT = ""
PROJ = ["raw_reads_processing", "bulk_rna_seq_tximport"] + [
    f"analysis_from_geo_data/{g}" for g in ["GSE178812", "GSE236404", "GSE267844", "GSE325554", "GSE216146"]
] + ["meta_analysis"]

tok = re.compile(
    r'<h([234])(?: id="[^"]*")?>(.*?)</h\1>|<figure><img src="data:([^;]+);base64,([^"]*)" alt="([^"]*)"([^>]*)>(.*?)</figure>|Figure not found: <code>(.*?)</code>',
    re.S)

for p in PROJ:
    doc = open(ROOT + p + "/reports/report.html", encoding="utf-8").read()
    total_img = 0
    rows = []
    for m in tok.finditer(doc):
        if m.group(1):
            rows.append("  " * (int(m.group(1)) - 2) + "# " + html.unescape(re.sub("<[^>]+>", "", m.group(2))))
        elif m.group(3):
            raw = base64.b64decode(m.group(4))
            total_img += len(m.group(4))
            w, h = struct.unpack(">II", raw[16:24]) if raw[:8] == b"\x89PNG\r\n\x1a\n" else (0, 0)
            cap = html.unescape(re.sub("<[^>]+>", "", m.group(7))).strip()
            st = re.search(r'width:([^"]+)', m.group(6))
            rows.append(f"    [{m.group(5)}] {w}x{h} {len(raw)/1e6:.2f}MB width={st.group(1) if st else '-'} :: {cap or 'NO CAPTION'}")
        else:
            rows.append("    !! FIGURE NOT FOUND " + m.group(8))
    print(f"\n======== {p}: {len(doc)/1e6:.1f} MB, images {total_img/1e6:.1f} MB base64 ({100*total_img/len(doc):.0f}%)")
    print("\n".join(rows))
