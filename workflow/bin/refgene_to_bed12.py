#!/usr/bin/env python3
"""UCSC refGene.txt(.gz) (genePred-ext) -> sorted, bgzipped + tabix indexed BED12 for igv.js.
Feature name = "<gene>|<transcript>" (no whitespace: igv.js may split BED lines on whitespace) so gene names and transcript IDs show in IGV.
Needs pysam only for bgzip/tabix (present in the igv-reports container)."""
import argparse, gzip

ap = argparse.ArgumentParser()
ap.add_argument("--refgene", required=True)
ap.add_argument("--out", required=True, help="output prefix; writes <out>.bed.gz and .tbi")
ap.add_argument("--prefixes", default="NM_,NR_", help="keep transcripts starting with these (empty = all)")
a = ap.parse_args()
pre = tuple(p for p in a.prefixes.split(",") if p)
rows = []
op = gzip.open if open(a.refgene, "rb").read(2) == b"\x1f\x8b" else open
with op(a.refgene, "rt") as fh:
    for line in fh:
        f = line.rstrip("\n").split("\t")
        if len(f) < 13 or (pre and not f[1].startswith(pre)) or "_" in f[2]:
            continue
        starts = [int(x) for x in f[9].strip(",").split(",")]
        ends = [int(x) for x in f[10].strip(",").split(",")]
        sizes = ",".join(str(e - s) for s, e in zip(starts, ends))
        rel = ",".join(str(s - int(f[4])) for s in starts)
        rows.append((f[2], int(f[4]), [f[2], f[4], f[5], "%s|%s" % (f[12], f[1]), "0", f[3], f[6], f[7], "0", str(len(starts)), sizes + ",", rel + ","]))
rows.sort(key=lambda r: (r[0], r[1]))
with open(a.out + ".bed", "w") as o:
    for _, _, r in rows:
        o.write("\t".join(r) + "\n")
import pysam
pysam.tabix_index(a.out + ".bed", preset="bed", force=True)
print("wrote %d transcripts" % len(rows))
