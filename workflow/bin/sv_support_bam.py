#!/usr/bin/env python3
"""
Small BAM with only the reads that support the reviewed SV events, to keep igv-reports HTML files small.

For every event listed in the *.top_events.*.rows.json files (union over all groups) and every breakpoint of
the event, alignments overlapping the breakpoint (+- tol) are kept when they show breakpoint evidence:
  * split read: SA tag with a supplementary alignment that starts/ends near the partner breakpoint (other end of the
    event; for translocations on the partner chromosome),
  * large deletion / insertion in the CIGAR (>= max(30, 0.5 * SVLEN)) within tol of the breakpoint (DEL, INS, DUP),
  * soft/hard clip >= --min-clip within tol of the breakpoint.
If more than --max-reads reads qualify at one breakpoint, a reproducible random subset is kept (downsampling).
Optionally --background N unrelated reads per breakpoint are added for context.
Base qualities and all tags except SA/HP/MD/NM are removed (nanopore MM/ML/mv tags are large).
NOTE: coverage in the report therefore shows the displayed reads only, not the real depth.
Heuristic: reads that support a call by other evidence may be missed; the full BAM remains the reference.
"""
import argparse
import json
import random
import sys

import pysam

KEEP_TAGS = {"SA", "HP", "MD", "NM"}


def ref_len(cigar):
    return sum(int(n) for n, op in cigar if op in "MDN=X")


def parse_cigar(s):
    out, num = [], ""
    for ch in s:
        if ch.isdigit():
            num += ch
        else:
            out.append((int(num), ch))
            num = ""
    return out


def supports(a, bp_chrom, bp_pos, partner, svtype, svlen, tol, min_clip):
    """partner = list of (chrom, pos) other breakpoint(s) of the event"""
    if a.is_unmapped or a.is_secondary or a.cigartuples is None:
        return False
    # split read pointing to the partner breakpoint
    if a.has_tag("SA") and partner:
        for ent in str(a.get_tag("SA")).strip(";").split(";"):
            f = ent.split(",")
            if len(f) < 4:
                continue
            c, p = f[0], int(f[1])
            e = p + ref_len(parse_cigar(f[3])) - 1
            for pc, pp in partner:
                if c == pc and (abs(p - pp) <= tol or abs(e - pp) <= tol):
                    return True
    # CIGAR evidence
    min_ev = max(30, int(0.5 * svlen)) if svlen else 30
    ref = a.reference_start
    for i, (op, ln) in enumerate(a.cigartuples):
        if op in (0, 7, 8):          # M = X
            ref += ln
        elif op in (2, 3):           # D N
            if op == 2 and svtype in ("DEL", "DUP", "INV") and ln >= min_ev and (abs(ref - bp_pos) <= tol or abs(ref + ln - bp_pos) <= tol):
                return True
            ref += ln
        elif op == 1:                # I
            if svtype in ("INS", "DUP") and ln >= min_ev and abs(ref - bp_pos) <= tol:
                return True
        elif op in (4, 5) and ln >= min_clip:   # S H
            if i == 0 and abs(a.reference_start - bp_pos) <= tol:
                return True
            if i == len(a.cigartuples) - 1 and abs(a.reference_end - bp_pos) <= tol:
                return True
    return False


def key(a):
    return (a.query_name, a.flag & 2048, a.reference_id, a.reference_start)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--bam", required=True)
    ap.add_argument("--rows", nargs="+", required=True, help="*.top_events.*.rows.json")
    ap.add_argument("--out", required=True)
    ap.add_argument("--tol", type=int, default=300)
    ap.add_argument("--min-clip", type=int, default=100)
    ap.add_argument("--max-reads", type=int, default=50, help="max supporting reads kept per breakpoint")
    ap.add_argument("--background", type=int, default=0, help="unrelated reads per breakpoint added for context")
    ap.add_argument("--seed", type=int, default=1)
    a = ap.parse_args()
    rnd = random.Random(a.seed)

    events = {}
    for path in a.rows:
        d = json.load(open(path))
        h = d["headers"]
        for r in d["rows"]:
            e = dict(zip(h, r))
            events[e["event_id"]] = e

    bam = pysam.AlignmentFile(a.bam, "rb")
    contigs = set(bam.references)
    keep = {}
    stats = []
    for eid, e in sorted(events.items()):
        c1, p1, c2, p2 = e["chrom"], int(e["pos"]), e["chr2"], int(e["pos2"])
        svtype, svlen = e["svtype"], int(e["svlen"] or 0)
        bps = [(c1, p1)]
        if (c2, p2) != (c1, p1) and svtype != "INS":
            bps.append((c2, p2))
        for i, (c, p) in enumerate(bps):
            if c not in contigs:
                continue
            partner = [b for j, b in enumerate(bps) if j != i]
            hits, others = [], []
            for al in bam.fetch(c, max(0, p - a.tol - 1), p + a.tol):
                if al.is_unmapped or al.is_secondary:
                    continue
                if supports(al, c, p, partner, svtype, svlen, a.tol, a.min_clip):
                    hits.append(al)
                else:
                    others.append(al)
            n_all = len(hits)
            if len(hits) > a.max_reads:
                hits = rnd.sample(hits, a.max_reads)
            bg = rnd.sample(others, min(a.background, len(others))) if a.background else []
            for al in hits + bg:
                keep[key(al)] = al
            stats.append("%s %s:%d supporting=%d kept=%d background=%d" % (eid, c, p, n_all, len(hits), len(bg)))

    tmp = a.out + ".unsorted.bam"
    with pysam.AlignmentFile(tmp, "wb", template=bam) as out:
        for al in keep.values():
            al.query_qualities = None
            al.set_tags([t for t in al.get_tags() if t[0] in KEEP_TAGS])
            out.write(al)
    pysam.sort("-o", a.out, tmp)
    pysam.index(a.out)
    import os
    os.remove(tmp)
    sys.stderr.write("\n".join(stats) + "\n%d reads written to %s\n" % (len(keep), a.out))


if __name__ == "__main__":
    main()
