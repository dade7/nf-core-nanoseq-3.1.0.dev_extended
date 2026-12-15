#!/usr/bin/env python3
"""
Cut the read sequence around the junction of two-breakpoint SVs (translocations / fusions, but also DEL, DUP, INV)
out of the supporting-read BAM, ready for a per-event consensus (spoa) for primer design.

For every event and every read that has an aligned block at each breakpoint (+- --tol bp), all reads are brought into
the same orientation (breakpoint-1 side first; if that side is on the minus strand the whole read is reverse
complemented), and three pieces are written:
    left   the --flank bases before the junction (ending where the first block ends)
    mid    bases between the two blocks (inserted sequence at the junction), written only if present
    right  the --flank bases after the junction (starting where the second block starts)
If the blocks overlap on the read (micro-homology) the overlap is counted in the left piece only.

Output (in --outdir): <event>.left.fa, <event>.mid.fa, <event>.right.fa and <event>.meta.tsv (key<TAB>value).
"""
import argparse
import json
import os
import statistics
import sys
from collections import OrderedDict, defaultdict

import pysam

COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def rc(seq):
    return seq.translate(COMP)[::-1]


def blocks_of(al, min_gap=30):
    cig = al.cigartuples or []
    qlen = sum(n for op, n in cig if op in (0, 1, 4, 5, 7, 8))
    ref, q, cur, out = al.reference_start, 0, None, []
    for op, n in cig:
        if op in (0, 7, 8):
            if cur is None:
                cur = [ref, ref, q, q]
            cur[1] += n
            cur[3] += n
            ref += n
            q += n
        elif op in (2, 3):
            if n >= min_gap and cur is not None:
                out.append(cur)
                cur = None
            elif cur is not None:
                cur[1] += n
            ref += n
        elif op == 1:
            if cur is not None:
                cur[3] += n
            q += n
        elif op in (4, 5):
            q += n
    if cur is not None:
        out.append(cur)
    res = []
    for rs, re_, qs, qe in out:
        if al.is_reverse:
            qs, qe = qlen - qe, qlen - qs
        res.append(dict(chrom=al.reference_name, rs=rs, re=re_, qs=qs, qe=qe, strand="-" if al.is_reverse else "+"))
    return res, qlen


def full_sequence(als):
    """Read sequence in the original orientation from an alignment that is not hard clipped."""
    for al in als:
        if al.query_sequence and (al.cigartuples is None or not any(op == 5 for op, n in al.cigartuples)):
            return rc(al.query_sequence) if al.is_reverse else al.query_sequence
    return None


def dist_to_bp(block, pos):
    return min(abs(block["rs"] - pos), abs(block["re"] - pos))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--bam", required=True)
    ap.add_argument("--rows", nargs="+", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--classes", default="TRA,DEL,DUP,INV", help="event classes to process")
    ap.add_argument("--flank", type=int, default=250)
    ap.add_argument("--tol", type=int, default=500)
    ap.add_argument("--min-reads", type=int, default=3)
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    classes = set(x.strip().upper() for x in a.classes.split(",") if x.strip())

    events = OrderedDict()
    for path in a.rows:
        d = json.load(open(path))
        for r in d["rows"]:
            e = dict(zip(d["headers"], r))
            events.setdefault(e["event_id"], e)
    bam = pysam.AlignmentFile(a.bam, "rb")
    manifest = []
    for eid, ev in events.items():
        c1, p1, c2, p2 = ev["chrom"], int(ev["pos"]), ev["chr2"], int(ev["pos2"])
        cls = "TRA" if (ev["svtype"] in ("BND", "TRA") or c1 != c2) else ev["svtype"]
        if cls not in classes or (c1, p1) == (c2, p2):
            continue
        # alignments of the reads near both breakpoints
        reads = defaultdict(dict)
        for c, p in ((c1, p1), (c2, p2)):
            if c not in bam.references:
                continue
            for al in bam.fetch(c, max(0, p - a.tol - 1), p + a.tol):
                if not (al.is_unmapped or al.is_secondary):
                    reads[al.query_name][(al.reference_name, al.reference_start, al.flag & 2048)] = al
        left, mid, right, meta = [], [], [], []
        for name, als in reads.items():
            seq = full_sequence(list(als.values()))
            if seq is None:
                continue
            blocks = []
            for al in als.values():
                blocks.extend(blocks_of(al)[0])
            ca = [b for b in blocks if b["chrom"] == c1 and dist_to_bp(b, p1) <= a.tol]
            cb = [b for b in blocks if b["chrom"] == c2 and dist_to_bp(b, p2) <= a.tol]
            if not ca or not cb:
                continue
            A = min(ca, key=lambda b: dist_to_bp(b, p1))
            B = min(cb, key=lambda b: dist_to_bp(b, p2))
            if A is B:
                continue
            L = len(seq)
            qsA, qeA, qsB, qeB = A["qs"], A["qe"], B["qs"], B["qe"]
            sA, sB = A["strand"], B["strand"]
            if qsA > qsB:                      # B first: reverse complement so that breakpoint 1 comes first
                seq = rc(seq)
                qsA, qeA, qsB, qeB = L - qeA, L - qsA, L - qeB, L - qsB
                sA, sB = ("+" if sA == "-" else "-"), ("+" if sB == "-" else "-")
            meta.append((name, seq, qsA, qeA, qsB, qeB, sA, sB))
        if len(meta) < a.min_reads:
            sys.stderr.write("%s: only %d spanning reads (< %d), skipped\n" % (eid, len(meta), a.min_reads))
            continue
        # canonical sense: the breakpoint-1 block on the + strand of its chromosome in the majority of reads
        minus = sum(1 for m in meta if m[6] == "-") > len(meta) / 2.0
        homs, inss = [], []
        for name, seq, qsA, qeA, qsB, qeB, sA, sB in meta:
            L = len(seq)
            if minus:                          # reverse complement: now the breakpoint-2 block is first
                seq = rc(seq)
                first_end, second_start = L - qsB, L - qeA
            else:
                first_end, second_start = qeA, qsB
            homs.append(max(0, first_end - second_start))
            ins = max(0, second_start - first_end)
            inss.append(ins)
            left.append(seq[max(0, first_end - a.flank):first_end])
            if ins:
                mid.append(seq[first_end:second_start])
            start_r = max(second_start, first_end)
            right.append(seq[start_r:start_r + a.flank])
        first_is = "bp2" if minus else "bp1"
        n = len(meta)

        def write(suffix, seqs):
            with open(os.path.join(a.outdir, "%s.%s.fa" % (eid, suffix)), "w") as fh:
                for i, s_ in enumerate(seqs):
                    if s_:
                        fh.write(">%s_%s_%d\n%s\n" % (eid, suffix, i, s_))
        write("left", left)
        write("mid", mid)
        write("right", right)
        with open(os.path.join(a.outdir, "%s.meta.tsv" % eid), "w") as fh:
            first = (c2, p2) if minus else (c1, p1)
            second = (c1, p1) if minus else (c2, p2)
            for k, v in (("event_id", eid), ("svtype", ev["svtype"]), ("class", cls), ("n_reads", n),
                         ("n_insert_reads", len(mid)), ("median_insert", statistics.median(inss)),
                         ("median_homology", statistics.median(homs)),
                         ("first_side", "%s %s:%d" % (first_is, first[0], first[1])),
                         ("second_side", "%s %s:%d" % ("bp1" if minus else "bp2", second[0], second[1])),
                         ("flank", a.flank)):
                fh.write("%s\t%s\n" % (k, v))
        manifest.append(eid)
        sys.stderr.write("%s: %d reads, median insert %s, median homology %s\n" % (eid, n, statistics.median(inss), statistics.median(homs)))
    with open(os.path.join(a.outdir, "events.txt"), "w") as fh:
        fh.write("\n".join(manifest) + ("\n" if manifest else ""))


if __name__ == "__main__":
    main()
