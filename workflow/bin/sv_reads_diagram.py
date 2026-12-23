#!/usr/bin/env python3
"""
Supplementary-reads diagram (like IGV's "view as pairs / supplementary alignments", but one picture per junction):
for every reviewed two-breakpoint event, the reads that span both breakpoints are drawn aligned on the junction.

  * Each read is ONE bar along the read: the part that aligns at breakpoint 1 (blue) is always on the left, the part at
    breakpoint 2 (orange) on the right. Reads sequenced from the other strand are reverse-complemented for display
    ("flipped"). A grey block between the two parts = inserted bases (>= --min-insert), a small triangle = strand of the
    alignment in the display orientation, labels = refGene feature at the breakpoint (e.g. "BCR intron 1").
  * Reads are grouped by orientation of the junction (which side of each breakpoint is joined, the same two-character
    code as `junction_strands` of the table: '+' = sequence left of the breakpoint is part of the junction, '-' = right).
    At most --max-reads example reads are drawn per group (best MAPQ, longest alignment first); the consensus row shows
    the median extent of ALL reads of the group and the read count. The reciprocal orientation is always listed, with
    "n = 0 reads" if no read supports it, so that an orientation conflict is visible at a glance.
  * Above the reads of each group a schematic gene strip shows, for both breakpoints, the gene, strand and
    exon/intron at the breakpoint and the nearest exon that is part of the junction. Exons are NOT drawn to scale: the
    exon box sits at the far end, `//` = the exon is farther away than --far bp (the distance is written below the line),
    a breakpoint inside an exon is drawn as the cut exon.

Reads and counts come from the small supporting-read BAM (sv_support_bam.py: heuristic selection, downsampled), not
from the full coverage; the callers' own read support is shown in the group header (junction_strands_support).

Input: supporting-read BAM, *.top_events.*.rows.json, refGene BED12 (bgzip + tabix).
Output: JSON {event_id: "<svg ...>"}; embedded into the HTML by sv_igv_postprocess.py.
"""
import argparse
import json
import statistics
import sys
from collections import OrderedDict, defaultdict
from xml.sax.saxutils import escape

import pysam

from sv_split_read_svg import blocks_of

COL_A, COL_B, COL_GREY, COL_TXT = "#1f78b4", "#e6550d", "#9e9e9e", "#333333"
W, XL, XR, ANN_X = 960, 190, 700, 716


def fmt(n):
    return "{:,}".format(int(n))


def dist_txt(d):
    return ("%.1f kb" % (d / 1000.0)) if d >= 1000 else ("%d bp" % d)


def flip(lab):
    return "".join("-" if c == "+" else "+" for c in lab)


# ---------------------------------------------------------------------------------------------------- annotation
def tx_at(tbx, chrom, pos, prefer=""):
    """refGene transcript overlapping pos (prefer: NM_ id of the table row, else the longest)."""
    if tbx is None or chrom not in tbx.contigs:
        return None
    cands = []
    for line in tbx.fetch(chrom, max(0, pos - 1), pos):
        f = line.split("\t")
        if len(f) < 12:
            continue
        parts = [x for x in f[3].split("|") if x]
        sizes = [int(x) for x in f[10].strip(",").split(",")]
        starts = [int(x) for x in f[11].strip(",").split(",")]
        s0 = int(f[1])
        cands.append(dict(gene=parts[0], nm=parts[1] if len(parts) > 1 else parts[0], strand=f[5], start=s0, end=int(f[2]),
                          exons=sorted((s0 + a, s0 + a + b) for a, b in zip(starts, sizes))))
    if not cands:
        return None
    for c in cands:
        if prefer and c["nm"] == prefer:
            return c
    return max(cands, key=lambda c: c["end"] - c["start"])


def side_info(tx, pos, side):
    """What the junction keeps of the gene: exon at the breakpoint (cut exon), or the nearest exon on the retained side
    `side` ('L' = genomic left part kept, 'R' = right part kept) when the breakpoint is in an intron."""
    if not tx:
        return None
    ex, n, strand = tx["exons"], len(tx["exons"]), tx["strand"]

    def num(i):
        return i + 1 if strand == "+" else n - i

    for i, (s, e) in enumerate(ex):
        if s < pos <= e:
            return dict(kind="exon", k=num(i), dist=0, label="exon %d" % num(i))
    for i in range(n - 1):
        e1, s2 = ex[i][1], ex[i + 1][0]
        if e1 < pos <= s2:
            j = i if side == "L" else i + 1
            d = pos - e1 if side == "L" else s2 - pos
            kin = (i + 1) if strand == "+" else (n - 1 - i)
            return dict(kind="intron", k=num(j), dist=d, label="intron %d" % kin)
    if pos <= ex[0][0] and side == "R":
        return dict(kind="outside", k=num(0), dist=ex[0][0] - pos, label="outside transcript")
    if pos > ex[-1][1] and side == "L":
        return dict(kind="outside", k=num(n - 1), dist=pos - ex[-1][1], label="outside transcript")
    return dict(kind="none", k=0, dist=0, label="outside transcript")


# ---------------------------------------------------------------------------------------------------- reads
def block_dist(b, pos):
    if b["rs"] <= pos <= b["re"]:
        return 0
    return min(abs(b["rs"] - pos), abs(b["re"] - pos))


def block_side(b, pos):
    return "L" if abs(b["re"] - pos) <= abs(b["rs"] - pos) else "R"


def spanning_reads(bam, ev, tol):
    """-> list of dicts, one per read that has an aligned block at each breakpoint (+- tol), normalised so that the
    breakpoint-1 part comes first."""
    c1, p1, c2, p2 = ev["chrom"], int(ev["pos"]), ev["chr2"], int(ev["pos2"])
    als = defaultdict(dict)
    for c, p in ((c1, p1), (c2, p2)):
        if c not in bam.references:
            continue
        for al in bam.fetch(c, max(0, p - tol - 1), p + tol):
            if al.is_unmapped or al.is_secondary:
                continue
            als[al.query_name][(al.reference_name, al.reference_start, al.flag & 2048)] = al
    out = []
    for name, d in als.items():
        blocks, qlen = [], 0
        for al in d.values():
            bl, ql = blocks_of(al)
            qlen = max(qlen, ql)
            for (chrom, rs, re_, qs, qe, st) in bl:
                blocks.append(dict(chrom=chrom, rs=rs, re=re_, qs=qs, qe=qe, st=st, mapq=al.mapping_quality))
        best = None
        for a in blocks:
            if a["chrom"] != c1 or block_dist(a, p1) > tol:
                continue
            for b in blocks:
                if b is a or b["chrom"] != c2 or block_dist(b, p2) > tol:
                    continue
                sc = block_dist(a, p1) + block_dist(b, p2)
                if best is None or sc < best[0]:
                    best = (sc, a, b)
        if best is None:
            continue
        _, a, b = best
        label = ("+" if block_side(a, p1) == "L" else "-") + ("+" if block_side(b, p2) == "L" else "-")
        flipped = a["qs"] > b["qs"]
        sa, sb = a["st"], b["st"]
        if flipped:
            # reverse-complement for display: the breakpoint-1 part then comes first along the read
            a = dict(a, qs=qlen - a["qe"], qe=qlen - a["qs"])
            b = dict(b, qs=qlen - b["qe"], qe=qlen - b["qs"])
            sa = "+" if sa == "-" else "-"
            sb = "+" if sb == "-" else "-"
        out.append(dict(name=name, label=label, flipped=flipped, qlen=qlen,
                        len_a=a["qe"] - a["qs"], len_b=b["qe"] - b["qs"], gap=b["qs"] - a["qe"],
                        mapq_a=a["mapq"], mapq_b=b["mapq"], st_a=sa, st_b=sb, a=a, b=b))
    return out


# ---------------------------------------------------------------------------------------------------- drawing
def chevrons(x1, x2, y, right, step=34):
    out = []
    x = x1 + step / 2.0
    while x < x2 - 4:
        d = 3 if right else -3
        out.append('<path d="M%.1f %.1f l%d 3 l%d 3" fill="none" stroke="#555" stroke-width="0.8"/>' % (x - d / 2.0, y - 3, d, -d))
        x += step
    return "".join(out)


def strip(s, y, lab, ev, infos, txs, x0, far):
    """schematic gene strip (60 px high) for one orientation group"""
    ly = y + 36
    parts = ((XL, x0, COL_A, 0), (x0, XR, COL_B, 1))
    for (xa, xb, col, i) in parts:
        tx, info = txs[i], infos[i]
        cx = (xa + xb) / 2.0
        pos = int(ev["pos"] if i == 0 else ev["pos2"])
        if not tx:
            s.append('<line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" stroke="%s" stroke-dasharray="3,3"/>' % (xa, ly, xb, ly, COL_GREY))
            s.append('<text x="%.1f" y="%.1f" text-anchor="middle" fill="#777" font-size="10">no gene at %s:%s</text>'
                     % (cx, y + 14, escape(ev["chrom"] if i == 0 else ev["chr2"]), fmt(pos)))
            continue
        travel = (1 if lab[0] == "+" else -1) if i == 0 else (1 if lab[1] == "-" else -1)
        right = travel == (1 if tx["strand"] == "+" else -1)
        s.append('<text x="%.1f" y="%.1f" text-anchor="middle" fill="%s" font-weight="bold" font-size="11">%s (%s) %s'
                 '<title>%s</title></text>' % (cx, y + 14, col, escape(tx["gene"]), tx["strand"], escape(info["label"]), escape(tx["nm"])))
        if info["kind"] == "none":
            s.append('<line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" stroke="%s" stroke-dasharray="3,3"/>' % (xa, ly, xb, ly, COL_GREY))
            s.append('<text x="%.1f" y="%.1f" text-anchor="middle" fill="#777" font-size="10">no exon on the retained side</text>' % (cx, y + 52))
            continue
        w = 30
        if info["kind"] == "exon":
            w = 40
            bx = x0 - w if i == 0 else x0
            s.append('<line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" stroke="#555" stroke-width="1"/>' % (xa, ly, xb, ly))
            s.append(chevrons(xa, xb, ly, right))
            s.append('<rect x="%.1f" y="%.1f" width="%d" height="16" fill="%s"/>' % (bx, ly - 8, w, col))
            s.append('<text x="%.1f" y="%.1f" text-anchor="middle" fill="white" font-size="10" dominant-baseline="central">e%d</text>'
                     % (bx + w / 2.0, ly, info["k"]))
            continue
        # intron / outside transcript: exon box at the far end, `//` when far away
        bx = xa + 6 if i == 0 else xb - 6 - w
        inner = bx + w if i == 0 else bx
        is_far = info["dist"] > far
        lstart, lend = (inner + (16 if is_far else 0), xb) if i == 0 else (xa, inner - (16 if is_far else 0))
        s.append('<line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" stroke="#555" stroke-width="1"/>' % (lstart, ly, lend, ly))
        s.append(chevrons(lstart, lend, ly, right))
        s.append('<rect x="%.1f" y="%.1f" width="%d" height="16" fill="%s"/>' % (bx, ly - 8, w, col))
        s.append('<text x="%.1f" y="%.1f" text-anchor="middle" fill="white" font-size="10" dominant-baseline="central">e%d</text>'
                 % (bx + w / 2.0, ly, info["k"]))
        if is_far:
            sgn = 1 if i == 0 else -1
            for off in (5, 10):
                xx = inner + sgn * off
                s.append('<line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" stroke="#555" stroke-width="1"/>' % (xx - 2, ly + 7, xx + 2, ly - 7))
        s.append('<text x="%.1f" y="%.1f" text-anchor="middle" fill="#555" font-size="10">exon e%d is %s from the breakpoint%s</text>'
                 % ((lstart + lend) / 2.0, y + 56, info["k"], dist_txt(info["dist"]),
                    "" if info["kind"] == "intron" else " (outside transcript)"))


def make_svg(ev, bam, tbx, tol, max_reads, min_insert, max_span, far):
    c1, p1, c2, p2 = ev["chrom"], int(ev["pos"]), ev["chr2"], int(ev["pos2"])
    reads = spanning_reads(bam, ev, tol)
    groups = defaultdict(list)
    for r in reads:
        groups[r["label"]].append(r)
    order = sorted(groups, key=lambda l: -len(groups[l]))
    if order:
        rec = flip(order[0])
        if rec not in groups:
            order.append(rec)
    height_note = ""
    txs = [tx_at(tbx, c1, p1, ev.get("bp1_transcript", "")), tx_at(tbx, c2, p2, ev.get("bp2_transcript", ""))]
    callers = {}
    for kv in str(ev.get("junction_strands_support") or "").split(","):
        k, _, v = kv.partition(":")
        if k and v:
            callers[k] = v

    if not order:
        return ('<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 %d 40" width="100%%" font-family="Helvetica,Arial,sans-serif" font-size="12">'
                '<text x="8" y="24" fill="#555">No read in the supporting-read BAM has an aligned block at both breakpoints (+-%d bp): '
                'no supplementary-reads diagram.</text></svg>' % (W, tol))

    # shown reads per group, extents
    shown = {}
    for lab in order:
        rs = sorted(groups.get(lab, []), key=lambda r: (-min(r["mapq_a"], r["mapq_b"]), -(r["len_a"] + r["len_b"]), r["name"]))
        shown[lab] = rs[:max_reads]
    lmax = max([min(r["len_a"], max_span) for rs in shown.values() for r in rs] +
               [min(statistics.median([r["len_a"] for r in groups[l]]), max_span) for l in groups] + [500])
    rmax = max([min(r["len_b"] + max(r["gap"], 0), max_span) for rs in shown.values() for r in rs] +
               [min(statistics.median([r["len_b"] for r in groups[l]]), max_span) for l in groups] + [500])
    step = next((st for st in (500, 1000, 2000, 5000, 10000, 20000) if (lmax + rmax) / float(st) <= 10), 50000)
    lax = -(-int(lmax) // step) * step
    rax = -(-int(rmax) // step) * step
    scale = (XR - XL) / float(lax + rax)
    x0 = XL + lax * scale
    clipped = any(r["len_a"] > max_span or r["len_b"] > max_span for rs in shown.values() for r in rs)

    s = []
    body_y = 100
    y = body_y
    rows_svg = []
    for lab in order:
        grp = groups.get(lab, [])
        n = len(grp)
        sa = "L" if lab[0] == "+" else "R"
        sb = "L" if lab[1] == "+" else "R"
        infos = [side_info(txs[0], p1, sa), side_info(txs[1], p2, sb)]
        head = ("%s:%s (%s part kept)  +  %s:%s (%s part kept)"
                % (c1, fmt(p1), "left" if sa == "L" else "right", c2, fmt(p2), "left" if sb == "L" else "right"))
        extra = ("  ·  callers: %s read%s" % (callers[lab], "" if callers[lab] == "1" else "s")) if lab in callers else ""
        rows_svg.append('<text x="8" y="%d" font-weight="bold" font-size="12" fill="%s">junction %s: %s · n = %d read%s in the BAM%s</text>'
                        % (y + 12, COL_TXT, lab, escape(head), n, "" if n == 1 else "s", escape(extra)))
        y += 20
        if n:
            tmp = []
            strip(tmp, y, lab, ev, infos, txs, x0, far)
            rows_svg.extend(tmp)
            y += 64
            for r in shown[lab]:
                ya = y + 3
                xa0 = x0 - min(r["len_a"], max_span) * scale
                xa1 = x0
                gap = r["gap"]
                xb0 = x0 + max(gap, 0) * scale
                xb1 = xb0 + min(r["len_b"], max_span) * scale
                tip = "%s  %s:%s-%s (%s) + %s:%s-%s (%s)  read length %s%s" % (
                    r["name"], r["a"]["chrom"], fmt(r["a"]["rs"]), fmt(r["a"]["re"]), r["st_a"],
                    r["b"]["chrom"], fmt(r["b"]["rs"]), fmt(r["b"]["re"]), r["st_b"], fmt(r["qlen"]),
                    "  (reverse-complemented for display)" if r["flipped"] else "")
                rows_svg.append('<g><title>%s</title>' % escape(tip))
                rows_svg.append('<rect x="%.1f" y="%d" width="%.1f" height="12" fill="%s"/>' % (xa0, ya, max(1.5, xa1 - xa0), COL_A))
                if gap >= min_insert:
                    rows_svg.append('<rect x="%.1f" y="%d" width="%.1f" height="12" fill="%s"/>' % (x0, ya, max(2.0, gap * scale), COL_GREY))
                rows_svg.append('<rect x="%.1f" y="%d" width="%.1f" height="12" fill="%s"/>' % (xb0, ya, max(1.5, xb1 - xb0), COL_B))
                for (xs, xe, st) in ((xa0, xa1, r["st_a"]), (xb0, xb1, r["st_b"])):
                    if xe - xs < 14:
                        continue
                    if st == "+":
                        rows_svg.append('<polygon points="%.1f,%d %.1f,%d %.1f,%d" fill="white" fill-opacity="0.9"/>' % (xe - 9, ya + 2, xe - 3, ya + 6, xe - 9, ya + 10))
                    else:
                        rows_svg.append('<polygon points="%.1f,%d %.1f,%d %.1f,%d" fill="white" fill-opacity="0.9"/>' % (xs + 9, ya + 2, xs + 3, ya + 6, xs + 9, ya + 10))
                rows_svg.append('</g>')
                nm = r["name"] if len(r["name"]) <= 14 else r["name"][:12] + "…"
                rows_svg.append('<text x="%d" y="%d" text-anchor="end" fill="#333" font-size="10"><title>%s</title>%s</text>' % (XL - 8, ya + 10, escape(r["name"]), escape(nm)))
                note = "MAPQ %d/%d" % (r["mapq_a"], r["mapq_b"])
                if r["flipped"]:
                    note += " · flipped"
                if gap >= min_insert:
                    note += " · %d bp insert" % gap
                elif gap <= -2:
                    note += " · %d bp overlap" % -gap
                rows_svg.append('<text x="%d" y="%d" fill="#444" font-size="10">%s</text>' % (ANN_X, ya + 10, escape(note)))
                y += 18
            # consensus row: median extent of all reads of the group
            ma = statistics.median([r["len_a"] for r in grp])
            mb = statistics.median([r["len_b"] for r in grp])
            mg = statistics.median([max(r["gap"], 0) for r in grp])
            y += 4
            xa0 = x0 - min(ma, max_span) * scale
            xb0 = x0 + (mg * scale if mg >= min_insert else 0)
            xb1 = xb0 + min(mb, max_span) * scale
            la = ("%s %s" % (txs[0]["gene"], infos[0]["label"])) if txs[0] and infos[0] else c1
            lb = ("%s %s" % (txs[1]["gene"], infos[1]["label"])) if txs[1] and infos[1] else c2
            rows_svg.append('<text x="%d" y="%d" text-anchor="end" font-weight="bold" fill="#333" font-size="11">consensus</text>' % (XL - 8, y + 15))
            rows_svg.append('<rect x="%.1f" y="%d" width="%.1f" height="20" fill="%s"/>' % (xa0, y, max(2, x0 - xa0), COL_A))
            if mg >= min_insert:
                rows_svg.append('<rect x="%.1f" y="%d" width="%.1f" height="20" fill="%s"/>' % (x0, y, max(2.0, mg * scale), COL_GREY))
            rows_svg.append('<rect x="%.1f" y="%d" width="%.1f" height="20" fill="%s"/>' % (xb0, y, max(2, xb1 - xb0), COL_B))
            if x0 - xa0 > 70:
                rows_svg.append('<text x="%.1f" y="%d" text-anchor="middle" fill="white" font-size="11">%s</text>' % ((xa0 + x0) / 2.0, y + 14, escape(la)))
            if xb1 - xb0 > 70:
                rows_svg.append('<text x="%.1f" y="%d" text-anchor="middle" fill="white" font-size="11">%s</text>' % ((xb0 + xb1) / 2.0, y + 14, escape(lb)))
            more = n - len(shown[lab])
            rows_svg.append('<text x="%d" y="%d" fill="#444" font-size="10">n = %d read%s%s</text>'
                            % (ANN_X, y + 14, n, "" if n == 1 else "s", (" (%d not drawn)" % more) if more > 0 else ""))
            y += 36
        else:
            rows_svg.append('<rect x="%.1f" y="%d" width="%.1f" height="22" fill="white" stroke="#777" stroke-dasharray="4,3"/>' % (x0 - 90, y, 180))
            rows_svg.append('<text x="%.1f" y="%d" text-anchor="middle" fill="#555" font-size="11">no read supports this orientation</text>' % (x0, y + 15))
            rows_svg.append('<text x="%d" y="%d" fill="#444" font-size="10">n = 0 reads</text>' % (ANN_X, y + 15))
            y += 40
    height = y + 36
    # header + axis (drawn first in the output)
    s.append('<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 %d %d" width="100%%" font-family="Helvetica,Arial,sans-serif" font-size="11">' % (W, height))
    s.append('<rect width="100%" height="100%" fill="white"/>')
    s.append('<text x="8" y="16" font-size="13" font-weight="bold">%s  %s  %s:%s (blue)  →  %s:%s (orange)</text>'
             % (escape(ev["event_id"]), escape(str(ev["svtype"])), escape(c1), fmt(p1), escape(c2), fmt(p2)))
    s.append('<text x="8" y="32" fill="#444">%d spanning read%s in the supporting-read BAM (downsampled, not the real depth); at most %d example reads per orientation.</text>'
             % (len(reads), "" if len(reads) == 1 else "s", max_reads))
    s.append('<text x="8" y="46" fill="#444">Reads are aligned on the junction: breakpoint-1 part left, breakpoint-2 part right. '
             'Gene strip: schematic, exons not to scale, // = exon far away.</text>')
    ay = 78
    s.append('<line x1="%d" y1="%d" x2="%d" y2="%d" stroke="#555" stroke-width="0.8"/>' % (XL, ay, XR, ay))
    v = -lax
    while v <= rax:
        xt = x0 + v * scale
        s.append('<line x1="%.1f" y1="%d" x2="%.1f" y2="%d" stroke="#555" stroke-width="0.8"/>' % (xt, ay - 4, xt, ay + 4))
        s.append('<text x="%.1f" y="%d" text-anchor="middle" fill="#444" font-size="10"%s>%s</text>'
                 % (xt, ay - 8, ' font-weight="bold"' if v == 0 else "", ("0" if v == 0 else ("%+g kb" % (v / 1000.0)))))
        v += step
    s.append('<text x="%d" y="%d" fill="#555" font-size="10">read bases from the junction</text>' % (ANN_X, ay - 8))
    s.append('<line x1="%.1f" y1="%d" x2="%.1f" y2="%d" stroke="#888" stroke-dasharray="4,3"/>' % (x0, ay + 4, x0, height - 30))
    s.extend(rows_svg)
    foot = "Each bar = one read (hover for coordinates); triangle = alignment strand in the display orientation; flipped = reverse-complemented for display."
    if clipped:
        foot += " Parts longer than %s bp are cut at the edge." % fmt(max_span)
    s.append('<text x="8" y="%d" fill="#666" font-size="10">%s</text>' % (height - 10, escape(foot)))
    s.append("</svg>")
    return "".join(s)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--bam", required=True, help="supporting-read BAM from sv_support_bam.py (indexed)")
    ap.add_argument("--rows", nargs="+", required=True)
    ap.add_argument("--refgene", default=None, help="refGene BED12, bgzip + tabix")
    ap.add_argument("--tol", type=int, default=300, help="a read part counts for a breakpoint if it ends/starts within this distance")
    ap.add_argument("--max-reads", type=int, default=5, help="example reads drawn per orientation group")
    ap.add_argument("--min-insert", type=int, default=5)
    ap.add_argument("--max-span", type=int, default=10000, help="longest read part drawn on each side of the junction (bp)")
    ap.add_argument("--far", type=int, default=2000, help="exon farther than this from the breakpoint is drawn behind //")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    events = OrderedDict()
    for path in a.rows:
        d = json.load(open(path))
        for r in d["rows"]:
            e = dict(zip(d["headers"], r))
            events.setdefault(e["event_id"], e)
    bam = pysam.AlignmentFile(a.bam, "rb")
    tbx = pysam.TabixFile(a.refgene) if a.refgene else None
    out = OrderedDict()
    for eid, ev in events.items():
        if ev["svtype"] == "INS" and ev["chrom"] == ev["chr2"] and int(ev["pos"]) == int(ev["pos2"]):
            continue
        try:
            out[eid] = make_svg(ev, bam, tbx, a.tol, a.max_reads, a.min_insert, a.max_span, a.far)
        except Exception as exc:  # never fail the report because of one picture
            sys.stderr.write("reads diagram failed for %s: %s\n" % (eid, exc))
    json.dump(out, open(a.out, "w"))
    sys.stderr.write("supplementary-reads diagrams for %d events\n" % len(out))


if __name__ == "__main__":
    main()
