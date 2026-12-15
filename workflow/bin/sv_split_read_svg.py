#!/usr/bin/env python3
"""
Split-read view: one SVG per reviewed event that shows, for the two breakpoints side by side,
  * the refGene models (exons/introns, gene|transcript) of both windows,
  * every spanning read as ONE row: its aligned blocks coloured by breakpoint window
    (blue = breakpoint 1, orange = breakpoint 2). A thin line joins the two parts only if the read has bases between
    them that align to neither window (inserted / unexplained sequence, >= --min-insert bp); if the blue and the orange
    part follow each other directly on the read, nothing is drawn between them.
igv.js cannot link the two alignments of a split read across panels, hence this extra view.

Input: the small supporting-read BAM written by sv_support_bam.py (primary and supplementary alignments), the
*.top_events.*.rows.json files and the refGene BED12 (bgzip + tabix).
Output: JSON {event_id: "<svg ...>"}; embedded into the HTML by sv_igv_postprocess.py.
"""
import argparse
import json
import sys
from collections import OrderedDict, defaultdict
from xml.sax.saxutils import escape

import pysam

COL_A, COL_B, COL_LINE = "#1f78b4", "#e6550d", "#555555"
W_TOTAL, PAD, GAP = 1400, 150, 110
MIN_GAP_DEL = 30


def blocks_of(al, min_gap=MIN_GAP_DEL):
    """Aligned blocks of one alignment: (chrom, ref_start, ref_end, q_start, q_end, strand) with query coordinates in
    the orientation of the original read; deletions >= min_gap split a block."""
    cig = al.cigartuples or []
    qlen = sum(n for op, n in cig if op in (0, 1, 4, 5, 7, 8))
    ref = al.reference_start
    q = 0
    out = []
    cur = None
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
    rev = al.is_reverse
    for rs, re_, qs, qe in out:
        if rev:
            qs, qe = qlen - qe, qlen - qs
        res.append((al.reference_name, rs, re_, qs, qe, "-" if rev else "+"))
    return res, qlen


def fmt(n):
    return "{:,}".format(int(n))


def genes_in(tbx, chrom, start, end, limit=4):
    out = []
    if tbx is None or chrom not in tbx.contigs:
        return out
    for line in tbx.fetch(chrom, max(0, start), end):
        f = line.split("\t")
        if len(f) < 12:
            continue
        s, e = int(f[1]), int(f[2])
        sizes = [int(x) for x in f[10].strip(",").split(",")]
        starts = [int(x) for x in f[11].strip(",").split(",")]
        out.append(dict(name=f[3], start=s, end=e, strand=f[5],
                        exons=[(s + a, s + a + b) for a, b in zip(starts, sizes)]))
    # one transcript per gene (the one overlapping the window centre first), at most `limit`
    centre = (start + end) // 2
    out.sort(key=lambda g: (not (g["start"] <= centre <= g["end"]), g["start"]))
    seen, res = set(), []
    for g in out:
        gene = g["name"].split("|")[0]
        if gene in seen:
            continue
        seen.add(gene)
        res.append(g)
        if len(res) >= limit:
            break
    return res


def make_svg(ev, bam, tbx, flank, max_reads, cuts=(), view=None, min_insert=5):
    c1, p1, c2, p2 = ev["chrom"], int(ev["pos"]), ev["chr2"], int(ev["pos2"])
    if view:
        wins = [tuple(w) for w in view["windows"]]
    else:
        wins = [(c1, p1 - flank, p1 + flank), (c2, p2 - flank, p2 + flank)]
    pw = (W_TOTAL - 2 * PAD - GAP) / 2.0
    px0 = [PAD, PAD + pw + GAP]
    scales = [pw / float(w[2] - w[1] + 1) for w in wins]

    def X(panel, pos):
        return px0[panel] + (min(max(pos, wins[panel][1]), wins[panel][2]) - wins[panel][1]) * scales[panel]

    # collect alignments per read from both windows
    reads = defaultdict(dict)
    qlens = {}
    for (c, s, e) in wins:
        if c not in bam.references:
            continue
        for al in bam.fetch(c, max(0, s), e):
            if al.is_unmapped or al.is_secondary:
                continue
            reads[al.query_name][(al.reference_name, al.reference_start, al.flag & 2048)] = al
    rows = []
    for name, als in reads.items():
        blocks = []
        for al in als.values():
            bl, ql = blocks_of(al)
            qlens[name] = max(qlens.get(name, 0), ql)
            blocks.extend(bl)
        shown = []  # (qs, qe, panel, chrom, rs, re, strand)
        for chrom, rs, re_, qs, qe, st in blocks:
            for pi, (c, s, e) in enumerate(wins):
                if chrom == c and re_ >= s and rs <= e:
                    shown.append((qs, qe, pi, chrom, rs, re_, st))
        if not shown:
            continue
        panels = set(b[2] for b in shown)
        shown.sort()
        rows.append((len(panels), name, shown))
    n_span = sum(1 for r in rows if r[0] == 2)
    rows.sort(key=lambda r: (-r[0], r[1]))
    n_all = len(rows)
    rows = rows[:max_reads]
    # left margin wide enough for the full read names (font size 7 ~ 4.2 px per character)
    pad = max(PAD, int(4.2 * max([len(r[1]) for r in rows] + [0])) + 16)
    pw = (W_TOTAL - 2 * pad - GAP) / 2.0
    px0[:] = [pad, pad + pw + GAP]
    scales[:] = [pw / float(w[2] - w[1] + 1) for w in wins]

    # layout
    gene_rows = [genes_in(tbx, c, s, e) for (c, s, e) in wins]
    n_g = max(1, max(len(g) for g in gene_rows))
    y_head = 44
    y_genes = y_head + 22
    gene_h = 16
    y_reads = y_genes + n_g * gene_h + 20
    row_h = 8
    height = y_reads + len(rows) * row_h + 40
    s = []
    s.append('<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 %d %d" width="100%%" font-family="Helvetica,Arial,sans-serif" font-size="11">'
             % (W_TOTAL, height))
    s.append('<rect width="100%" height="100%" fill="white"/>')
    s.append('<text x="8" y="16" font-size="13" font-weight="bold">%s  %s  %s:%s (blue)  →  %s:%s (orange)</text>'
             % (escape(ev["event_id"]), escape(str(ev["svtype"])), escape(c1), fmt(p1), escape(c2), fmt(p2)))
    s.append('<text x="8" y="32" fill="#444">%d spanning reads (aligned in both windows), %d reads in total; showing %d. '
             'Thin line = read bases between the blue and orange part that fit neither window (≥ %d bp); no line = the two parts '
             'follow each other directly. %s</text>'
             % (n_span, n_all, len(rows), min_insert,
                ("Windows show the retained side of each breakpoint." if view and any(view.get("sides", [])) else
                 "Window = breakpoint ±%s bp." % fmt(flank))))
    for pi, (c, st, en) in enumerate(wins):
        col = COL_A if pi == 0 else COL_B
        s.append('<rect x="%.1f" y="%d" width="%.1f" height="3" fill="%s"/>' % (px0[pi], y_head - 4, pw, col))
        s.append('<text x="%.1f" y="%d" fill="%s" font-weight="bold">%s:%s-%s</text>'
                 % (px0[pi], y_head + 10, col, escape(c), fmt(max(1, st)), fmt(en)))
        # genes
        for gi, g in enumerate(gene_rows[pi]):
            y = y_genes + gi * gene_h
            xa, xb = X(pi, g["start"]), X(pi, g["end"])
            s.append('<line x1="%.1f" y1="%d" x2="%.1f" y2="%d" stroke="#08306b" stroke-width="1"/>' % (xa, y + 6, xb, y + 6))
            for (es, ee) in g["exons"]:
                if ee < wins[pi][1] or es > wins[pi][2]:
                    continue
                xe1, xe2 = X(pi, es), X(pi, ee)
                s.append('<rect x="%.1f" y="%d" width="%.1f" height="10" fill="#08306b"/>' % (xe1, y + 1, max(1.0, xe2 - xe1)))
            lx = min(max(xa, px0[pi]), px0[pi] + pw - 120)
            s.append('<text x="%.1f" y="%d" fill="#08306b">%s</text>' % (lx, y - 1, escape(g["name"])))
        # Cas9 cut sites (optional BED): red triangles above the reads
        for (cc, cs, ce, cn) in cuts:
            if cc == c and ce >= st and cs <= en:
                cx = X(pi, (cs + ce) // 2)
                s.append('<polygon points="%.1f,%d %.1f,%d %.1f,%d" fill="#d62728"><title>%s</title></polygon>'
                         % (cx - 4, y_reads - 10, cx + 4, y_reads - 10, cx, y_reads - 3, escape(cn or "Cas9 cut")))
        # breakpoint line
        bp = (p1, p2)[pi]
        xb = X(pi, bp)
        s.append('<line x1="%.1f" y1="%d" x2="%.1f" y2="%d" stroke="%s" stroke-dasharray="4,3"/>'
                 % (xb, y_genes - 4, xb, height - 28, col))
    # gap marker
    gx = px0[0] + pw + GAP / 2.0
    s.append('<text x="%.1f" y="%d" text-anchor="middle" fill="#888" font-size="16">⋯</text>' % (gx, y_reads - 2))
    # reads
    for i, (npan, name, shown) in enumerate(rows):
        y = y_reads + i * row_h
        # connecting lines between consecutive blocks (in read order): between the two windows only if the read has
        # >= min_insert bases there that align to neither window; inside one window (deletion) always
        pts = []
        for (qs, qe, pi, chrom, rs, re_, st) in shown:
            xa, xb = X(pi, rs), X(pi, re_)
            enter, leave = (xa, xb) if st == "+" else (xb, xa)
            pts.append((enter, leave))
        for k in range(len(pts) - 1):
            same_panel = shown[k][2] == shown[k + 1][2]
            gap = shown[k + 1][0] - shown[k][1]
            if not same_panel and gap < min_insert:
                continue
            x_from, x_to = pts[k][1], pts[k + 1][0]
            s.append('<line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" stroke="%s" stroke-width="0.8"><title>%s</title></line>'
                     % (x_from, y + 2.5, x_to, y + 2.5, COL_LINE,
                        ("%d bp of the read fit neither window" % gap) if not same_panel else "deleted in the read"))
        for (qs, qe, pi, chrom, rs, re_, st) in shown:
            xa, xb = X(pi, rs), X(pi, re_)
            col = COL_A if pi == 0 else COL_B
            s.append('<rect x="%.1f" y="%d" width="%.1f" height="5" fill="%s"><title>%s %s:%s-%s (%s) read %s-%s of %s</title></rect>'
                     % (xa, y, max(1.5, xb - xa), col, escape(name), escape(chrom), fmt(rs), fmt(re_), st,
                        fmt(qs), fmt(qe), fmt(qlens.get(name, 0))))
        s.append('<text x="%d" y="%d" text-anchor="end" fill="#333" font-size="7">%s</text>'
                 % (pad - 6, y + 6, escape(name)))
    s.append('<text x="8" y="%d" fill="#666" font-size="10">Reads come from the supporting-read BAM (heuristic selection, downsampled) - not the full coverage.</text>'
             % (height - 8))
    s.append("</svg>")
    return "".join(s)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--bam", required=True)
    ap.add_argument("--rows", nargs="+", required=True)
    ap.add_argument("--refgene", default=None, help="refGene BED12, bgzip + tabix")
    ap.add_argument("--flank", type=int, default=1000)
    ap.add_argument("--max-reads", type=int, default=40)
    ap.add_argument("--cuts", default=None, help="optional BED with the Cas9 cut sites (shown as red triangles)")
    ap.add_argument("--windows", default=None, help="JSON written by sv_support_bam.py (cropped view windows)")
    ap.add_argument("--min-insert", type=int, default=5,
                    help="draw the thin line between the blue and orange part only if at least this many read bases lie between")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    views = json.load(open(a.windows)) if a.windows else {}

    events = OrderedDict()
    for path in a.rows:
        d = json.load(open(path))
        for r in d["rows"]:
            e = dict(zip(d["headers"], r))
            events.setdefault(e["event_id"], e)
    bam = pysam.AlignmentFile(a.bam, "rb")
    tbx = pysam.TabixFile(a.refgene) if a.refgene else None
    cuts = []
    if a.cuts:
        for line in open(a.cuts):
            f = line.rstrip("\n").split("\t")
            if len(f) >= 3 and not line.startswith(("#", "track", "browser")):
                cuts.append((f[0], int(f[1]), int(f[2]), f[3] if len(f) > 3 else "Cas9 cut"))
    out = OrderedDict()
    for eid, ev in events.items():
        if ev["svtype"] == "INS" and ev["chrom"] == ev["chr2"] and int(ev["pos"]) == int(ev["pos2"]):
            continue
        try:
            out[eid] = make_svg(ev, bam, tbx, a.flank, a.max_reads, cuts, views.get(eid), a.min_insert)
        except Exception as exc:  # never fail the report because of one picture
            sys.stderr.write("split-read view failed for %s: %s\n" % (eid, exc))
    json.dump(out, open(a.out, "w"))
    sys.stderr.write("split-read views for %d events\n" % len(out))


if __name__ == "__main__":
    main()
