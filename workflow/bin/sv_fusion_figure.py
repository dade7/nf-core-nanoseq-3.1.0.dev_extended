#!/usr/bin/env python3
"""Fusion-protein figure (ProteinPaint-style) for gene-fusion-like SV events. Pure Python, writes SVG.

For every event with two different breakpoint genes the figure shows the 5' partner (top) and the 3' partner (bottom)
as protein bars with UniProt domains, a black line under/over the part of each protein that is retained in the fusion,
a dashed line joining the two retained parts, the breakpoint position (exon/intron number and amino-acid number)
and the reading-frame call (in frame / frameshift).

Inputs
  --rows      *.top_events.*.rows.json from sv_merge_table.py (events + refGene annotation columns)
  --refgene   UCSC refGene as BED12 (bgzip or plain), names GENE|NM_x (refgene_to_bed12.py)
  --domains   optional BED (bigBedToBed of UCSC unipDomain.bb, BED12+: chrom start end name ... strand ... blocks)
  --windows   optional JSON from sv_support_bam.py: which side of each breakpoint the reads cover (L/R)
Orientation of each partner: the orientation with the highest support = split-read votes of the alignments at both breakpoints
(--windows) + supporting reads of the callers that state it (table column junction_strands_support); without such evidence
BND ALT bracket notation > svtype
(DEL: bp1 left/bp2 right, DUP: reverse) > assumed head-to-tail (bp1 gene = 5', bp2 gene = 3'; marked in the figure).
All numbers are derived from the transcript model of the refGene entry; they describe the genomic breakpoint, not
the (unknown) exact fusion transcript. Research use only, no clinical interpretation.
"""
import argparse
import gzip
import hashlib
import json
import os
import re
import sys
from xml.sax.saxutils import escape

PALETTE = ["#e6194b", "#3cb44b", "#4363d8", "#f58231", "#911eb4", "#46a3a3", "#c9a227", "#9a6324", "#800000",
           "#808000", "#000075", "#f032e6", "#008080", "#6a8caf"]


def opener(p):
    return gzip.open(p, "rt") if p.endswith(".gz") else open(p)


def load_refgene(path):
    tx = {}
    with opener(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 12:
                continue
            parts = [x for x in re.split(r"[|\s]+", f[3]) if x]
            gene, nm = parts[0], (parts[1] if len(parts) > 1 else parts[0])
            sizes = [int(x) for x in f[10].strip(",").split(",")]
            starts = [int(x) for x in f[11].strip(",").split(",")]
            s0 = int(f[1])
            ex = [(s0 + st, s0 + st + sz) for st, sz in zip(starts, sizes)]
            tx[nm] = {"chrom": f[0], "start": s0, "end": int(f[2]), "strand": f[5], "gene": gene, "nm": nm,
                      "cds0": int(f[6]), "cds1": int(f[7]), "exons": ex}
    return tx


def cds_exons(t):
    out = []
    for s, e in t["exons"]:
        s2, e2 = max(s, t["cds0"]), min(e, t["cds1"])
        if e2 > s2:
            out.append((s2, e2))
    return out


def cds_total(t):
    return sum(e - s for s, e in cds_exons(t))


def cds_left(t, x):
    """coding bases at genomic positions (0-based) < x"""
    return sum(max(0, min(e, x) - s) for s, e in cds_exons(t))


def pick_transcript(tx, by_gene, gene, nm):
    if nm and nm in tx:
        return tx[nm]
    c = by_gene.get(gene, [])
    return max(c, key=cds_total) if c else None


def feature_at(t, p):
    """exon / intron / UTR label (1-based position p), numbered in transcript direction"""
    ex = t["exons"] if t["strand"] == "+" else t["exons"][::-1]
    n = len(ex)
    for i, (s, e) in enumerate(ex):
        if s < p <= e:
            return "exon %d" % (i + 1)
    for i in range(len(t["exons"]) - 1):
        a, b = t["exons"][i][1], t["exons"][i + 1][0]
        if a < p <= b:
            k = (i + 1) if t["strand"] == "+" else (n - 1 - i)
            return "intron %d" % k
    return "outside transcript"


def tx_exons(t):
    """[(k, start, end)] exons numbered 1..n in transcript direction"""
    ex = t["exons"] if t["strand"] == "+" else t["exons"][::-1]
    return [(i + 1, s, e) for i, (s, e) in enumerate(ex)]


def snap(t, p, side):
    """Breakpoint used for the protein figure and the frame call.
    * inside an exon: kept exactly (the exon is cut, as in the real fusion); label 'exon k'.
    * in an intron: the fusion is drawn at the exon junction next to the breakpoint on the RETAINED side:
      side L (genomic left part kept) -> the exon before the intron, boundary = its END;
      side R (genomic right part kept) -> the exon after the intron, boundary = its START.
      In transcript terms: the 5' partner keeps up to the last exon before the breakpoint, the 3' partner starts with the
      first exon after it (e.g. BCR intron 1 -> exon 1 joined to ABL1 intron 1 -> exon 2 = e1a2).
    Returns (genomic boundary used for counting, label of the exon, note or '')."""
    n = len(t["exons"])
    for i, (s, e) in enumerate(t["exons"]):
        if s < p <= e:
            return p, "exon %d" % ((i + 1) if t["strand"] == "+" else (n - i)), ""
    for i in range(n - 1):
        e1, s2 = t["exons"][i][1], t["exons"][i + 1][0]
        if e1 < p <= s2:
            j = i + 1 if side == "R" else i
            k = (j + 1) if t["strand"] == "+" else (n - j)
            kin = (i + 1) if t["strand"] == "+" else (n - 1 - i)
            sj, ej = t["exons"][j]
            return (ej if side == "L" else sj), "exon %d" % k, "%s: breakpoint in intron %d, exon %d used (exon junction)" % (t["gene"], kin, k)
    return p, feature_at(t, p), ""


def exon_aa(t):
    """[(k, aa_start, aa_end)] coding part of every exon on the amino-acid axis (transcript direction)"""
    out, pos = [], 0
    for k, s, e in tx_exons(t):
        c = max(0, min(e, t["cds1"]) - max(s, t["cds0"]))
        if c:
            out.append((k, pos / 3.0, (pos + c) / 3.0))
        pos += c
    return out


def domains_for(t, dom_by_chrom):
    """UniProt domains mapped to the amino-acid axis of transcript t -> list of (name, aa_start, aa_end)"""
    cds = cds_exons(t)
    tot = sum(e - s for s, e in cds)
    res = {}
    for d in dom_by_chrom.get(t["chrom"], []):
        if d["end"] <= t["cds0"] or d["start"] >= t["cds1"]:
            continue
        if d["strand"] in "+-" and d["strand"] != t["strand"]:
            continue
        offs = []
        for bs, be in d["blocks"]:
            for s, e in cds:
                a, b = max(s, bs), min(e, be)
                if b > a:
                    left_a, left_b = cds_left(t, a), cds_left(t, b)
                    offs += [left_a, left_b] if t["strand"] == "+" else [tot - left_b, tot - left_a]
        if offs:
            lo, hi = min(offs) // 3 + 1, max(offs) // 3
            if hi >= lo:
                res[(d["name"], lo, hi)] = 1
    return sorted(res, key=lambda x: (x[1], x[2]))


def load_domains(path):
    by = {}
    if not path or not os.path.exists(path) or os.path.basename(path).startswith("NO_"):
        return by
    with opener(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 4:
                continue
            s, e = int(f[1]), int(f[2])
            blocks = [(s, e)]
            if len(f) >= 12 and f[10].strip(",") and f[11].strip(","):
                try:
                    sz = [int(x) for x in f[10].strip(",").split(",")]
                    st = [int(x) for x in f[11].strip(",").split(",")]
                    blocks = [(s + a, s + a + b) for a, b in zip(st, sz)]
                except ValueError:
                    pass
            by.setdefault(f[0], []).append({"start": s, "end": e, "name": f[3], "strand": f[5] if len(f) > 5 else ".",
                                            "blocks": blocks})
    return by


def sides_from_alt(alt):
    m = re.search(r"([\[\]])[^\[\]:]+:\d+([\[\]])", alt or "")
    if not m:
        return None
    first_is_base = bool(re.match(r"^[ACGTNacgtn]", alt))
    return ("L" if first_is_base else "R", "R" if "[" in alt else "L")


LABELS = ("++", "+-", "-+", "--")


def side_pair(lab):
    return ("L" if lab[0] == "+" else "R", "L" if lab[1] == "+" else "R")


def orientation_evidence(r, view):
    """-> {label: (reads, calls)}; label = two characters, '+' = sequence left of the breakpoint retained (row frame).
    reads = alignments voting for both sides (minimum of the two breakpoint votes), calls = supporting reads of the callers."""
    calls = {}
    for kv in str(r.get("junction_strands_support") or "").split(","):
        lab, _, n = kv.partition(":")
        if lab in LABELS and n.replace(".", "", 1).isdigit():
            calls[lab] = float(n)
    votes = (view or {}).get("votes") or []
    ev = {}
    for lab in LABELS:
        rd = 0.0
        if len(votes) == 2:
            s1, s2 = side_pair(lab)
            rd = float(min(votes[0].get(s1, 0), votes[1].get(s2, 0)))
        if rd or calls.get(lab):
            ev[lab] = (rd, calls.get(lab, 0.0))
    return ev


def decide_orientation(ev):
    """-> (label, source text, note) from the evidence, or None. Highest total (reads + calls) wins, a tie goes to the callers."""
    if not ev:
        return None
    ranked = sorted(ev.items(), key=lambda kv: (-(kv[1][0] + kv[1][1]), -kv[1][1]))
    lab, (rd, cl) = ranked[0]
    src = "reads+calls" if rd and cl else ("reads" if rd else "calls")
    note = ""
    if len(ranked) > 1:
        lab2, (rd2, cl2) = ranked[1]
        src += " (conflict)"
        note = "conflicting orientation: shown %s = %g reads + %g caller reads; other %s = %g reads + %g caller reads (low support: check the split reads in IGV)" % (
            lab, rd, cl, lab2, rd2, cl2)
    return lab, src, note


def colour(name):
    return PALETTE[int(hashlib.md5(name.encode()).hexdigest(), 16) % len(PALETTE)]


def figure(ev, t1, t2, sides, src, doms1, doms2, ev_note=""):
    s1, s2 = sides
    def retains_start(t, sd):
        return (sd == "L" and t["strand"] == "+") or (sd == "R" and t["strand"] == "-")
    head1, head2 = retains_start(t1, s1), retains_start(t2, s2)
    notes = []
    if head1 and not head2:
        five, three = (t1, ev["pos"], s1, doms1), (t2, ev["pos2"], s2, doms2)
    elif head2 and not head1:
        five, three = (t2, ev["pos2"], s2, doms2), (t1, ev["pos"], s1, doms1)
    else:
        five, three = (t1, ev["pos"], s1, doms1), (t2, ev["pos2"], s2, doms2)
        notes.append("retained parts are both 5' or both 3' ends: no productive sense fusion in this orientation")
    (t5, p5, sd5, d5), (t3, p3, sd3, d3) = five, three
    tot5, tot3 = cds_total(t5), cds_total(t3)
    b5, f5, i5 = snap(t5, p5, sd5)
    b3, f3, i3 = snap(t3, p3, sd3)
    infos = [x for x in (i5, i3) if x]
    l5, l3 = cds_left(t5, b5), cds_left(t3, b3)
    n5 = l5 if sd5 == "L" else tot5 - l5                  # coding bases of the 5' partner that are kept
    n3 = (tot3 - l3) if sd3 == "L" else l3                # coding bases of the 3' partner lying before the junction
    aa5, aa3 = n5 // 3, n3 // 3
    if notes:
        frame = "orientation not productive"
    elif n5 == 0:
        frame = "breakpoint upstream of the start codon of the 5' partner (no coding part kept)"
    elif n3 >= tot3:
        frame = "breakpoint downstream of the stop codon of the 3' partner (no coding part kept)"
    elif n5 % 3 == n3 % 3:
        frame = "in frame (reading frame kept)"
    else:
        frame = "out of frame (frameshift)"
    if src == "assumed":
        notes.append("orientation not determined from reads/ALT: assumed head-to-tail (first breakpoint = 5' partner)")
    if ev_note:
        notes.append(ev_note)

    W, left, right = 780, 70, 90
    pw = W - left - right
    len5, len3 = max(tot5 // 3, 1), max(tot3 // 3, 1)
    sc = pw / float(max(len5, len3))
    bh = 24
    y5, y3 = 100, 215
    names = []
    for _, _, _, dm in (five, three):
        for nme, a, b in dm:
            if nme not in names:
                names.append(nme)
    leg_rows = (len(names) + 3) // 4
    H = 316 + leg_rows * 18 + 20 * (len(notes) + len(infos))
    s = ['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 %d %d" width="%d" height="%d" font-family="Arial, Helvetica, sans-serif">' % (W, H, W, H)]
    s.append('<rect width="100%" height="100%" fill="white"/>')
    s.append('<text x="10" y="22" font-size="16" font-weight="bold">%s::%s</text>' % (escape(t5["gene"]), escape(t3["gene"])))
    s.append('<text x="10" y="42" font-size="12" fill="#333">5\' %s (%s) &#8594; 3\' %s (%s) &#8211; %s:%s &#8594; %s:%s</text>' % (
        escape(t5["gene"]), escape(t5["nm"]), escape(t3["gene"]), escape(t3["nm"]),
        escape(ev["chrom"]), format(ev["pos"], ","), escape(ev["chr2"]), format(ev["pos2"], ",")))
    col = "#0a7d2c" if frame.startswith("in frame") else ("#b00020" if frame.startswith("out") else "#7a5a00")
    s.append('<text x="10" y="62" font-size="13" font-weight="bold" fill="%s">%s</text>' % (col, escape(frame)))

    def bar(t, y, ln, dm, above=True):
        w = ln * sc
        s.append('<rect x="%.1f" y="%d" width="%.1f" height="%d" fill="white" stroke="#333"/>' % (left, y, w, bh))
        for nme, a, b in dm:
            s.append('<rect x="%.1f" y="%d" width="%.1f" height="%d" fill="%s" fill-opacity="0.75"><title>%s (aa %d-%d)</title></rect>' % (
                left + (a - 1) * sc, y + 1, max((b - a + 1) * sc, 1.5), bh - 2, colour(nme), escape(nme), a, b))
        ea = exon_aa(t)
        for i, (k, a0, a1) in enumerate(ea):
            if i:
                xx = left + a0 * sc
                s.append('<line x1="%.1f" y1="%d" x2="%.1f" y2="%d" stroke="#222" stroke-width="0.8" stroke-dasharray="3,2"/>' % (xx, y, xx, y + bh))
            if (a1 - a0) * sc >= 11:
                s.append('<text x="%.1f" y="%d" font-size="8" fill="#555" text-anchor="middle"><title>exon %d, aa %d-%d</title>%d</text>' % (left + (a0 + a1) / 2.0 * sc, (y - 3) if above else (y + bh + 10), k, int(a0) + 1, int(a1), k))
        s.append('<text x="%.1f" y="%d" font-size="13" dominant-baseline="middle">%s</text>' % (left + w + 8, y + bh / 2, escape(t["gene"])))
        s.append('<text x="%.1f" y="%d" font-size="10" fill="#666" dominant-baseline="middle">%d aa</text>' % (left + w + 8, y + bh / 2 + 14, ln))

    bar(t5, y5, len5, d5)
    bar(t3, y3, len3, d3, above=False)
    # retained parts
    x5 = left + aa5 * sc
    x3 = left + aa3 * sc
    ya = y5 + bh + 10
    yb = y3 - 10
    s.append('<line x1="%.1f" y1="%d" x2="%.1f" y2="%d" stroke="black" stroke-width="4"/>' % (left, ya, x5, ya))
    s.append('<line x1="%.1f" y1="%d" x2="%.1f" y2="%d" stroke="black" stroke-width="4"/>' % (x3, yb, left + len3 * sc, yb))
    s.append('<line x1="%.1f" y1="%d" x2="%.1f" y2="%d" stroke="black" stroke-width="1" stroke-dasharray="4,3"/>' % (x5, ya, x3, yb))
    if x3 >= x5:      # connector runs down to the right: 5' label left of it, 3' label right of it
        s.append('<text x="%.1f" y="%d" font-size="12" text-anchor="end">%s, %d AA</text>' % (x5 - 6, ya + 18, escape(f5), aa5))
        s.append('<text x="%.1f" y="%d" font-size="12" text-anchor="start">%s, %d AA</text>' % (x3 + 6, yb - 8, escape(f3), aa3))
    else:
        s.append('<text x="%.1f" y="%d" font-size="12" text-anchor="start">%s, %d AA</text>' % (x5 + 6, ya + 18, escape(f5), aa5))
        s.append('<text x="%.1f" y="%d" font-size="12" text-anchor="end">%s, %d AA</text>' % (x3 - 6, yb - 8, escape(f3), aa3))
    # legend
    ly = y3 + bh + 40
    for i, nme in enumerate(names):
        x = 10 + (i % 4) * 190
        y = ly + (i // 4) * 18
        s.append('<rect x="%d" y="%d" width="11" height="11" fill="%s" fill-opacity="0.75"/><text x="%d" y="%d" font-size="11">%s</text>' % (x, y, colour(nme), x + 16, y + 10, escape(nme[:26])))
    ny = ly + leg_rows * 18 + 14
    if not names:
        s.append('<text x="10" y="%d" font-size="11" fill="#666">no protein domains shown (no domain file given or none in the retained region)</text>' % ly)
        ny = ly + 20
    for n in infos:
        s.append('<text x="10" y="%d" font-size="11" fill="#444">&#8505; %s</text>' % (ny, escape(n)))
        ny += 16
    for n in notes:
        s.append('<text x="10" y="%d" font-size="11" fill="#b36b00">&#9888; %s</text>' % (ny, escape(n)))
        ny += 16
    s.append('<text x="10" y="%d" font-size="10" fill="#888">Derived from the genomic breakpoint and the refGene transcript model (not from a fusion transcript).</text>' % (H - 22))
    s.append('<text x="10" y="%d" font-size="10" fill="#888">Dashed lines = exon junctions, numbers = exons; domains: UniProt (UCSC unipDomain). Research use only.</text>' % (H - 8))
    s.append('</svg>')
    return "\n".join(s), {"five": t5["gene"], "three": t3["gene"], "frame": frame, "aa5": aa5, "aa3": aa3, "f5": f5, "f3": f3, "orientation": src}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--rows", nargs="+", required=True)
    ap.add_argument("--refgene", required=True)
    ap.add_argument("--domains", default=None)
    ap.add_argument("--windows", default=None)
    ap.add_argument("--out-json", required=True, help="{event_id: svg} for the HTML report")
    ap.add_argument("--outdir", default="fusion_figures")
    ap.add_argument("--summary", default=None, help="TSV with one line per figure (frame call etc.)")
    a = ap.parse_args()

    tx = load_refgene(a.refgene)
    by_gene = {}
    for t in tx.values():
        by_gene.setdefault(t["gene"], []).append(t)
    dom = load_domains(a.domains)
    views = json.load(open(a.windows)) if a.windows and os.path.exists(a.windows) else {}
    os.makedirs(a.outdir, exist_ok=True)

    seen, out, summ = set(), {}, []
    for path in a.rows:
        d = json.load(open(path))
        h = d["headers"]
        for row in d["rows"]:
            r = dict(zip(h, row))
            eid = r["event_id"]
            if eid in seen:
                continue
            seen.add(eid)
            g1, g2 = r.get("bp1_gene") or "", r.get("bp2_gene") or ""
            if not g1 or not g2 or g1 == g2:
                continue
            t1 = pick_transcript(tx, by_gene, g1, r.get("bp1_transcript"))
            t2 = pick_transcript(tx, by_gene, g2, r.get("bp2_transcript"))
            if not t1 or not t2 or cds_total(t1) == 0 or cds_total(t2) == 0:
                continue
            ev = {"chrom": r["chrom"], "pos": int(r["pos"]), "chr2": r["chr2"], "pos2": int(r["pos2"])}
            decided = decide_orientation(orientation_evidence(r, views.get(eid)))
            ev_note = ""
            if decided:
                lab, src, ev_note = decided
                sides = side_pair(lab)
            elif sides_from_alt(r.get("bnd_orientation") or ""):
                sides, src = sides_from_alt(r["bnd_orientation"]), "ALT"
            elif (r.get("svtype") or "").upper() == "DEL":
                sides, src = ("L", "R"), "svtype"
            elif (r.get("svtype") or "").upper() == "DUP":
                sides, src = ("R", "L"), "svtype"
            else:
                sides, src = (("L" if t1["strand"] == "+" else "R"), ("R" if t2["strand"] == "+" else "L")), "assumed"
            svg, info = figure(ev, t1, t2, sides, src, domains_for(t1, dom), domains_for(t2, dom), ev_note)
            out[eid] = svg
            fn = os.path.join(a.outdir, "%s.%s-%s.fusion.svg" % (eid, info["five"], info["three"]))
            with open(fn, "w") as fh:
                fh.write('<?xml version="1.0" encoding="UTF-8"?>\n' + svg + "\n")
            summ.append([eid, info["five"], info["three"], info["f5"], info["aa5"], info["f3"], info["aa3"], info["frame"], info["orientation"], ev_note])
    json.dump(out, open(a.out_json, "w"))
    if a.summary:
        with open(a.summary, "w") as fh:
            fh.write("event_id\tgene_5prime\tgene_3prime\tbreakpoint_5prime\taa_5prime\tbreakpoint_3prime\taa_3prime\treading_frame\torientation_source\torientation_note\n")
            for x in summ:
                fh.write("\t".join(map(str, x)) + "\n")
    sys.stderr.write("fusion figures: %d\n" % len(out))


if __name__ == "__main__":
    main()
