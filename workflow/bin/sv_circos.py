#!/usr/bin/env python3
"""Circos-style overview of all structural variants of one sample (pure Python, writes SVG + HTML).

Input : <id>.sv_table.tsv from sv_merge_table.py, the genome .fai
Output: <prefix>.sv_circos.svg and <prefix>.sv_circos.html

Layout (outside -> inside)
  chromosome ring with names | ring of breakpoint ticks (every event, both breakpoints, coloured by SV class)
  | links: translocations and same-chromosome events spanning >= --min-link-span bp (width ~ number of callers;
  gene-fusion-like events in blue with the gene names written at the outer ring)
Nothing here changes the table; it is only a graphical summary. Hover an element in the browser for details.
"""
import argparse
import csv
import gzip
import math
import re
import sys
from xml.sax.saxutils import escape

COL = {"DEL": "#c81e1e", "DUP": "#1e8c3c", "INS": "#7828aa", "INV": "#e68c00", "TRA": "#202020", "OTHER": "#5a5a5a"}
FUSION = "#0b5fff"
CHR_RE = re.compile(r"^(chr)?([0-9]+|X|Y)$")


def chr_key(c):
    m = CHR_RE.match(c)
    if not m:
        return (2, c)
    v = m.group(2)
    return (0, int(v)) if v.isdigit() else (1, ord(v))


def load_fai(path, keep=None):
    sizes = {}
    for line in open(path):
        f = line.split("\t")
        if len(f) >= 2:
            sizes[f[0]] = int(f[1])
    chroms = [c for c in sizes if CHR_RE.match(c)]
    if not chroms:
        chroms = sorted(sizes, key=sizes.get, reverse=True)[:24]
    if keep:
        chroms = [c for c in chroms if c in keep]
    return [(c, sizes[c]) for c in sorted(chroms, key=chr_key)]


BAND_COL = {"gneg": "#f4f4f4", "gpos25": "#cfcfcf", "gpos50": "#a6a6a6", "gpos75": "#7a7a7a", "gpos100": "#4a4a4a",
            "gvar": "#bcc4dc", "stalk": "#d9c3c3", "acen": "#c0392b"}


def load_cytoband(path):
    """UCSC cytoBand.txt(.gz): chrom, start, end, name, gieStain -> {chrom: [(start, end, name, stain)]}"""
    by = {}
    if not path:
        return by
    try:
        fh = gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) >= 5 and f[1].isdigit() and f[2].isdigit():
                by.setdefault(f[0], []).append((int(f[1]), int(f[2]), f[3], f[4]))
    except (OSError, EOFError):
        sys.stderr.write("circos: cytoband file %s could not be read, drawing plain chromosomes\n" % path)
    return by


def sv_class(r):
    t = (r.get("svtype") or "").upper()
    if t in ("BND", "TRA") or r.get("chrom") != r.get("chr2"):
        return "TRA"
    return t if t in COL else "OTHER"


def num(x, default=0):
    try:
        return int(float(x))
    except (TypeError, ValueError):
        return default


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--table", required=True)
    ap.add_argument("--fai", required=True)
    ap.add_argument("--sample", default="sample")
    ap.add_argument("--min-callers", type=int, default=1, help="only events supported by at least this many callers")
    ap.add_argument("--min-link-span", type=int, default=1000000,
                    help="same-chromosome events at least this long are drawn as links, shorter ones only as ticks")
    ap.add_argument("--max-links", type=int, default=400, help="draw at most this many links (best score first)")
    ap.add_argument("--cytoband", default=None, help="UCSC cytoBand.txt(.gz): draws Giemsa bands and marks centromeres (optional)")
    ap.add_argument("--prefix", required=True)
    a = ap.parse_args()

    with open(a.table) as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    rows = [r for r in rows if num(r.get("num_callers"), 1) >= a.min_callers]
    chroms = load_fai(a.fai)
    cyto = load_cytoband(a.cytoband)
    cidx = {c: i for i, (c, _) in enumerate(chroms)}
    gap_deg = 1.2
    total = float(sum(l for _, l in chroms))
    avail = 360.0 - gap_deg * len(chroms)
    start = {}
    ang = 0.0
    for c, l in chroms:
        start[c] = ang
        ang += l / total * avail + gap_deg

    def theta(c, pos):
        """angle in radians, 0 = 12 o'clock, clockwise"""
        l = dict(chroms)[c]
        deg = start[c] + min(max(pos, 0), l) / total * avail
        return math.radians(deg)

    W = 1000
    cx = cy = W / 2.0
    r_chr0, r_chr1 = 395.0, 410.0
    r_tick1, r_tick0 = 388.0, 370.0
    r_link = 360.0

    def xy(th, r):
        return cx + r * math.sin(th), cy - r * math.cos(th)

    def arc(r0, r1, t0, t1):
        x0, y0 = xy(t0, r1)
        x1, y1 = xy(t1, r1)
        x2, y2 = xy(t1, r0)
        x3, y3 = xy(t0, r0)
        large = 1 if (t1 - t0) > math.pi else 0
        return ("M%.1f,%.1f A%.1f,%.1f 0 %d 1 %.1f,%.1f L%.1f,%.1f A%.1f,%.1f 0 %d 0 %.1f,%.1f Z"
                % (x0, y0, r1, r1, large, x1, y1, x2, y2, r0, r0, large, x3, y3))

    s = []
    s.append('<svg xmlns="http://www.w3.org/2000/svg" viewBox="-340 -40 %d %d" width="%d" height="%d" font-family="Arial, Helvetica, sans-serif">' % (W + 470, W + 130, W + 470, W + 130))
    s.append('<rect x="-340" y="-40" width="%d" height="%d" fill="white"/>' % (W + 470, W + 130))
    s.append('<text x="%d" y="24" text-anchor="middle" font-size="18" font-weight="bold">%s - structural variants (%d events, callers &#8805; %d)</text>' % (W / 2, escape(a.sample), len(rows), a.min_callers))
    s.append('<g transform="translate(0,30)">')
    placed = []                                      # label boxes already used (chromosome names, then gene names)
    # chromosome ring
    for i, (c, l) in enumerate(chroms):
        t0 = math.radians(start[c])
        t1 = math.radians(start[c] + l / total * avail)
        bands = cyto.get(c)
        if bands:
            for bs, be, bn, st in bands:
                ba = math.radians(start[c] + min(bs, l) / total * avail)
                bb = math.radians(start[c] + min(be, l) / total * avail)
                if bb <= ba:
                    continue
                s.append('<path d="%s" fill="%s"><title>%s%s (%s)</title></path>' % (arc(r_chr0, r_chr1, ba, bb), BAND_COL.get(st, "#d0d0d0"), escape(c), escape(bn), "centromere" if st == "acen" else st))
            s.append('<path d="%s" fill="none" stroke="#444" stroke-width="0.7"/>' % arc(r_chr0, r_chr1, t0, t1))
            acen = [(bs, be) for bs, be, bn, st in bands if st == "acen"]
            if acen:
                ca = theta(c, (min(b[0] for b in acen) + max(b[1] for b in acen)) / 2.0)
                x0, y0 = xy(ca, r_chr1)
                x1, y1 = xy(ca, r_chr1 + 7)
                s.append('<line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" stroke="#c0392b" stroke-width="1.6"><title>%s centromere</title></line>' % (x0, y0, x1, y1, escape(c)))
        else:
            s.append('<path d="%s" fill="%s"><title>%s (%.1f Mb)</title></path>' % (arc(r_chr0, r_chr1, t0, t1), "#8a8a8a" if i % 2 == 0 else "#b8b8b8", escape(c), l / 1e6))
        tm = (t0 + t1) / 2
        x, y = xy(tm, r_chr1 + 17)
        placed.append((x - 7 * len(c.replace("chr", "")) / 2 - 3, y - 8, x + 7 * len(c.replace("chr", "")) / 2 + 3, y + 8))
        s.append('<text x="%.1f" y="%.1f" font-size="11" text-anchor="middle" dominant-baseline="middle">%s</text>' % (x, y + 0, escape(c.replace("chr", ""))))
        # 50 Mb ticks
        for p in range(0, l, 50_000_000):
            ta = theta(c, p)
            x0, y0 = xy(ta, r_chr0)
            x1, y1 = xy(ta, r_chr0 - 4)
            s.append('<line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" stroke="#666" stroke-width="0.6"/>' % (x0, y0, x1, y1))
    # ticks
    counts = {}
    for r in rows:
        cls = sv_class(r)
        counts[cls] = counts.get(cls, 0) + 1
        tip = "%s %s %s:%s -> %s:%s %s callers=%s" % (r.get("event_id", ""), cls, r["chrom"], r["pos"], r["chr2"], r["pos2"], ("%sbp" % r["svlen"]) if r.get("svlen") else "", r.get("num_callers", ""))
        bps = [(r["chrom"], num(r["pos"]))]
        if cls != "INS" and (r["chr2"], num(r["pos2"])) != bps[0]:
            bps.append((r["chr2"], num(r["pos2"])))
        for c, p in bps:
            if c not in cidx:
                continue
            ta = theta(c, p)
            x0, y0 = xy(ta, r_tick0)
            x1, y1 = xy(ta, r_tick1)
            s.append('<line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" stroke="%s" stroke-width="1.2" stroke-opacity="0.8"><title>%s</title></line>' % (x0, y0, x1, y1, COL[cls], escape(tip)))
    # links
    links = []
    for r in rows:
        cls = sv_class(r)
        if r["chrom"] not in cidx or r["chr2"] not in cidx:
            continue
        span = abs(num(r["pos2"]) - num(r["pos"])) if r["chrom"] == r["chr2"] else None
        if cls == "TRA" or (span is not None and span >= a.min_link_span):
            links.append(r)
    fus = lambda r: str(r.get("gene_fusion_like", "")).strip().lower() not in ("", "0", "no", "false", "none", "nan")
    links.sort(key=lambda r: (fus(r), num(r.get("score"), 0)), reverse=True)
    links = links[: a.max_links]
    labels = []
    for r in reversed(links):                       # draw best last (on top)
        cls = sv_class(r)
        t1, t2 = theta(r["chrom"], num(r["pos"])), theta(r["chr2"], num(r["pos2"]))
        d = abs(t1 - t2)
        d = min(d, 2 * math.pi - d)
        tm = math.atan2(math.sin(t1) + math.sin(t2), math.cos(t1) + math.cos(t2)) if d < math.pi - 1e-6 else t1 + math.pi / 2
        rc = r_link * max(0.0, 1.0 - d / math.pi) * 0.85
        x1, y1 = xy(t1, r_link)
        x2, y2 = xy(t2, r_link)
        xc, yc = xy(tm, rc)
        f = fus(r)
        colr = FUSION if f else COL[cls]
        w = 0.8 + 0.8 * max(0, num(r.get("num_callers"), 1) - 1) + (1.2 if f else 0)
        tip = "%s %s %s:%s -> %s:%s callers=%s score=%s%s" % (r.get("event_id", ""), cls, r["chrom"], r["pos"], r["chr2"], r["pos2"], r.get("num_callers", ""), r.get("score", ""), (" fusion-like %s::%s" % (r.get("bp1_gene", ""), r.get("bp2_gene", ""))) if f else "")
        s.append('<path d="M%.1f,%.1f Q%.1f,%.1f %.1f,%.1f" fill="none" stroke="%s" stroke-width="%.1f" stroke-opacity="%s"><title>%s</title></path>' % (x1, y1, xc, yc, x2, y2, colr, w, "0.9" if f else "0.45", escape(tip)))
        if f:
            labels.append((t1, r.get("bp1_gene", "")))
            labels.append((t2, r.get("bp2_gene", "")))
    # gene labels: nearest free spot, stepping outwards in rings when boxes would overlap; thin leader line to the chromosome ring
    uniq = []
    for t, g in sorted(labels, key=lambda x: x[0]):
        if g and not any(g == g2 and abs(t - t2) < 0.01 for t2, g2 in uniq):
            uniq.append((t, g))
    fs, step = 11, 15
    cands = sorted(((lv + 0.6 * abs(k), lv, k) for lv in range(0, 6) for k in range(-8, 9)), key=lambda c: c[0])
    for t, g in uniq:
        wpx, hpx = 6.6 * len(g) + 4, fs + 3
        pick = None
        for _, lv, k in cands:
            tt = t + k * 0.028
            rr = r_chr1 + 34 + lv * step
            x, y = xy(tt, rr)
            box = (x - wpx / 2, y - hpx / 2, x + wpx / 2, y + hpx / 2)
            if box[1] < -25 or box[3] > W + 60 or box[0] < -330 or box[2] > W + 120:
                continue
            if any(box[0] < q[2] and q[0] < box[2] and box[1] < q[3] and q[1] < box[3] for q in placed):
                continue
            pick = (x, y, box)
            break
        if pick is None:
            x, y = xy(t, r_chr1 + 34)
            pick = (x, y, (x - wpx / 2, y - hpx / 2, x + wpx / 2, y + hpx / 2))
        x, y, box = pick
        placed.append(box)
        xa, ya = xy(t, r_chr1 + (8 if cyto else 1))
        s.append('<line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" stroke="%s" stroke-width="0.6" stroke-opacity="0.6"/>' % (xa, ya, x, y, FUSION))
        s.append('<text x="%.1f" y="%.1f" font-size="%d" font-weight="bold" fill="%s" stroke="white" stroke-width="3" paint-order="stroke" text-anchor="middle" dominant-baseline="middle">%s</text>' % (x, y, fs, FUSION, escape(g)))
    # legend
    lx, ly = -330, 60
    s.append('<g font-size="12">')
    for i, cls in enumerate(["DEL", "DUP", "INS", "INV", "TRA"]):
        s.append('<rect x="%d" y="%d" width="12" height="12" fill="%s"/><text x="%d" y="%d">%s (%d)</text>' % (lx, ly + i * 18, COL[cls], lx + 18, ly + i * 18 + 11, cls, counts.get(cls, 0)))
    i = 5
    s.append('<rect x="%d" y="%d" width="12" height="12" fill="%s"/><text x="%d" y="%d">gene-fusion-like link</text>' % (lx, ly + i * 18, FUSION, lx + 18, ly + i * 18 + 11))
    if cyto:
        s.append('<rect x="%d" y="%d" width="12" height="12" fill="%s"/><text x="%d" y="%d">centromere (UCSC cytoBand)</text>' % (lx, ly + 9 * 18, BAND_COL["acen"], lx + 18, ly + 9 * 18 + 11))
    s.append('<text x="%d" y="%d" fill="#555">outer ticks: breakpoints of all events</text>' % (lx, ly + 6 * 18 + 11))
    s.append('<text x="%d" y="%d" fill="#555">links: TRA and same-chromosome events &#8805; %d Mb</text>' % (lx, ly + 7 * 18 + 11, a.min_link_span // 1000000))
    s.append('<text x="%d" y="%d" fill="#555">link width ~ number of callers (%d links drawn)</text>' % (lx, ly + 8 * 18 + 11, len(links)))
    s.append('</g></g></svg>')
    svg = "\n".join(s)
    open(a.prefix + ".sv_circos.svg", "w").write(svg)
    open(a.prefix + ".sv_circos.html", "w").write(
        "<!DOCTYPE html><html><head><meta charset='utf-8'><title>%s SV circos</title></head><body style='margin:0;text-align:center'>%s</body></html>" % (escape(a.sample), svg))
    sys.stderr.write("circos: %d events, %d links, chromosomes %d\n" % (len(rows), len(links), len(chroms)))


if __name__ == "__main__":
    main()
