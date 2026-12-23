#!/usr/bin/env python3
"""Make translocations / breakends of different callers comparable before the Jasmine merge.

Jasmine builds its merge graphs per (chromosome pair in the order of the record, type, strand label), e.g. chr3_chr5_TRA_-+.
Records in different graphs never merge, and the callers differ in all three respects:
  * orientation: sniffles2 / Severus write breakend ALTs, but Jasmine labels the same ALT differently (sniffles2 "]p]N" -> "--",
    Severus STRANDS=-+ -> "-+"; STRANDS wins when present); dysgu / DeBreak write a symbolic <TRA> without orientation -> label ""
  * direction: the same junction is reported from chr3 (chr3_chr5_TRA) by one caller and from chr5 (chr5_chr3_TRA) by another

This script (one pass over all caller VCFs of a sample, python3 standard library only):
  1. every record gets the junction written from the lower chromosome (contig order of the header; same chromosome: lower position).
     A record reported from the other end is swapped: CHROM/POS <-> partner, CHR2 / END / CHR2_POS adjusted, ALT rebuilt, REF = N.
  2. records with a breakend ALT get STRANDS in ONE scheme for every caller; two characters, one per breakpoint,
     "+" = the sequence retained LEFT of the breakpoint is part of the junction, "-" = the sequence RIGHT of it:
         N[p[ -> +-     ]p]N -> -+     N]p] -> ++     [p[N -> --       (same scheme as Severus' own STRANDS)
  3. records without orientation (dysgu, DeBreak): if oriented records of any caller lie within --tol bp at BOTH breakpoints, they get
     that orientation (STRANDS, and the matching breakend ALT, so that the report shows the orientation whichever caller's record
     represents the merged event). Neighbours that disagree (e.g. the two junctions of a reciprocal translocation) -> the record is
     left without orientation, never guessed.
INFO fields other than STRANDS / CHR2 / END / CHR2_POS and all sample columns are not touched; record IDs never change.
"""
import argparse
import os
import re
import sys

BND_RE = re.compile(r"[\[\]]([^\[\]:]+):(\d+)[\[\]]")
HDR = '##INFO=<ID=STRANDS,Number=1,Type=String,Description="Strand orientation of the breakpoints (+ = sequence left of the breakpoint retained)">'
LABELS = ("++", "+-", "-+", "--")


def alt_strands(alt):
    """junction type of a breakend ALT -> two-character label, None if it is not a breakend ALT"""
    if not BND_RE.search(alt):
        return None
    if alt.startswith("]"):
        return "-+"
    if alt.startswith("["):
        return "--"
    if alt.endswith("["):
        return "+-"
    if alt.endswith("]"):
        return "++"
    return None


def make_alt(label, base, chrom, pos):
    p = "%s:%d" % (chrom, pos)
    return {"+-": "%s[%s[", "-+": "]%s]%s", "++": "%s]%s]", "--": "[%s[%s"}[label] % ((base, p) if label in ("+-", "++") else (p, base))


def parse_info(s):
    d = {}
    for kv in s.split(";"):
        if kv:
            k, _, v = kv.partition("=")
            d[k] = v
    return d


def set_kv(info, key, value, add=False):
    """replace KEY=... (add it at the end only if add=True)"""
    if re.search(r"(^|;)%s=" % key, info):
        return re.sub(r"(^|;)%s=[^;]*" % key, lambda m: m.group(1) + "%s=%s" % (key, value), info, count=1)
    if not add:
        return info
    return "%s=%s" % (key, value) if info in ("", ".") else "%s;%s=%s" % (info, key, value)


def breakpoints(f, info):
    """(chrA, posA, chrB, posB) or None when the partner position is not available"""
    chrom, pos = f[0], int(f[1])
    m = BND_RE.search(f[4])
    if m:
        return chrom, pos, m.group(1), int(m.group(2))
    chr2 = info.get("CHR2")
    if not chr2:
        return None
    if "CHR2_POS" in info:
        return chrom, pos, chr2, int(info["CHR2_POS"])
    if "END" in info and (chr2 != chrom or int(info["END"]) != pos):
        return chrom, pos, chr2, int(info["END"])
    return None


def natkey(c):
    s = c[3:] if c.lower().startswith("chr") else c
    return (0, int(s), "") if s.isdigit() else (1, 0, s)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("vcfs", nargs="+")
    ap.add_argument("--out-dir", required=True, help="the modified VCFs are written here under the same file names")
    ap.add_argument("--tol", type=int, default=1000, help="neighbour distance at each breakpoint [1000, = Jasmine max_dist]")
    args = ap.parse_args()
    os.makedirs(args.out_dir, exist_ok=True)

    files = []
    for path in args.vcfs:
        lines = open(path).read().split("\n")
        if lines and lines[-1] == "":
            lines.pop()
        contigs = {}
        for l in lines:
            m = re.match(r"##contig=<ID=([^,>]+)", l)
            if m:
                contigs[m.group(1)] = len(contigs)
        files.append((path, lines, contigs))

    def rank(contigs, c):
        return (0, contigs[c], "") if c in contigs else (1,) + natkey(c)

    recs_all = []  # per file: list of dicts
    oriented = []  # (chrA, posA, chrB, posB, label) in canonical frame
    pending = []   # (file idx, rec) without orientation
    stats = {}
    for fi, (path, lines, contigs) in enumerate(files):
        st = stats.setdefault(path, dict(tra=0, alt=0, changed=0, swapped=0, fill=0, ambig=0, none=0, nopartner=0))
        recs = []
        for i, line in enumerate(lines):
            if line.startswith("#") or not line.strip():
                continue
            f = line.split("\t")
            if len(f) < 8:
                continue
            info = parse_info(f[7])
            if info.get("SVTYPE", "") not in ("TRA", "BND"):
                continue
            st["tra"] += 1
            bp = breakpoints(f, info)
            if bp is None:
                st["nopartner"] += 1
                continue
            a, pa, b, pb = bp
            lab = alt_strands(f[4])
            had_alt = lab is not None
            if lab is None and info.get("STRANDS") in LABELS:
                lab = info["STRANDS"]
            rec = dict(i=i, f=f, info=info, bp=bp, lab=lab, alt=had_alt, swap=False)
            if (rank(contigs, a), pa) > (rank(contigs, b), pb):  # reported from the "higher" end -> write it from the lower end
                rec["swap"] = True
                rec["bp"] = (b, pb, a, pa)
                rec["lab"] = lab[::-1] if lab else None
                st["swapped"] += 1
            recs.append(rec)
            if rec["lab"]:
                oriented.append(rec["bp"] + (rec["lab"],))
                if had_alt:
                    st["alt"] += 1
            else:
                pending.append((fi, rec))
        recs_all.append(recs)

    tol = args.tol
    for fi, rec in pending:
        st = stats[files[fi][0]]
        a, pa, b, pb = rec["bp"]
        labs = {l for (ca, pa2, cb, pb2, l) in oriented if ca == a and cb == b and abs(pa2 - pa) <= tol and abs(pb2 - pb) <= tol}
        if len(labs) == 1:
            rec["lab"] = labs.pop()
            rec["filled"] = True
            st["fill"] += 1
        elif labs:
            st["ambig"] += 1
        else:
            st["none"] += 1

    for fi, (path, lines, contigs) in enumerate(files):
        st = stats[path]
        for rec in recs_all[fi]:
            f, info = rec["f"], rec["info"]
            a, pa, b, pb = rec["bp"]
            lab = rec["lab"]
            changed = False
            if rec["swap"]:
                oa, opa = f[0], int(f[1])          # old CHROM / POS = new partner (b, pb)
                f[7] = set_kv(f[7], "CHR2", oa)
                if "CHR2_POS" in info:
                    f[7] = set_kv(f[7], "CHR2_POS", opa)
                if "END" in info:
                    try:
                        end = int(info["END"])
                        if end == pa:        # END was the partner position (= new POS)
                            f[7] = set_kv(f[7], "END", opa)
                        elif end == opa:     # END == POS convention
                            f[7] = set_kv(f[7], "END", pa)
                    except ValueError:
                        pass
                f[0], f[1], f[3] = a, str(pa), "N"
                changed = True
            if lab:
                if info.get("STRANDS") != lab:
                    f[7] = set_kv(f[7], "STRANDS", lab, add=True)
                    if rec["alt"]:
                        st["changed"] += 1
                    changed = True
                if rec["swap"] or rec.get("filled"):
                    base = f[3] if f[3] in ("A", "C", "G", "T", "N") else "N"
                    f[4] = make_alt(lab, base, b, pb)
                    changed = True
            if changed:
                lines[rec["i"]] = "\t".join(f)
        # contig order must stay valid after swapping
        if st["swapped"]:
            hdr = [l for l in lines if l.startswith("#")]
            body = [l for l in lines if not l.startswith("#") and l.strip()]
            body.sort(key=lambda l: (rank(contigs, l.split("\t", 2)[0]), int(l.split("\t", 2)[1])))
            lines[:] = hdr + body
        if not any(l.startswith("##INFO=<ID=STRANDS,") for l in lines):
            k = max([j for j, l in enumerate(lines) if l.startswith("##")] or [-1])
            lines.insert(k + 1, HDR)
        with open(os.path.join(args.out_dir, os.path.basename(path)), "w") as out:
            out.write("\n".join(lines) + "\n")
        sys.stderr.write(
            "%s: %d translocation/breakend records; %d with breakend ALT (STRANDS changed on %d); %d reported from the higher end and "
            "swapped; %d got an orientation from a neighbouring call; %d ambiguous (left unoriented); %d without oriented neighbour; "
            "%d without partner position\n"
            % (os.path.basename(path), st["tra"], st["alt"], st["changed"], st["swapped"], st["fill"], st["ambig"], st["none"],
               st["nopartner"]))


if __name__ == "__main__":
    main()
