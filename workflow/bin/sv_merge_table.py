#!/usr/bin/env python3
"""
Build the lab-friendly structural-variant table (TSV + filterable XLSX) and the
inputs for the igv-reports review report.

Inputs
  --caller NAME=VCF   one per caller (VCFs from sv_prepare_vcf.py, IDs "<caller>:<n>"),
                      the ORDER must be the same as the Jasmine file list
  --merged VCF        Jasmine output (optional; without it every caller record is one event)
  --annotsv TSV       AnnotSV output (optional)
  --refgene TXT[.gz]  UCSC refGene table (genePred-ext format)
  --targets BED       target regions (e.g. the mosdepth bed), optional

Only the Python standard library is used (a minimal XLSX writer is included),
so the script runs in any container that has python3.
"""
import argparse
import bisect
import gzip
import json
import math
import re
import sys
import zipfile
from collections import OrderedDict, defaultdict
from xml.sax.saxutils import escape

BND_RE = re.compile(r"[\[\]]([^\[\]:]+):(\d+)[\[\]]")


# ----------------------------------------------------------------------------
# generic helpers
# ----------------------------------------------------------------------------
def open_text(path):
    # decide on the gzip magic bytes, not on the file name (bcftools may write plain text to *.vcf.gz)
    with open(str(path), "rb") as fh:
        magic = fh.read(2)
    return gzip.open(str(path), "rt") if magic == b"\x1f\x8b" else open(str(path))


def to_num(x):
    if x is None:
        return None
    try:
        v = float(str(x).split(",")[0])
    except ValueError:
        return None
    return int(v) if v.is_integer() else v


def norm_chrom(c, known):
    if c in known:
        return c
    for cand in ("chr" + c, c[3:] if c.startswith("chr") else None, "chrM" if c in ("MT", "M") else None):
        if cand and cand in known:
            return cand
    return c


# ----------------------------------------------------------------------------
# VCF handling
# ----------------------------------------------------------------------------
def parse_vcf(path):
    """Yield dicts with normalised SV fields from a VCF."""
    recs = []
    with open_text(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 8:
                continue
            info = {}
            for kv in f[7].split(";"):
                if kv:
                    k, sep, v = kv.partition("=")
                    info[k] = v if sep else True
            fmt = {}
            if len(f) >= 10:
                fmt = dict(zip(f[8].split(":"), f[9].split(":")))
            alt = f[4]
            pos = int(f[1])
            svtype = str(info.get("SVTYPE", "BND" if BND_RE.search(alt) else "NA"))
            if svtype in ("TRA", "BND") or BND_RE.search(alt):
                m = BND_RE.search(alt)
                chr2 = m.group(1) if m else str(info.get("CHR2", f[0]))
                # dysgu TRA: partner position is in CHR2_POS (END is just POS+1)
                pos2 = int(m.group(2)) if m else (to_num(info.get("CHR2_POS")) or to_num(info.get("END", pos)) or pos)
                end = pos2 if chr2 == f[0] else pos
                svlen = None
            else:
                svlen = to_num(info.get("SVLEN"))
                svlen = abs(svlen) if svlen is not None else None
                end = to_num(info.get("END"))
                if end is None:
                    end = pos + (svlen or 0) if svtype != "INS" else pos
                chr2, pos2 = str(info.get("CHR2", f[0])), end
                if svlen is None and svtype != "INS":
                    svlen = abs(end - pos)
            recs.append(
                dict(
                    id=f[2], chrom=f[0], pos=pos, ref=f[3], alt=alt, qual=to_num(f[5]), filter=f[6],
                    info=info, fmt=fmt, svtype=svtype, end=end, svlen=svlen, chr2=chr2, pos2=pos2,
                )
            )
    return recs


def caller_metrics(rec):
    """Support reads, depth, VAF, genotype - tolerant to caller specific field names."""
    info, fmt = rec["info"], rec["fmt"]
    support = None
    for src, key in ((info, "SUPPORT"), (info, "RE"), (info, "SU"), (info, "SUPPREAD"), (fmt, "DV"), (fmt, "SU")):
        support = to_num(src.get(key)) if support is None else support
    depth = None
    dr, dv = to_num(fmt.get("DR")), to_num(fmt.get("DV"))
    if dr is not None and dv is not None:
        depth = dr + dv
    for key in ("DP", "COV"):
        if depth is None:
            depth = to_num(fmt.get(key))
    vaf = to_num(info.get("AF")) if info.get("AF") not in (None, True) else to_num(fmt.get("AF"))
    if vaf is None and support is not None and depth:
        vaf = round(min(1.0, support / depth), 3)
    elif isinstance(vaf, float):
        vaf = round(vaf, 3)
    gt = fmt.get("GT")
    return OrderedDict(
        GT=gt, support_reads=support, depth=depth, VAF=vaf, QUAL=rec["qual"],
        FILTER=None if rec["filter"] == "." else rec["filter"],
    )


# ----------------------------------------------------------------------------
# junction orientation (which sides of the two breakpoints are joined)
# ----------------------------------------------------------------------------
LABELS = ("++", "+-", "-+", "--")


def alt_strands(alt):
    """breakend ALT -> two characters, one per breakpoint: '+' = the sequence LEFT of the breakpoint is part of the junction,
    '-' = the sequence RIGHT of it (same scheme as Severus' STRANDS and bin/sv_tra_orient.py); None for a non-breakend ALT"""
    if not BND_RE.search(alt or ""):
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


def member_strands(rec, ev):
    """orientation label of one caller record, written in the frame of the event (first breakpoint = ev chrom/pos)"""
    lab = alt_strands(rec["alt"])
    if lab is None:
        st = rec["info"].get("STRANDS")
        lab = st if st in LABELS else None
    if lab is None:
        return None
    if rec["chrom"] == ev["chrom"] and rec["chr2"] == ev["chr2"]:
        if rec["chrom"] != rec["chr2"]:
            return lab
        same = abs(rec["pos"] - ev["pos"]) + abs(rec["pos2"] - ev["pos2"])
        swap = abs(rec["pos"] - ev["pos2"]) + abs(rec["pos2"] - ev["pos"])
        return lab if same <= swap else lab[::-1]
    if rec["chrom"] == ev["chr2"] and rec["chr2"] == ev["chrom"]:
        return lab[::-1]
    return None


def member_support(rec):
    """supporting reads of one caller record (1 when the caller does not report it)"""
    sup = caller_metrics(rec)["support_reads"]
    if sup is None:
        v = rec["info"].get("SUPP_READS")  # Severus: total first, then per haplotype
        sup = to_num(str(v).split(":")[0]) if isinstance(v, str) else None
    return sup if sup else 1


def strand_support(ev, members):
    """{orientation label (in the frame of the event): supporting reads summed over the callers that state it}"""
    out = {}
    for r in members.values():
        lab = member_strands(r, ev)
        if lab:
            out[lab] = out.get(lab, 0) + member_support(r)
    return out


def event_strands(ev, members):
    """-> (label or None, note). From the callers that state an orientation (breakend ALT / STRANDS); callers that disagree ->
    the orientation with the most supporting reads (a tie gives no label). The merged record is used only as a fallback,
    DEL / DUP by their type."""
    sup = strand_support(ev, members)
    if len(sup) == 1:
        return next(iter(sup)), ""
    if len(sup) > 1:
        ranked = sorted(sup.items(), key=lambda kv: -kv[1])
        txt = ", ".join("%s: %d reads" % kv for kv in ranked)
        if ranked[0][1] > ranked[1][1]:
            return ranked[0][0], "callers disagree on the orientation (%s); the better supported one is used" % txt
        return None, "callers disagree on the orientation with equal support (%s)" % txt
    st = ev["info"].get("STRANDS")
    if st in LABELS:
        return st, ""
    if ev["svtype"] == "DEL":
        return "+-", ""
    if ev["svtype"] == "DUP":
        return "-+", ""
    return None, ""


def swap_breakpoints(row):
    """Write an interchromosomal event from the other end: the 5' partner becomes breakpoint 1 (table, IGV panels and the fusion
    figure then show the same order). Orientation labels are reversed accordingly; the event itself is unchanged."""
    old_pos, old_pos2 = row["pos"], row["pos2"]
    pairs = [("chrom", "chr2"), ("pos", "pos2")] + [("bp1_" + x, "bp2_" + x) for x in
                                                     ("gene", "transcript", "feature", "strand", "other_genes", "target")]
    for k1, k2 in pairs:
        row[k1], row[k2] = row[k2], row[k1]
    if row["junction_strands"]:
        row["junction_strands"] = row["junction_strands"][::-1]
    if row["junction_strands_support"]:
        row["junction_strands_support"] = ",".join(
            sorted("%s:%s" % (kv.split(":")[0][::-1], kv.split(":")[1]) for kv in row["junction_strands_support"].split(",")))
    if row["end"] == old_pos2:
        row["end"] = row["pos2"]
    elif row["end"] == old_pos:
        row["end"] = row["pos"]
    if row["junction_strands"]:
        row["bnd_orientation"] = make_alt(row["junction_strands"], "N", row["chr2"], row["pos2"])


def fusion_sides(label, strand1, strand2):
    """-> (1, '') if the gene of breakpoint 1 is the 5' partner, (2, '') if it is the 3' partner of the gene of breakpoint 2,
    (0, note) when no sense fusion results (both retained parts are 5' ends or both 3' ends) or the orientation is unknown"""
    if label not in LABELS or strand1 not in ("+", "-") or strand2 not in ("+", "-"):
        return 0, ""
    head = lambda side, st: (side == "+" and st == "+") or (side == "-" and st == "-")  # retained part contains the gene start
    h1, h2 = head(label[0], strand1), head(label[1], strand2)
    if h1 and not h2:
        return 1, ""
    if h2 and not h1:
        return 2, ""
    return 0, "retained parts are both 5' ends" if h1 else "retained parts are both 3' ends"


# ----------------------------------------------------------------------------
# refGene annotation (UCSC refGene.txt, genePred-ext columns)
# ----------------------------------------------------------------------------
class RefGene:
    def __init__(self, path, prefixes=("NM_", "NR_")):
        self.by_chrom = defaultdict(list)
        with open_text(path) as fh:
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if len(f) < 13:
                    continue
                name, chrom, strand = f[1], f[2], f[3]
                if prefixes and not name.startswith(tuple(prefixes)):
                    continue
                if "_" in chrom or chrom.endswith("alt"):
                    continue
                starts = [int(x) for x in f[9].strip(",").split(",")]
                ends = [int(x) for x in f[10].strip(",").split(",")]
                self.by_chrom[chrom].append(
                    dict(tx=name, chrom=chrom, strand=strand, start=int(f[4]), end=int(f[5]),
                         cds_start=int(f[6]), cds_end=int(f[7]), starts=starts, ends=ends, gene=f[12])
                )
        for c in self.by_chrom:
            self.by_chrom[c].sort(key=lambda t: t["start"])
        self.starts = {c: [t["start"] for t in v] for c, v in self.by_chrom.items()}
        self.known = set(self.by_chrom)

    @staticmethod
    def _feature(tx, p0):
        n = len(tx["starts"])
        for i, (s, e) in enumerate(zip(tx["starts"], tx["ends"])):
            if s <= p0 < e:
                num = i + 1 if tx["strand"] == "+" else n - i
                part = ""
                if tx["cds_start"] == tx["cds_end"]:
                    part = " non-coding"
                elif p0 < tx["cds_start"]:
                    part = " 5'UTR" if tx["strand"] == "+" else " 3'UTR"
                elif p0 >= tx["cds_end"]:
                    part = " 3'UTR" if tx["strand"] == "+" else " 5'UTR"
                return "exon %d/%d%s" % (num, n, part)
            if i + 1 < n and e <= p0 < tx["starts"][i + 1]:
                num = i + 1 if tx["strand"] == "+" else n - 1 - i
                return "intron %d/%d" % (num, n - 1)
        return "within transcript"

    def annotate(self, chrom, pos):
        """-> dict(gene, transcript, feature, strand, others) for a 1-based position."""
        chrom = norm_chrom(chrom, self.known)
        res = dict(gene="", transcript="", feature="", strand="", others="")
        if chrom not in self.by_chrom:
            return res
        p0 = pos - 1
        txs = self.by_chrom[chrom]
        hi = bisect.bisect_right(self.starts[chrom], p0)
        hits = [t for t in txs[:hi] if t["end"] > p0]
        if not hits:
            return res
        genes = defaultdict(list)
        for t in hits:
            genes[t["gene"]].append(t)

        def best_tx(ts):
            # prefer coding NM_ transcripts, hit inside an exon, then the longest
            def key(t):
                in_exon = any(s <= p0 < e for s, e in zip(t["starts"], t["ends"]))
                return (t["tx"].startswith("NM_"), in_exon, t["end"] - t["start"])
            return max(ts, key=key)

        ranked = sorted(((g, best_tx(ts)) for g, ts in genes.items()),
                        key=lambda gt: (gt[1]["tx"].startswith("NM_"), gt[1]["end"] - gt[1]["start"]), reverse=True)
        g, t = ranked[0]
        res.update(gene=g, transcript=t["tx"], feature=self._feature(t, p0), strand=t["strand"],
                   others=",".join(x[0] for x in ranked[1:]))
        return res


# ----------------------------------------------------------------------------
# target regions
# ----------------------------------------------------------------------------
class Targets:
    def __init__(self, path):
        self.by_chrom = defaultdict(list)
        if path:
            with open_text(path) as fh:
                for line in fh:
                    if line.startswith(("#", "track", "browser")) or not line.strip():
                        continue
                    f = line.split("\t")
                    if len(f) >= 3:
                        self.by_chrom[f[0]].append((int(f[1]), int(f[2]), f[3].strip() if len(f) > 3 else ""))
        self.known = set(self.by_chrom)

    def hit(self, chrom, pos):
        chrom = norm_chrom(chrom, self.known)
        for s, e, n in self.by_chrom.get(chrom, ()):
            if s < pos <= e:
                return n or "target"
        return ""


# ----------------------------------------------------------------------------
# AnnotSV
# ----------------------------------------------------------------------------
def read_annotsv(path):
    """-> (full rows keyed by VCF ID, split summary keyed by VCF ID, ordered annotation columns)"""
    full, split = {}, defaultdict(list)
    cols = []
    with open_text(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        if "Annotation_mode" not in header:
            return {}, {}, []
        cut = header.index("Annotation_mode")
        cols = [c for c in header[cut + 1:] if c]
        idx = {c: i for i, c in enumerate(header)}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < len(header):
                f += [""] * (len(header) - len(f))
            vid = f[idx["ID"]]
            if f[cut] == "full":
                full[vid] = OrderedDict((c, f[idx[c]]) for c in cols)
            elif f[cut] == "split":
                gene, tx = f[idx.get("Gene_name", cut)], f[idx.get("Tx", cut)]
                loc = f[idx.get("location", cut)] if "location" in idx else ""
                split[vid].append("%s|%s|%s" % (gene, tx, loc))
    return full, split, cols


# ----------------------------------------------------------------------------
# minimal XLSX writer (stdlib only)
# ----------------------------------------------------------------------------
def col_letter(i):
    s = ""
    i += 1
    while i:
        i, r = divmod(i - 1, 26)
        s = chr(65 + r) + s
    return s


_CTRL = re.compile(r"[\x00-\x08\x0b\x0c\x0e-\x1f]")


def _cell(ref, v, style=None):
    s = ' s="%d"' % style if style is not None else ""
    if v is None or v == "":
        return ""
    if isinstance(v, bool):
        v = "yes" if v else "no"
    if isinstance(v, (int, float)) and not (isinstance(v, float) and (math.isnan(v) or math.isinf(v))):
        return '<c r="%s"%s><v>%s</v></c>' % (ref, s, repr(v))
    return '<c r="%s" t="inlineStr"%s><is><t xml:space="preserve">%s</t></is></c>' % (
        ref, s, escape(_CTRL.sub("", str(v))[:32000]))


def sheet_xml(header, rows, filterable=True, widths=None):
    n_rows, n_cols = len(rows) + 1, len(header)
    out = ['<?xml version="1.0" encoding="UTF-8" standalone="yes"?>',
           '<worksheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main">',
           '<sheetViews><sheetView workbookViewId="0"><pane ySplit="1" topLeftCell="A2" activePane="bottomLeft" state="frozen"/></sheetView></sheetViews>',
           '<sheetFormatPr defaultRowHeight="15"/>']
    out.append("<cols>")
    for i, h in enumerate(header):
        w = (widths or {}).get(h) or min(40, max(10, len(str(h)) + 2))
        out.append('<col min="%d" max="%d" width="%d" customWidth="1"/>' % (i + 1, i + 1, w))
    out.append("</cols><sheetData>")
    out.append('<row r="1">' + "".join(_cell("%s1" % col_letter(i), h, 1) for i, h in enumerate(header)) + "</row>")
    for r, row in enumerate(rows, start=2):
        out.append('<row r="%d">' % r + "".join(_cell("%s%d" % (col_letter(i), r), v) for i, v in enumerate(row)) + "</row>")
    out.append("</sheetData>")
    if filterable and n_cols:
        out.append('<autoFilter ref="A1:%s%d"/>' % (col_letter(n_cols - 1), n_rows))
    out.append("</worksheet>")
    return "".join(out)


def write_xlsx(path, sheets):
    """sheets: list of (name, header, rows, filterable)"""
    names = [s[0] for s in sheets]
    with zipfile.ZipFile(path, "w", zipfile.ZIP_DEFLATED) as z:
        z.writestr("[Content_Types].xml",
                   '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
                   '<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">'
                   '<Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>'
                   '<Default Extension="xml" ContentType="application/xml"/>'
                   '<Override PartName="/xl/workbook.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet.main+xml"/>'
                   '<Override PartName="/xl/styles.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.styles+xml"/>'
                   + "".join('<Override PartName="/xl/worksheets/sheet%d.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.worksheet+xml"/>' % (i + 1) for i in range(len(sheets)))
                   + "</Types>")
        z.writestr("_rels/.rels",
                   '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
                   '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
                   '<Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/officeDocument" Target="xl/workbook.xml"/></Relationships>')
        dn = ""
        for i, (name, header, rows, filt) in enumerate(sheets):
            if filt and header:
                dn += '<definedName name="_xlnm._FilterDatabase" localSheetId="%d" hidden="1">%s!$A$1:$%s$%d</definedName>' % (
                    i, name, col_letter(len(header) - 1), len(rows) + 1)
        z.writestr("xl/workbook.xml",
                   '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
                   '<workbook xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main" '
                   'xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships"><sheets>'
                   + "".join('<sheet name="%s" sheetId="%d" r:id="rId%d"/>' % (n, i + 1, i + 1) for i, n in enumerate(names))
                   + "</sheets>" + ("<definedNames>%s</definedNames>" % dn if dn else "") + "</workbook>")
        z.writestr("xl/_rels/workbook.xml.rels",
                   '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
                   '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
                   + "".join('<Relationship Id="rId%d" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/worksheet" Target="worksheets/sheet%d.xml"/>' % (i + 1, i + 1) for i in range(len(sheets)))
                   + '<Relationship Id="rId%d" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/styles" Target="styles.xml"/></Relationships>' % (len(sheets) + 1))
        z.writestr("xl/styles.xml",
                   '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
                   '<styleSheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main">'
                   '<fonts count="2"><font><sz val="11"/><name val="Calibri"/></font><font><b/><sz val="11"/><name val="Calibri"/></font></fonts>'
                   '<fills count="3"><fill><patternFill patternType="none"/></fill><fill><patternFill patternType="gray125"/></fill>'
                   '<fill><patternFill patternType="solid"><fgColor rgb="FFD9E1F2"/></patternFill></fill></fills>'
                   '<borders count="1"><border><left/><right/><top/><bottom/><diagonal/></border></borders>'
                   '<cellStyleXfs count="1"><xf numFmtId="0" fontId="0" fillId="0" borderId="0"/></cellStyleXfs>'
                   '<cellXfs count="2"><xf numFmtId="0" fontId="0" fillId="0" borderId="0" xfId="0"/>'
                   '<xf numFmtId="0" fontId="1" fillId="2" borderId="0" xfId="0" applyFont="1" applyFill="1"/></cellXfs>'
                   '<cellStyles count="1"><cellStyle name="Normal" xfId="0" builtinId="0"/></cellStyles>'
                   "</styleSheet>")
        for i, (name, header, rows, filt) in enumerate(sheets):
            z.writestr("xl/worksheets/sheet%d.xml" % (i + 1), sheet_xml(header, rows, filt))


# ----------------------------------------------------------------------------
# column documentation (goes into the README sheet)
# ----------------------------------------------------------------------------
DOC = OrderedDict([
    ("rank", "Position after sorting by score (1 = highest)."),
    ("event_id", "Event identifier used in this report and in the igv-reports HTML."),
    ("score", "Prioritisation score = weighted sum of the components below (weights in the 'Run parameters' block)."),
    ("sample", "Sample name."),
    ("chrom / pos / end + bp1_*", "First breakpoint and end of the event (1-based) followed by the refGene annotation of the first breakpoint (gene, transcript, exon/intron number, strand). For BND/translocations 'end' = pos."),
    ("svtype / svlen", "SV type (DEL, INS, DUP, INV, BND) and length in bp."),
    ("chr2 / pos2 + bp2_*", "Second breakpoint (partner of a BND, otherwise the end of the event) followed by its refGene annotation."),
    ("bnd_orientation", "ALT notation of a BND record (shows which sides of the breakpoints are joined)."),
    ("num_callers / num_callers_pass / callers", "Number of callers that support this event (after Jasmine merging), how many of them flag their record PASS (their own FILTER column), and their names."),
    ("repeat_flag", "Non-empty for INS/DEL whose inserted/deleted sequence is a tandem repeat (self-similarity >= 0.70 at a period of 1-60 bp, sequences >= 30 bp) or whose dysgu RPOLY covers >= 60% of the length. Such events are penalised in the score (weight 'repeat', default 8; set repeat=0 to switch it off)."),
    ("max_support_reads", "Highest number of supporting reads reported by any caller."),
    ("<caller>_GT / _support_reads / _depth / _VAF / _QUAL / _FILTER / _id", "Per-caller genotype, supporting reads, depth, variant allele fraction, quality, filter and original record ID."),
    ("bp1_* / bp2_*", "UCSC refGene annotation of each breakpoint: gene, transcript (NM_/NR_), exon/intron number, strand, other overlapping genes."),
    ("gene_fusion_like / fusion_description", "yes when the two breakpoints fall in two different genes (e.g. 'GENEA(NM_..,intron 3/10) :: GENEB(NM_..,exon 2/8)'); the description lists the 5' partner first when the orientation is known (see fusion_direction), otherwise in breakpoint order."),
    ("bp1 / bp2 order", "Interchromosomal events with a known fusion direction are written from the 5' partner (bp1 = 5' gene, bp2 = 3' gene), so table, IGV panels and fusion figure show the same order. Other events keep the order of the merged call (lower chromosome first). Both junctions of a balanced translocation are separate rows."),
    ("junction_strands", "Which sides of the two breakpoints are joined, two characters (first breakpoint first): '+' = the sequence left of the breakpoint is part of the junction, '-' = the sequence right of it. From the callers that state an orientation (breakend ALT, STRANDS); DEL = +-, DUP = -+. Empty when no caller states it."),
    ("junction_strands_support", "Supporting reads reported by the callers for each orientation, e.g. '+-:2,-+:76'. The fusion figure adds the reads of the alignments (split-read votes at both breakpoints) and shows the orientation with the highest total."),
    ("fusion_direction / fusion_5p_gene / fusion_3p_gene / fusion_note", "Direction of the gene fusion read from junction_strands and the gene strands: the 5' partner (keeps its gene start) and the 3' partner, e.g. 'BCR::ABL1'. The two junctions of a balanced translocation are two events with opposite directions. Empty when no sense fusion results (fusion_note: both retained parts are 5' or both 3' ends) or the orientation is unknown (genes are then listed in breakpoint order in fusion_description)."),
    ("bp1_target / bp2_target / in_target / one_end_off_target", "Overlap of the breakpoints with the target BED. one_end_off_target = yes when exactly one end is inside the panel (typical for Cas9 enrichment: partner lies elsewhere in the genome)."),
    ("AnnotSV columns", "Everything AnnotSV reports for the SV (ACMG class, ranking score, gene/exon overlap, pLI, ClinGen, gnomAD-SV, DGV, ...), 'full' mode, one row per SV."),
    ("annotsv_gene_split", "Gene|transcript|location summary from AnnotSV 'split' mode (one entry per overlapped transcript)."),
])


SEQ_RE = re.compile(r"^[ACGTNacgtn]+$")


def tandem_similarity(seq, max_period=60, cap=2000):
    """Best self-similarity of seq with itself shifted by 1..max_period bases (1.0 = perfect tandem repeat,
    ~0.25-0.4 = random sequence). Returns (similarity, period)."""
    seq = seq.upper()[:cap]
    n = len(seq)
    best = (0.0, None)
    for p in range(1, min(max_period, n // 2) + 1):
        same = sum(1 for i in range(n - p) if seq[i] == seq[i + p])
        sim = same / float(n - p)
        if sim > best[0]:
            best = (sim, p)
    return best


def repeat_call(ev, members, min_len=30, min_sim=0.70, min_rpoly=0.6):
    """Flag repeat-driven INS/DEL: tandem-repeat-like inserted/deleted sequence (from the VCF REF/ALT sequence)
    or a high dysgu RPOLY fraction. Returns (flag text, period or None)."""
    if ev["svtype"] not in ("INS", "DEL"):
        return "", None
    recs = [ev] + list(members.values())
    for r in recs:      # Severus marks calls inside the VNTR/tandem-repeat BED
        if str(r["info"].get("INSIDE_VNTR", "")).upper() in ("TRUE", "1"):
            return "inside VNTR/tandem repeat (Severus)", None
    seqs = []
    for r in recs:
        cand = r["alt"] if r["svtype"] == "INS" else r["ref"]
        if SEQ_RE.match(cand or "") and len(cand) >= min_len:
            seqs.append(cand[1:] if r["svtype"] == "INS" and len(cand) > 1 else cand)  # drop the anchor base
    if seqs:
        sim, period = tandem_similarity(max(seqs, key=len))
        if sim >= min_sim:
            return "tandem repeat (period %d, similarity %.2f)" % (period, sim), period
    for r in recs:
        rp, ln = to_num(r["info"].get("RPOLY")), r["svlen"]
        if rp and ln and rp / float(ln) >= min_rpoly:
            return "repeat (dysgu RPOLY %d of %d bp)" % (rp, ln), None
    return "", None


def acmg_points(val):
    m = re.search(r"(\d)", str(val or ""))
    return {5: 4, 4: 3, 3: 1}.get(int(m.group(1)), 0) if m else 0


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--sample", required=True)
    ap.add_argument("--caller", action="append", default=[], help="NAME=prepared.vcf (order = Jasmine file order)")
    ap.add_argument("--merged")
    ap.add_argument("--annotsv")
    ap.add_argument("--refgene")
    ap.add_argument("--targets")
    ap.add_argument("--weights", default="callers=3,support=1,acmg=1,target=2,fusion=3")
    ap.add_argument("--top-n", type=int, default=10)
    ap.add_argument("--min-callers", type=int, default=1)
    ap.add_argument("--view-flank", type=int, default=1000,
                    help="bp added on each side of the breakpoint(s) for the initial IGV view")
    ap.add_argument("--groups", default="DEL,DUP,INS,INV,TRA",
                    help="extra top-N selections per event class (DEL, INS, TRA = translocation/BND, DUP, INV); ALL is always written")
    ap.add_argument("--max-single-view", type=int, default=10000,
                    help="same-chromosome events up to this span are shown as one locus")
    ap.add_argument("--prefix", required=True)
    a = ap.parse_args()

    weights = {k: float(v) for k, v in (kv.split("=") for kv in a.weights.split(",") if kv)}
    callers = []
    recs_by_caller = OrderedDict()
    for spec in a.caller:
        name, _, path = spec.partition("=")
        callers.append(name)
        recs_by_caller[name] = {r["id"]: r for r in parse_vcf(path)}
    if not callers:
        sys.exit("need at least one --caller NAME=VCF")

    # ---------------------------------------------------------------- events
    events = []  # (event record, {caller: caller record}, id used for AnnotSV)
    if a.merged:
        for m in parse_vcf(a.merged):
            vec = str(m["info"].get("SUPP_VEC", ""))
            # Jasmine may prefix IDs with the file index ("0_dysgu:577"); strip it to get the original ID
            idlist = [re.sub(r"^\d+_", "", x) for x in str(m["info"].get("IDLIST", "")).replace(";", ",").split(",") if x]
            members = {}
            for i, c in enumerate(callers):
                if i < len(vec) and vec[i] == "1":
                    cands = [recs_by_caller[c][x] for x in idlist if x in recs_by_caller[c]]
                    if not cands:  # IDLIST missing -> nearest record of that caller, same SV type
                        cands = [r for r in recs_by_caller[c].values()
                                 if r["chrom"] == m["chrom"] and abs(r["pos"] - m["pos"]) <= 1000 and r["svtype"] == m["svtype"]]
                    if cands:
                        members[c] = max(cands, key=lambda r: caller_metrics(r)["support_reads"] or 0)
            if not members:  # defensive: derive membership from the record id prefix
                for x in idlist or [re.sub(r"^\d+_", "", m["id"])]:
                    c = x.split(":")[0]
                    if c in recs_by_caller and x in recs_by_caller[c]:
                        members[c] = recs_by_caller[c][x]
            events.append((m, members, m["id"]))
    else:
        for c in callers:
            for r in recs_by_caller[c].values():
                events.append((r, {c: r}, r["id"]))

    annot_full, annot_split, annot_cols = ({}, {}, [])
    if a.annotsv:
        annot_full, annot_split, annot_cols = read_annotsv(a.annotsv)
    refgene = RefGene(a.refgene) if a.refgene else None
    targets = Targets(a.targets)

    # ---------------------------------------------------------------- rows
    rows = []
    for ev, members, aid in events:
        row = OrderedDict()
        row["sample"] = a.sample
        row["chrom"], row["pos"], row["end"] = ev["chrom"], ev["pos"], ev["end"]
        row["svtype"], row["svlen"] = ev["svtype"], ev["svlen"]
        row["chr2"], row["pos2"] = ev["chr2"], ev["pos2"]
        row["bnd_orientation"] = ev["alt"] if BND_RE.search(ev["alt"]) else ""
        names = [c for c in callers if c in members]
        row["repeat_flag"], _ = repeat_call(ev, members)
        row["num_callers"], row["callers"] = len(names), ",".join(names)
        supports = [caller_metrics(members[c])["support_reads"] or 0 for c in names]
        row["max_support_reads"] = max(supports) if supports else None
        row["num_callers_pass"] = sum(1 for c in names if members[c]["filter"] in (".", "PASS"))
        for c in callers:
            met = caller_metrics(members[c]) if c in members else {}
            row["%s_GT" % c] = met.get("GT")
            row["%s_support_reads" % c] = met.get("support_reads")
            row["%s_depth" % c] = met.get("depth")
            row["%s_VAF" % c] = met.get("VAF")
            row["%s_QUAL" % c] = met.get("QUAL")
            row["%s_FILTER" % c] = met.get("FILTER")
            row["%s_id" % c] = members[c]["id"] if c in members else None
        # gene annotation of both breakpoints
        for tag, (ch, ps) in (("bp1", (ev["chrom"], ev["pos"])), ("bp2", (ev["chr2"], ev["pos2"]))):
            g = refgene.annotate(ch, ps) if refgene else {}
            row[tag + "_gene"], row[tag + "_transcript"] = g.get("gene", ""), g.get("transcript", "")
            row[tag + "_feature"], row[tag + "_strand"] = g.get("feature", ""), g.get("strand", "")
            row[tag + "_other_genes"] = g.get("others", "")
            row[tag + "_target"] = targets.hit(ch, ps) if targets.by_chrom else ""
        fl = bool(row["bp1_gene"] and row["bp2_gene"] and row["bp1_gene"] != row["bp2_gene"])
        row["gene_fusion_like"] = "yes" if fl else "no"
        row["fusion_description"] = (
            "%s(%s,%s) :: %s(%s,%s)" % (row["bp1_gene"], row["bp1_transcript"], row["bp1_feature"],
                                        row["bp2_gene"], row["bp2_transcript"], row["bp2_feature"]) if fl else "")
        # orientation of the junction and fusion direction (5' -> 3'), from the callers that state an orientation
        lab, lab_note = event_strands(ev, members)
        row["junction_strands"] = lab or ""
        row["junction_strands_support"] = ",".join("%s:%d" % kv for kv in sorted(strand_support(ev, members).items()))
        if lab and not row["bnd_orientation"] and (ev["svtype"] in ("BND", "TRA") or ev["chrom"] != ev["chr2"]):
            row["bnd_orientation"] = make_alt(lab, "N", ev["chr2"], ev["pos2"])
        side, fnote = fusion_sides(lab, row["bp1_strand"], row["bp2_strand"]) if fl else (0, "")
        names12 = [(row["bp1_gene"], row["bp1_transcript"], row["bp1_feature"]), (row["bp2_gene"], row["bp2_transcript"], row["bp2_feature"])]
        row["fusion_5p_gene"] = row["fusion_3p_gene"] = row["fusion_direction"] = ""
        if side:
            five, three = names12 if side == 1 else names12[::-1]
            row["fusion_5p_gene"], row["fusion_3p_gene"] = five[0], three[0]
            row["fusion_direction"] = "%s::%s" % (five[0], three[0])
            row["fusion_description"] = "%s(%s,%s) :: %s(%s,%s)" % (five + three)
        row["fusion_note"] = "; ".join(x for x in (fnote, lab_note if fl else "") if x) or (
            "orientation not determined, genes listed in breakpoint order" if fl and not lab else "")
        if side == 2 and ev["chrom"] != ev["chr2"]:   # 5' partner = breakpoint 2 -> show it first (interchromosomal events only)
            swap_breakpoints(row)
        t1, t2 = bool(row["bp1_target"]), bool(row["bp2_target"])
        row["in_target"] = "yes" if (t1 or t2) else ("no" if targets.by_chrom else "")
        row["one_end_off_target"] = "yes" if (t1 != t2 and ev["svtype"] != "INS" and (ev["chr2"], ev["pos2"]) != (ev["chrom"], ev["pos"])) else "no"
        # AnnotSV
        af = annot_full.get(aid, {})
        row["annotsv_gene_split"] = ";".join(annot_split.get(aid, [])[:15])
        for c in annot_cols:
            row["annotsv|" + c] = af.get(c, "")
        # score
        acmg = acmg_points(af.get("ACMG_class"))
        row["score"] = round(
            weights.get("callers", 0) * row["num_callers"]
            + weights.get("support", 0) * math.log2(1 + (row["max_support_reads"] or 0))
            + weights.get("acmg", 0) * acmg
            + weights.get("target", 0) * (1 if row["in_target"] == "yes" else 0)
            + weights.get("fusion", 0) * (1 if fl else 0)
            - weights.get("repeat", 8.0) * (1 if row["repeat_flag"] else 0), 2)
        rows.append(row)

    rows.sort(key=lambda r: (-r["score"], r["chrom"], r["pos"]))
    for i, r in enumerate(rows, 1):
        r["rank"] = i
        r["event_id"] = "SV%05d" % i
    cols_front = ["rank", "event_id", "score", "sample",
                  "chrom", "pos", "end", "bp1_gene", "bp1_transcript", "bp1_feature", "bp1_strand",
                  "svtype", "svlen",
                  "chr2", "pos2", "bp2_gene", "bp2_transcript", "bp2_feature", "bp2_strand",
                  "bnd_orientation", "num_callers", "num_callers_pass", "callers", "max_support_reads", "repeat_flag"]
    ordered = []
    for r in rows:
        o = OrderedDict((k, r[k]) for k in cols_front)
        o.update((k, v) for k, v in r.items() if k not in cols_front)
        ordered.append(o)
    rows = ordered
    header = list(rows[0].keys()) if rows else cols_front
    table = [[r.get(h) for h in header] for r in rows]

    # ---------------------------------------------------------------- outputs
    with open(a.prefix + ".sv_table.tsv", "w") as fh:
        fh.write("\t".join(header) + "\n")
        for t in table:
            fh.write("\t".join("" if v is None else str(v) for v in t) + "\n")

    readme = [["Column / topic", "Description"]] + [[k, v] for k, v in DOC.items()]
    readme += [["", ""], ["Run parameters", ""],
               ["sample", a.sample], ["callers", ",".join(callers)], ["merged by Jasmine", "yes" if a.merged else "no"],
               ["AnnotSV", "yes" if a.annotsv else "no"], ["refGene", "yes" if a.refgene else "no"],
               ["score weights", a.weights], ["score formula", "callers*num_callers + support*log2(1+max_support_reads) + acmg*points(ACMG class 5/4/3 -> 4/3/1) + target*in_target + fusion*gene_fusion_like - repeat*repeat_flag (repeat default 8)"]]
    write_xlsx(a.prefix + ".sv_table.xlsx", [("SV_table", header, table, True), ("README", readme[0], readme[1:], False)])

    # ---------------------------------------------------------------- igv inputs
    def sv_class(r):
        return "TRA" if (r["svtype"] in ("BND", "TRA") or r["chrom"] != r["chr2"]) else r["svtype"]

    # columns shown in the interactive HTML table (the Excel sheet keeps all columns)
    html_cols = [h for h in cols_front + ["gene_fusion_like", "fusion_direction", "fusion_description"] if h in header]
    eligible = [r for r in rows if r["num_callers"] >= a.min_callers]
    selections = OrderedDict([("ALL", eligible[: a.top_n])])
    for g in [x.strip().upper() for x in a.groups.split(",") if x.strip()]:
        selections[g] = [r for r in eligible if sv_class(r) == g][: a.top_n]
    # every gene-fusion-like event (breakpoints in two different genes) gets its own HTML report: no minimum caller count, no top-N cut
    selections["FUSION"] = [r for r in rows if r["gene_fusion_like"] == "yes"]
    for g, top in selections.items():
        with open("%s.top_events.%s.bedpe" % (a.prefix, g), "w") as fh:
            for r in top:
                c1, p1, c2, p2 = r["chrom"], r["pos"], r["chr2"], r["pos2"]
                fl = a.view_flank
                if c1 == c2 and abs(p2 - p1) <= a.max_single_view:
                    lo, hi = min(p1, p2) - fl, max(p1, p2, p1 + 1) + fl
                    fh.write("\t".join(map(str, [c1, max(lo - 1, 0), hi, c2, max(lo - 1, 0), hi, r["event_id"], r["score"], ".", "."])) + "\n")
                else:
                    fh.write("\t".join(map(str, [c1, max(p1 - fl - 1, 0), p1 + fl, c2, max(p2 - fl - 1, 0), p2 + fl, r["event_id"], r["score"], ".", "."])) + "\n")
        with open("%s.top_events.%s.rows.json" % (a.prefix, g), "w") as fh:
            json.dump({"headers": header, "html_columns": html_cols,
                       "rows": [[r.get(h) for h in header] for r in top]}, fh)

    # variant track for IGV: every event as a coloured feature between the gene track and the reads
    colours = {"DEL": "200,30,30", "INS": "120,40,170", "DUP": "30,140,60", "INV": "230,140,0", "TRA": "20,20,20"}
    feats = []
    for r in rows:
        cls = sv_class(r)
        rgb = colours.get(cls, "90,90,90")
        label = "%s_%s%s_%dof%d" % (r["event_id"], cls, ("_%dbp" % r["svlen"]) if r["svlen"] else "",
                                    r["num_callers"], len(callers))
        if r["repeat_flag"]:
            label += "_repeat"
        if cls == "TRA":
            feats.append((r["chrom"], r["pos"] - 1, r["pos"], label + " ->%s:%d" % (r["chr2"], r["pos2"]), rgb))
            feats.append((r["chr2"], r["pos2"] - 1, r["pos2"], label + " ->%s:%d" % (r["chrom"], r["pos"]), rgb))
        elif cls == "INS":
            feats.append((r["chrom"], r["pos"] - 1, r["pos"], label, rgb))
        else:
            feats.append((r["chrom"], r["pos"] - 1, max(r["end"], r["pos"]), label, rgb))
    feats.sort(key=lambda f: (f[0], f[1], f[2]))
    with open(a.prefix + ".sv_track.bed", "w") as fh:
        for c, st, en, nm, rgb in feats:
            fh.write("\t".join(map(str, [c, st, en, nm, 0, ".", st, en, rgb])) + "\n")
    num_cols = [h for h in html_cols if rows and all(isinstance(r.get(h), (int, float)) or r.get(h) in (None, "") for r in rows)
                and any(isinstance(r.get(h), (int, float)) for r in rows)]
    with open(a.prefix + ".igv_filter.yaml", "w") as fh:
        fh.write("columns:\n")
        for h in num_cols:
            fh.write('  "%s":\n    type: number\n' % h)
    sys.stderr.write("%d events; IGV review selections: %s\n" % (len(rows), ", ".join("%s=%d" % (g, len(t)) for g, t in selections.items())))


if __name__ == "__main__":
    main()
