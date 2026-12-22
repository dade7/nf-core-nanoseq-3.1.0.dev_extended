#!/usr/bin/env python3
"""
Prepare one structural-variant caller VCF for merging (Jasmine) and tabulation.

 * rewrites the ID column to "<caller>:<n>" so that IDs are unique across callers
   and every merged record can be traced back to the original caller record
 * writes plain (uncompressed) VCF, as required by Jasmine
 * optionally keeps PASS records only
 * adds SVTYPE / SVLEN / END to INFO where a caller omitted them, so that
   downstream tools see a consistent representation

Only the Python standard library is used.
"""
import argparse
import gzip
import re
import sys

BND_RE = re.compile(r"[\[\]]([^\[\]:]+):(\d+)[\[\]]")
CONTIG_RE = re.compile(r"##contig=<ID=([^,>]+).*?length=(\d+)")


def open_text(path):
    # decide on the gzip magic bytes, not on the file name (bcftools may write plain text to *.vcf.gz)
    with open(path, "rb") as fh:
        magic = fh.read(2)
    return gzip.open(path, "rt") if magic == b"\x1f\x8b" else open(path)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--vcf", required=True)
    ap.add_argument("--caller", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--pass-only", action="store_true", help="keep FILTER == PASS or '.' only")
    args = ap.parse_args()

    n_in = n_out = n_invalid = n_mates = n_nopartner = 0
    has_strands_hdr = False
    n_strands = 0
    kept_ids = set()          # original IDs of kept records (to drop the second mate of a BND pair)
    contigs = {}
    with open_text(args.vcf) as fin, open(args.out, "w") as fout:
        for line in fin:
            if line.startswith("##"):
                m = CONTIG_RE.match(line)
                if m:
                    contigs[m.group(1)] = int(m.group(2))
                if line.startswith("##INFO=<ID=STRANDS,"):
                    has_strands_hdr = True
                fout.write(line)
                continue
            if line.startswith("#"):
                fout.write(
                    '##INFO=<ID=CALLER,Number=1,Type=String,Description="Caller that produced this record">\n'
                )
                if not has_strands_hdr:
                    fout.write('##INFO=<ID=STRANDS,Number=1,Type=String,Description="Strand orientation of the breakpoints (set by sv_prepare_vcf.py where a caller omits it)">\n')
                fout.write(line)
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 8:
                continue
            n_in += 1
            if args.pass_only and f[6] not in ("PASS", "."):
                continue
            n_out += 1
            info = {}
            order = []
            for kv in f[7].split(";"):
                if not kv:
                    continue
                k, _, v = kv.partition("=")
                info[k] = v if _ else True
                order.append(k)
            alt = f[4]
            pos = int(f[1])
            # callers such as Severus write both mates of a breakend pair (MATE_ID): keep one record per pair
            mate = info.get("MATE_ID")
            if isinstance(mate, str) and mate in kept_ids:
                n_mates += 1
                n_out -= 1
                continue
            kept_ids.add(f[2])
            # drop calls with coordinates outside the chromosome (e.g. a dysgu artifact with END = 2*POS)
            bad = f[0] in contigs and pos > contigs[f[0]]
            is_tra = str(info.get("SVTYPE", "")) in ("TRA", "BND")
            try:
                # for translocations END is not a position on this chromosome (dysgu: END = POS + 1)
                if not is_tra and "END" in info and f[0] in contigs and int(info["END"]) > contigs[f[0]]:
                    bad = True
                c2 = str(info.get("CHR2", ""))
                if "CHR2_POS" in info and c2 in contigs and int(info["CHR2_POS"]) > contigs[c2]:
                    bad = True
            except ValueError:
                pass
            mb = BND_RE.search(alt)
            if mb and mb.group(1) in contigs and int(mb.group(2)) > contigs[mb.group(1)]:
                bad = True
            if bad:
                n_invalid += 1
                n_out -= 1
                sys.stderr.write("dropped invalid coordinates: %s %s %s\n" % (f[0], f[1], f[7][:120]))
                continue
            if "SVTYPE" not in info:
                if BND_RE.search(alt):
                    info["SVTYPE"] = "BND"
                elif alt.startswith("<") and alt.endswith(">"):
                    info["SVTYPE"] = alt[1:-1].split(":")[0]
                elif len(f[3]) > len(alt):
                    info["SVTYPE"] = "DEL"
                elif len(f[3]) < len(alt):
                    info["SVTYPE"] = "INS"
                order.append("SVTYPE")
            svtype = str(info["SVTYPE"])
            # Severus writes END = POS for DUP/DEL/INV: take the end from SVLEN
            if svtype in ("DEL", "DUP", "INV") and "SVLEN" in info:
                try:
                    ln = abs(int(str(info["SVLEN"]).split(",")[0]))
                    if "END" not in info or int(info["END"]) <= pos < pos + ln:
                        info["END"] = str(pos + ln)
                        if "END" not in order:
                            order.append("END")
                except ValueError:
                    pass
            # DeBreak writes END = POS for many translocations: the partner position is then missing (END is not on CHR2) ->
            # such a record cannot be placed, merged or annotated at its second breakpoint: drop it (counted in the log)
            if svtype in ("TRA", "BND") and not BND_RE.search(alt) and "CHR2_POS" not in info:
                try:
                    if str(info.get("CHR2", f[0])) != f[0] and int(info.get("END", -1)) == pos:
                        n_nopartner += 1
                        n_out -= 1
                        continue
                except ValueError:
                    pass
            if svtype not in ("BND", "TRA") and "SVLEN" not in info:
                if "END" in info:
                    info["SVLEN"] = str(int(info["END"]) - pos)
                else:
                    info["SVLEN"] = str(len(alt) - len(f[3]))
                order.append("SVLEN")
            if svtype not in ("BND", "TRA") and "END" not in info:
                try:
                    info["END"] = str(pos + abs(int(str(info["SVLEN"]).split(",")[0])) if svtype != "INS" else pos)
                except ValueError:
                    info["END"] = str(pos)
                order.append("END")
            # dysgu writes the partner position of a translocation to CHR2_POS and POS+1 to END, but Jasmine
            # reads the partner position from END -> make END the partner position
            if svtype in ("TRA", "BND") and "CHR2_POS" in info and "CHR2" in info:
                info["END"] = str(info["CHR2_POS"])
                if "END" not in order:
                    order.append("END")
            # Jasmine only merges records of the same type AND strand ("chr5_DEL_+-" and "chr5_DEL_" are separate graphs).
            # Callers differ: Severus writes STRANDS, sniffles2 writes STRAND (= strands of the supporting READS, which Jasmine
            # does not read), dysgu and DeBreak write nothing. DEL/DUP/INS have one orientation by definition and an inversion is
            # reported with either breakpoint orientation -> write the same STRANDS for every caller so that they can merge.
            # BND/TRA are left as written.
            canon = {"DEL": "+-", "DUP": "-+", "INS": "+-", "INV": "++"}
            new_strands = canon.get(svtype)
            if new_strands and info.get("STRANDS") != new_strands:
                info["STRANDS"] = new_strands
                if "STRANDS" not in order:
                    order.append("STRANDS")
                n_strands += 1
            info["CALLER"] = args.caller
            if "CALLER" not in order:
                order.append("CALLER")
            f[2] = "%s:%d" % (args.caller, n_out)
            f[7] = ";".join(k if info[k] is True else "%s=%s" % (k, info[k]) for k in order)
            fout.write("\t".join(f) + "\n")
    sys.stderr.write("%s: %d records read, %d written, %d dropped (coordinates outside contig), %d second mates of breakend pairs dropped, STRANDS set/normalised on %d, %d translocations without partner position dropped\n" % (args.caller, n_in, n_out, n_invalid, n_mates, n_strands, n_nopartner))


if __name__ == "__main__":
    main()
