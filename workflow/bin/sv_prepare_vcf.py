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

    n_in = n_out = 0
    with open_text(args.vcf) as fin, open(args.out, "w") as fout:
        for line in fin:
            if line.startswith("##"):
                fout.write(line)
                continue
            if line.startswith("#"):
                fout.write(
                    '##INFO=<ID=CALLER,Number=1,Type=String,Description="Caller that produced this record">\n'
                )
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
            if svtype != "BND" and "SVLEN" not in info:
                if "END" in info:
                    info["SVLEN"] = str(int(info["END"]) - pos)
                else:
                    info["SVLEN"] = str(len(alt) - len(f[3]))
                order.append("SVLEN")
            if svtype != "BND" and "END" not in info:
                try:
                    info["END"] = str(pos + abs(int(str(info["SVLEN"]).split(",")[0])) if svtype != "INS" else pos)
                except ValueError:
                    info["END"] = str(pos)
                order.append("END")
            info["CALLER"] = args.caller
            if "CALLER" not in order:
                order.append("CALLER")
            f[2] = "%s:%d" % (args.caller, n_out)
            f[7] = ";".join(k if info[k] is True else "%s=%s" % (k, info[k]) for k in order)
            fout.write("\t".join(f) + "\n")
    sys.stderr.write("%s: %d records read, %d written\n" % (args.caller, n_in, n_out))


if __name__ == "__main__":
    main()
