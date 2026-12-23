#!/usr/bin/env python3
"""
Replace the small default table of an igv-reports HTML (created with --tabulator
from a BEDPE file whose name column is the event_id) by the full SV table, so
that the interactive table has the same filterable columns as the Excel sheet.
Clicking a row still loads the embedded IGV view, because only the cell
contents are exchanged, the unique_id column (link to the IGV session) is kept.
"""
import argparse
import base64
import gzip
import json
import re
import sys


SPLIT_BLOCK = '''<div id="splitReadView" style="margin:8px 4px">
<details open style="border:1px solid #ccc;padding:6px;margin-bottom:6px;overflow-x:auto">
<summary style="cursor:pointer;font-weight:bold">Split-read view</summary>
<div style="color:#555;font-size:12px;margin-top:2px">click a row of the table; reads that span both breakpoints are drawn as one row, aligned parts coloured, thin line = read bases that fit neither gene</div>
<div id="splitReadSvg" style="margin-top:4px">no data for this event</div></details>
<details open id="readsDiagramBox" style="border:1px solid #ccc;padding:6px;margin-bottom:6px;overflow-x:auto">
<summary style="cursor:pointer;font-weight:bold">Supplementary reads diagram</summary>
<div style="color:#555;font-size:12px;margin-top:2px">reads aligned on the junction, grouped by orientation; gene strip schematic</div>
<div id="readsDiagramSvg" style="margin-top:4px"></div></details>
<details open id="fusionBox" style="border:1px solid #ccc;padding:6px;margin-bottom:6px;overflow-x:auto">
<summary style="cursor:pointer;font-weight:bold">Fusion protein view</summary>
<div style="color:#555;font-size:12px;margin-top:2px">5' partner on top; black = retained part; domains from UniProt</div>
<div id="fusionSvg" style="margin-top:4px"></div></details>
</div>
<script type="text/javascript">
(function () {
  const split = __SPLIT__, diag = __DIAG__, fus = __FUS__;
  function fill(boxId, svgId, svg) {
    const box = document.getElementById(boxId);
    if (box) { box.style.display = svg ? "" : "none"; }
    document.getElementById(svgId).innerHTML = svg || "";
  }
  function show(id) {
    document.getElementById("splitReadSvg").innerHTML = split[id] || "No split-read view for this event (e.g. single-locus insertion).";
    fill("readsDiagramBox", "readsDiagramSvg", diag[id]);
    fill("fusionBox", "fusionSvg", fus[id]);
  }
  const keys = Object.keys(split).concat(Object.keys(diag), Object.keys(fus));
  if (keys.length) { show(keys[0]); }
  document.addEventListener("click", function (e) {
    const row = e.target.closest ? e.target.closest("#tableSelectorDiv .tabulator-row") : null;
    if (!row) { return; }
    const cells = row.querySelectorAll(".tabulator-cell");
    for (const c of cells) {
      const t = c.innerText.trim();
      if (/^SV\\d+$/.test(t)) { show(t); return; }
    }
  });
})();
</script>
'''


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--html", required=True)
    ap.add_argument("--rows", required=True, help="*.top_events.rows.json from sv_merge_table.py")
    ap.add_argument("--svgs", default=None, help="JSON {event_id: svg} from sv_split_read_svg.py")
    ap.add_argument("--diagrams", default=None, help="JSON {event_id: svg} from sv_reads_diagram.py (shown below the split-read view)")
    ap.add_argument("--fusions", default=None, help="JSON {event_id: svg} from sv_fusion_figure.py (shown below the split-read view)")
    ap.add_argument("--cuts", default=None,
                    help="Cas9 cut-site BED: embedded completely in every IGV session (igv-reports would only keep "
                         "the features inside the ~1 kb event windows)")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    html = open(a.html).read()
    m = re.search(r"const tableJson = (\{.*?\})\s*\n", html)
    if not m:
        sys.exit("tableJson not found - igv-reports version not supported")
    old = json.loads(m.group(1))
    new = json.load(open(a.rows))
    name_i = old["headers"].index("Name")
    id_i = new["headers"].index("event_id")
    cols = new.get("html_columns") or new["headers"]
    sel = [new["headers"].index(c) for c in cols]
    by_id = {r[id_i]: [r[i] for i in sel] for r in new["rows"]}
    rows = []
    for r in old["rows"]:
        full = by_id.get(r[name_i])
        if full is None:
            sys.exit("event %s missing in rows json" % r[name_i])
        rows.append([r[0]] + full)
    table = {"headers": ["unique_id"] + cols, "rows": rows}
    # json.dumps escapes nothing dangerous for a <script> block except '</'
    payload = json.dumps(table).replace("</", "<\\/")
    html = html[: m.start(1)] + payload + html[m.end(1):]
    if a.cuts:
        lines = [l for l in open(a.cuts) if l.strip() and not l.startswith(("#", "track", "browser"))]
        uri = "data:application/gzip;base64," + base64.b64encode(gzip.compress("".join(lines).encode())).decode()
        ms = re.search(r"const sessionDictionary = (\{.*?\})\s*\n", html)
        if ms:
            sessions = json.loads(ms.group(1))
            n = 0
            for k, v in sessions.items():
                if not v.startswith("data:application/gzip;base64,"):
                    continue
                sess = json.loads(gzip.decompress(base64.b64decode(v.split(",", 1)[1])))
                for t in sess.get("tracks", []):
                    if t.get("name") == "Cas9 cuts":
                        t["url"] = uri
                        n += 1
                sessions[k] = "data:application/gzip;base64," + base64.b64encode(
                    gzip.compress(json.dumps(sess).encode())).decode()
            html = html[: ms.start(1)] + json.dumps(sessions) + html[ms.end(1):]
            sys.stderr.write("Cas9 cut track: %d session(s) now carry all %d cut sites\n" % (n, len(lines)))
        else:
            sys.stderr.write("sessionDictionary not found - cut track limited to the event windows\n")
    split = json.load(open(a.svgs)) if a.svgs else {}
    diag = json.load(open(a.diagrams)) if a.diagrams else {}
    fus = json.load(open(a.fusions)) if a.fusions else {}
    if split or diag or fus:
        esc = lambda d: json.dumps(d).replace("</", "<\\/")
        block = SPLIT_BLOCK.replace("__SPLIT__", esc(split)).replace("__DIAG__", esc(diag)).replace("__FUS__", esc(fus))
        marker = '<div id="igvContainer">'
        if marker in html:
            html = html.replace(marker, block + marker, 1)
        else:
            sys.stderr.write("igvContainer not found - split-read view not added\n")
    open(a.out, "w").write(html)


if __name__ == "__main__":
    main()
