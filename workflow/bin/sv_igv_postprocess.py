#!/usr/bin/env python3
"""
Replace the small default table of an igv-reports HTML (created with --tabulator
from a BEDPE file whose name column is the event_id) by the full SV table, so
that the interactive table has the same filterable columns as the Excel sheet.
Clicking a row still loads the embedded IGV view, because only the cell
contents are exchanged, the unique_id column (link to the IGV session) is kept.
"""
import argparse
import json
import re
import sys


SPLIT_BLOCK = '''<div id="splitReadView" style="margin:8px 4px;border:1px solid #ccc;padding:6px;overflow-x:auto">
<b>Split-read view</b> (click a row of the table; reads that span both breakpoints are drawn as one row, aligned parts coloured, thin line = read bases that fit neither gene)
<div id="splitReadSvg" style="margin-top:4px">no data for this event</div></div>
<script type="text/javascript">
(function () {
  const svgs = %s;
  function show(id) { document.getElementById("splitReadSvg").innerHTML = svgs[id] || "No split-read view for this event (e.g. single-locus insertion)."; }
  const keys = Object.keys(svgs);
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
    if a.svgs:
        svgs = json.load(open(a.svgs))
        block = SPLIT_BLOCK % json.dumps(svgs).replace("</", "<\\/")
        marker = '<div id="igvContainer">'
        if marker in html:
            html = html.replace(marker, block + marker, 1)
        else:
            sys.stderr.write("igvContainer not found - split-read view not added\n")
    open(a.out, "w").write(html)


if __name__ == "__main__":
    main()
