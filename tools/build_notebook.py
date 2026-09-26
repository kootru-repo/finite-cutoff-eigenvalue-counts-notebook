"""Maintenance: add the claims-ledger section to reproduce.ipynb and point the
setup cell at this repository. Idempotent. Run from the repository root."""
import json

NB = "reproduce.ipynb"
REPO = "finite-cutoff-eigenvalue-counts-notebook"

LEDGER_MD = """## Claims ledger

The paper states some computations briefly and cites them here by ID (see
`CLAIMS.md`). This cell runs `verify_deferred.py`, which recomputes each
claim it owns from the lattice, and lists every ledger entry with its
status. Entries owned by another script are checked in the full suite
below."""

LEDGER_CODE = r'''import re, subprocess, sys
from IPython.display import display, HTML
from claims import CLAIMS
out = subprocess.run([sys.executable, "verify_deferred.py"],
                     capture_output=True, text=True).stdout
status = {cid: st for st, cid in re.findall(r"^\[(PASS|FAIL)\] (\S+)", out, re.M)}
detail = {m.group(2): m.group(3) for m in
          re.finditer(r"^\[(PASS|FAIL)\] (\S+)\s+(.*)$", out, re.M)}
FONT = "font-family:system-ui,-apple-system,Segoe UI,sans-serif"
mono = "font-family:ui-monospace,SFMono-Regular,Menlo,monospace;"
th = "text-align:left;padding:7px 10px;color:#ffffff;background:#1f2937;"
h = ['<table style="border-collapse:collapse;max-width:940px;%s;font-size:13px;'
     'background:#ffffff">' % FONT,
     '<tr><th style="%s">ID</th><th style="%s">Result in the paper</th>'
     '<th style="%s">Recomputed here</th><th style="%s">&nbsp;</th></tr>'
     % (th, th, th, th)]
bad = 0
for i, (cid, owner, where, what) in enumerate(CLAIMS):
    bg = "#f8fafc" if i % 2 else "#ffffff"
    cell = "padding:7px 10px;vertical-align:top;border-top:1px solid #e5e7eb;background:%s;" % bg
    if owner == "verify_deferred.py":
        ok = status.get(cid) == "PASS"
        bad += not ok
        comp, mk = detail.get(cid, "missing"), ("&#10003;" if ok else "&#10007;")
        mbg = "#dcfce7" if ok else "#fee2e2"
    else:
        comp, mk, mbg = "%s (full suite below)" % owner, "&#8594;", "#e0e7ff"
    h.append('<tr><td style="%s%scolor:#0f172a">%s</td>'
             '<td style="%scolor:#475569">%s<div style="color:#0f172a;margin-top:3px">%s</div></td>'
             '<td style="%s%scolor:#1d4ed8">%s</td>'
             '<td style="padding:7px 10px;text-align:center;border-top:1px solid #e5e7eb;'
             'background:%s">%s</td></tr>'
             % (cell, mono, cid, cell, where, what, cell, mono, comp, mbg, mk))
h.append("</table>")
display(HTML("".join(h)))
assert bad == 0, "a deferred claim failed"
'''


def src(text):
    lines = text.split("\n")
    return [l + "\n" for l in lines[:-1]] + [lines[-1]]


nb = json.load(open(NB, encoding="utf-8"))
cells = nb["cells"]
for c in cells:
    s = "".join(c["source"])
    s = s.replace("The integer at the centre", "The integer at the center")
    c["source"] = src(s)
if not any("## Claims ledger" in "".join(c["source"]) for c in cells):
    at = next(i for i, c in enumerate(cells)
              if "".join(c["source"]).startswith("## Full verification suite"))
    cells[at:at] = [
        {"cell_type": "markdown", "metadata": {}, "source": src(LEDGER_MD)},
        {"cell_type": "code", "execution_count": None, "metadata": {},
         "outputs": [], "source": src(LEDGER_CODE)},
    ]
json.dump(nb, open(NB, "w", encoding="utf-8", newline="\n"), indent=1,
          ensure_ascii=False)
open(NB, "a", encoding="utf-8", newline="\n").write("\n")
print("notebook updated:", len(cells), "cells")
