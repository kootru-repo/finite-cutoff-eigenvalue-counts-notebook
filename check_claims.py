"""
Ledger check. Fails if
  - a claim owned by verify_deferred.py does not print [PASS] <ID>,
  - an owner script is missing or is not run by run_all.py,
  - a check in verify_deferred.py has no ledger entry,
  - CLAIMS.md differs from the table generated from claims.py.

Run: python check_claims.py          (check)
     python check_claims.py --write  (regenerate CLAIMS.md)
"""
import fnmatch
import os
import re
import subprocess
import sys

from claims import CLAIMS

HERE = os.path.dirname(os.path.abspath(__file__))


def table():
    lines = [
        "# Claims ledger",
        "",
        "Generated from `claims.py` by `python check_claims.py --write`; CI fails",
        "if this file is stale. The paper may cite a check by its ID.",
        "",
        "| ID | Result in the paper | What is checked | Script |",
        "|---|---|---|---|",
    ]
    for cid, owner, where, what in CLAIMS:
        lines.append("| `%s` | %s | %s | `%s` |" % (cid, where, what, owner))
    return "\n".join(lines) + "\n"


def main():
    path = os.path.join(HERE, "CLAIMS.md")
    if "--write" in sys.argv:
        with open(path, "w", encoding="utf-8", newline="\n") as f:
            f.write(table())
        print("wrote CLAIMS.md")
        return 0

    fails = []
    bad = set()
    ids = [c[0] for c in CLAIMS]
    if len(ids) != len(set(ids)):
        fails.append("duplicate claim IDs")

    with open(os.path.join(HERE, "run_all.py"), encoding="utf-8") as f:
        runner = f.read()
    for _, owner, _, _ in CLAIMS:
        if not os.path.isfile(os.path.join(HERE, owner)):
            fails.append("missing owner script %s" % owner)
            bad.add(owner)
        if owner.startswith("adversarial/"):
            # adversarial/run_all.py runs these three name patterns
            pats = ("verify_adversarial_*.py", "verify_substrate_*.py",
                    "verify_integrality_*.py")
            ran = ("adversarial" in runner and
                   any(fnmatch.fnmatch(os.path.basename(owner), p) for p in pats))
        else:
            ran = os.path.basename(owner) in runner
        if not ran and owner not in bad:
            fails.append("%s is not run by run_all.py" % owner)
            bad.add(owner)

    out = subprocess.run([sys.executable, "verify_deferred.py"], cwd=HERE,
                         capture_output=True, text=True).stdout
    passed = set(re.findall(r"^\[PASS\] (\S+)", out, re.M))
    emitted = set(re.findall(r"^\[(?:PASS|FAIL)\] (\S+)", out, re.M))
    own = {c[0] for c in CLAIMS if c[1] == "verify_deferred.py"}
    for cid in sorted(own - passed):
        fails.append("deferred claim %s did not pass" % cid)
    for cid in sorted(emitted - own):
        fails.append("check %s has no ledger entry" % cid)

    try:
        with open(path, encoding="utf-8") as f:
            current = f.read()
    except OSError:
        current = ""
    if current != table():
        fails.append("CLAIMS.md is stale (run: python check_claims.py --write)")

    for msg in fails:
        print("[FAIL] %s" % msg)
    n = len(CLAIMS)
    failing = {c[0] for c in CLAIMS if c[1] in bad} | (own - passed)
    print("%d / %d checks passed" % (n - len(failing), n))
    return 1 if fails else 0


if __name__ == "__main__":
    sys.exit(main())
