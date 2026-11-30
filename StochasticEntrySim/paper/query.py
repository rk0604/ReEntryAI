"""
paper/query.py

Look numbers up in the registry (paper/ledger/numbers.csv) with everything a quote needs: value, interval, status,
source file, row filter, computation, code commit, when it was read, and notes. Run from StochasticEntrySim/:

    python -m paper.query v5.G5                 the ID, and its variants (v5.G5.clustered, v5.G5.t)
    python -m paper.query "J-r0_nojepa" -n 40   IDs containing the text (case-insensitive)
    python -m paper.query --label "target 0"    search the labels instead of the IDs
    python -m paper.query --re "^v5\\.T16\\."    a regular expression on the IDs
    python -m paper.query --status pending      every pending number

It reads only the registry; check freshness first (python -m paper.refresh --check).
"""

from __future__ import annotations

import argparse
import json
import re
import sys
from pathlib import Path

import pandas as pd

PAPER = Path(__file__).resolve().parent
NUMBERS = PAPER / "ledger" / "numbers.csv"
SNAP = PAPER / "ledger" / "snapshot.json"


def show(r: pd.Series) -> str:
    ci = str(r["display_ci"]) if str(r["display_ci"]) not in ("", "nan") else ""
    unit = "" if str(r["unit"]) in ("nan", "text") else f" {r['unit']}"
    lines = [f"{r['id']} = {r['display']}{unit} {ci}".rstrip() + f"   [{r['status']}]"]
    for k, lab in (("label", "what"), ("verdict", "verdict"), ("ci_method", "interval"), ("p", "p"),
                   ("p_holm", "p (Holm)"), ("n", "n"), ("source_file", "source"), ("source_filter", "filter"),
                   ("computation", "computation"), ("code_commit", "code commit"),
                   ("source_time_utc", "source written (UTC)"), ("read_utc", "read (UTC)"), ("note", "note")):
        v = r.get(k)
        if str(v) not in ("", "nan", "None"):
            lines.append(f"    {lab}: {v}")
    return "\n".join(lines)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description="Look numbers up in paper/ledger/numbers.csv")
    ap.add_argument("text", nargs="?", help="an ID, or text the IDs contain")
    ap.add_argument("--label", help="text the labels contain")
    ap.add_argument("--re", dest="rx", help="a regular expression on the IDs")
    ap.add_argument("--status", choices=("final", "official", "provisional", "pending"))
    ap.add_argument("-n", type=int, default=20, help="most rows to print (default 20)")
    a = ap.parse_args(argv)
    if not NUMBERS.exists():
        print("no registry yet: run python -m paper.refresh")
        return 1
    d = pd.read_csv(NUMBERS, low_memory=False)
    m = pd.Series(True, index=d.index)
    if a.text:
        exact = d.id == a.text
        m &= (exact | d.id.str.startswith(a.text + ".")) if exact.any() else d.id.str.contains(
            a.text, case=False, regex=False)
    if a.label:
        m &= d.label.astype(str).str.contains(a.label, case=False, regex=False)
    if a.rx:
        m &= d.id.str.contains(re.compile(a.rx))
    if a.status:
        m &= d.status == a.status
    hit = d[m]
    try:
        s = json.loads(SNAP.read_text(encoding="utf-8"))
        print(f"snapshot {s['snapshot_local']} ({s['snapshot_utc']}); check freshness: python -m paper.refresh --check")
    except (OSError, ValueError):
        pass
    print(f"{len(hit)} of {len(d):,} numbers match" + (f"; the first {a.n}" if len(hit) > a.n else "") + "\n")
    for _, r in hit.head(a.n).iterrows():
        print(show(r) + "\n")
    return 0 if len(hit) else 1


if __name__ == "__main__":
    sys.exit(main())
