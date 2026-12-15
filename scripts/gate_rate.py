"""Gate pass rate of an of3 pool: per-sample and per-compound admissibility.

The gate is the production rule, in that order: d_cat <= 11.83 A (a PROVEN zero
beyond it, dcat_bound_slack.py) and THEN full pb22. Per-COMPOUND admissibility
-- does ANY of the 10 samples clear both -- is the quantity the hybrid
composition rule keys on, so it is the headline; the per-sample rate sits
alongside because selection happens within a compound's pool.

Reference-free: no crystal truth is read, so this runs on the blinded 400.

  python scripts/gate_rate.py <dcat.csv> <pb.csv> "<label>"
"""
from __future__ import annotations

import csv
import sys

DCAT_CUT = 11.83


def read(dcat_csv: str, pb_csv: str):
    d = {}
    for r in csv.DictReader(open(dcat_csv, encoding="utf-8")):
        k = (r["name"], int(r["sample"]))
        try:
            d[k] = float(r["d_cat"])
        except (ValueError, KeyError):
            d[k] = None          # a missing d_cat is NOT a pass
    p = {}
    for r in csv.DictReader(open(pb_csv, encoding="utf-8")):
        p[(r["name"], int(r["sample"]))] = (r["pb22"] == "1", r["pb18"] == "1")
    assert set(d) == set(p), (
        "dcat and pb row sets differ: %d vs %d" % (len(d), len(p)))
    return d, p


def per_compound(dcat_csv: str, pb_csv: str) -> dict:
    d, p = read(dcat_csv, pb_csv)
    out: dict = {}
    for k, dc in sorted(d.items()):
        site = dc is not None and dc <= DCAT_CUT
        pb22 = p[k][0]
        c = out.setdefault(k[0], {"site": 0, "pb22": 0, "both": 0, "n": 0})
        c["n"] += 1
        c["site"] += site
        c["pb22"] += pb22
        c["both"] += site and pb22
    return out


def report(dcat_csv: str, pb_csv: str, label: str) -> dict:
    per_c = per_compound(dcat_csv, pb_csv)
    n = sum(v["n"] for v in per_c.values())
    nc = len(per_c)
    tot = {k: sum(v[k] for v in per_c.values()) for k in ("site", "pb22", "both")}
    adm = sum(1 for v in per_c.values() if v["both"])
    adm_site = sum(1 for v in per_c.values() if v["site"])
    print("%s  (%d samples over %d compounds)" % (label, n, nc))
    for key, name in (("site", "d_cat ok"), ("pb22", "pb22 ok "), ("both", "BOTH    ")):
        print("  per-sample  %s %4d/%d = %5.1f%%"
              % (name, tot[key], n, 100 * tot[key] / n))
    print("  per-compound admissible (>=1 sample passes both)  %d/%d = %5.1f%%"
          % (adm, nc, 100 * adm / nc))
    print("  per-compound on-site  (>=1 sample d_cat ok)       %d/%d = %5.1f%%"
          % (adm_site, nc, 100 * adm_site / nc))
    return per_c


if __name__ == "__main__":
    report(sys.argv[1], sys.argv[2],
           sys.argv[3] if len(sys.argv) > 3 else "pool")
