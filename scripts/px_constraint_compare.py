"""Paired comparison of Protenix constraint-probe arms (bench150, one scorer).

Reads data/cofold_prod/bench_armPX<ARM>_samples.csv (written by of3_score.py).
Success per query = confidence-argmax sample has BiSyRMSD < 1.5 AND lDDT-PLI
> 0.8. Reports exact two-sided McNemar for each requested pair, plus the
no-analogue stratum (B2 == B1 by construction) and the oracle.

Usage: python scripts/px_constraint_compare.py B2 B0 [B1 ...]
"""
from __future__ import annotations

import csv
import math
import pathlib
import sys

PROJECT = pathlib.Path(__file__).resolve().parent.parent
OUT = PROJECT / "data/cofold_prod"
AUD = PROJECT / "data/px_constraint/px_bench_audit.csv"


def mcnemar(b01, b10):
    m = b01 + b10
    if m == 0:
        return 1.0
    tail = sum(math.comb(m, i) for i in range(min(b01, b10) + 1))
    return min(1.0, 2 * tail / 2 ** m)


def load(arm):
    p = OUT / f"bench_armPX{arm}_samples.csv"
    rows = list(csv.DictReader(open(p, encoding="utf-8")))
    by = {}
    for r in rows:
        by.setdefault(r["name"], []).append(r)
    return by, list(rows[0].keys())


def flag(r, cols):
    for k in ("success", "hit", "ok"):
        if k in cols:
            return str(r[k]).lower() in ("1", "true", "1.0")
    raise SystemExit(f"no success column in {cols}")


def per_query(arm):
    by, cols = load(arm)
    pick, orc = {}, {}
    for n, rs in by.items():
        def conf(r):
            try:
                return float(r["confidence"])
            except Exception:
                return -1e9
        best = max(rs, key=conf)
        pick[n] = flag(best, cols)
        orc[n] = any(flag(r, cols) for r in rs)
    return pick, orc


def main():
    arms = sys.argv[1:]
    if len(arms) < 2:
        raise SystemExit(__doc__)
    data = {a: per_query(a) for a in arms}
    names = sorted(data[arms[0]][0])
    for a in arms:
        assert sorted(data[a][0]) == names, f"{a}: query set differs"
    noan = set()
    for r in csv.DictReader(open(AUD, encoding="utf-8")):
        if r["tag"] == "B2_RES" and int(r["n_or_msg"]) == 0:
            noan.add(r["name"])
    print(f"n = {len(names)}  (no-analogue stratum: {len(noan & set(names))})")
    for a in arms:
        p, o = data[a]
        print(f"  {a}: argmax {sum(p.values())}/{len(names)} "
              f"= {100*sum(p.values())/len(names):.1f} %   "
              f"oracle {sum(o.values())}/{len(names)}")
    base = arms[1]
    for a, b in [(arms[0], arms[i]) for i in range(1, len(arms))] + \
                ([(arms[1], arms[2])] if len(arms) > 2 else []):
        for label, idx, sel in (("argmax", 0, names),
                                ("oracle", 1, names),
                                ("argmax, has-analogue only", 0,
                                 [n for n in names if n not in noan]),
                                ("argmax, no-analogue only", 0,
                                 [n for n in names if n in noan])):
            pa, pb = data[a][idx], data[b][idx]
            b01 = sum(1 for n in sel if pa[n] and not pb[n])
            b10 = sum(1 for n in sel if pb[n] and not pa[n])
            d = (sum(pa[n] for n in sel) - sum(pb[n] for n in sel)) / len(sel)
            print(f"{a} - {b} [{label}, n={len(sel)}]: {100*d:+.1f} pp  "
                  f"{a}-only {b01}  {b}-only {b10}  "
                  f"McNemar p = {mcnemar(b01, b10):.4f}")


if __name__ == "__main__":
    main()
