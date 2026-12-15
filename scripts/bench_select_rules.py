"""Replay every blind-implementable selection rule against real BiSyRMSD.

The shipped submission moved 118 of 400 poses off the confidence argmax, 89 of
them "pb22-preferring". PLAN.md 7z showed the backend does not score that
bracket. So the question is whether those trades cost accuracy on BiSyRMSD,
the only gate that binds.

Every rule here is computable on a BLINDED compound: confidence and PoseBusters
need no reference, and d_cat needs no superposition. Boltz emits samples sorted
by confidence, so sample 0 IS the confidence argmax in all 149 queries
(verified) -- "rank 0" and "confidence argmax" are the same baseline.

  --structure-only   print only how many queries each rule MOVES (the
                     power-determining quantity) and no success rates, so the
                     bands can be pre-registered without seeing the effect.

Usage:
  python scripts/bench_select_rules.py --structure-only
  python scripts/bench_select_rules.py
"""
from __future__ import annotations

import argparse
import csv
import math
import pathlib
import random
import statistics
import sys

PROJECT = pathlib.Path(__file__).resolve().parent.parent
D = PROJECT / "data/cofold_prod"
PB = D / "bench_pb_pool.csv"
SCORES = D / "bench_oracle_AD150.csv"
D_CAT_OFF = 12.0


def two_sided_binom(k: int, n: int) -> float:
    if n == 0:
        return 1.0
    return min(1.0, 2 * sum(math.comb(n, i)
                            for i in range(k + 1)) / 2 ** n)


# ---------------------------------------------------------------- rules ----
# each takes the compound's sample list (sorted by sample index) and returns
# the chosen sample dict. All ties break on confidence, then sample index.
def _bestconf(c):
    return max(c, key=lambda x: (x["confidence"], -x["sample"]))


def r_conf(c):                                   # baseline
    return _bestconf(c)


def r_pb18(c):
    ok = [x for x in c if x["pb18"]]
    return _bestconf(ok) if ok else _bestconf(c)


def r_pb18_pb22(c):                              # the SHIPPED rule
    ok = [x for x in c if x["pb18"]]
    if not ok:
        return _bestconf(c)
    better = [x for x in ok if x["pb22"]]
    return _bestconf(better or ok)


def r_site(c):
    ok = [x for x in c if x["d_cat"] is not None and x["d_cat"] <= D_CAT_OFF]
    return _bestconf(ok) if ok else _bestconf(c)


def r_pb18_site(c):
    ok = [x for x in c if x["pb18"] and x["d_cat"] is not None
          and x["d_cat"] <= D_CAT_OFF]
    if ok:
        return _bestconf(ok)
    return r_pb18(c)


def r_anti_pb22(c):
    """ABLATION: prefer pb22-FAILING. If pb22-preferring helps, this must hurt."""
    ok = [x for x in c if x["pb18"]]
    if not ok:
        return _bestconf(c)
    worse = [x for x in ok if not x["pb22"]]
    return _bestconf(worse or ok)


RULES = [
    ("conf (baseline = rank 0)", r_conf),
    ("pb18 + conf", r_pb18),
    ("pb18 + pb22 + conf  [SHIPPED]", r_pb18_pb22),
    ("site + conf", r_site),
    ("pb18 + site + conf", r_pb18_site),
    ("ABLATION anti-pb22 + conf", r_anti_pb22),
]


def load():
    pbrows = list(csv.DictReader(open(PB, encoding="utf-8")))
    sc = {}
    for r in csv.DictReader(open(SCORES, encoding="utf-8")):
        if r["arm"] != "A":
            continue
        sc[(r["name"], int(r["sample"]))] = {
            "rmsd": None if r["BiSyRMSD"] == "" else float(r["BiSyRMSD"]),
            "success": int(r["success"]),
        }
    comp: dict[str, list] = {}
    for r in pbrows:
        key = (r["name"], int(r["sample"]))
        s = sc.get(key)
        if s is None or r["confidence"] == "":
            continue
        comp.setdefault(r["name"], []).append({
            "sample": int(r["sample"]),
            "confidence": float(r["confidence"]),
            "pb18": int(r["pb18"]), "pb22": int(r["pb22"]),
            "d_cat": None if r["d_cat"] == "" else float(r["d_cat"]),
            "rmsd": s["rmsd"], "success": s["success"],
        })
    return {k: sorted(v, key=lambda x: x["sample"])
            for k, v in comp.items() if v}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--structure-only", action="store_true")
    args = ap.parse_args()

    if not PB.exists():
        print(f"ABORT: {PB} missing -- run bench_pb_pool.py first",
              file=sys.stderr)
        return 1
    comp = load()
    names = sorted(comp)
    print(f"queries with both PB and a score: {len(names)}")

    picks = {lab: {n: fn(comp[n]) for n in names} for lab, fn in RULES}
    base = picks["conf (baseline = rank 0)"]

    # -------- structure: how many queries does each rule MOVE? --------
    print(f"\n{'rule':34} {'moves off argmax':>17}")
    for lab, _ in RULES:
        mv = sum(1 for n in names if picks[lab][n]["sample"]
                 != base[n]["sample"])
        print(f"  {lab:32} {mv:>10} / {len(names)}")
    if args.structure_only:
        print("\nThe move count bounds the discordance and therefore the")
        print("power. Pre-register against it before reading any success")
        print("rate. No effect printed.")
        return 0

    # -------- scored readout --------
    oracle = sum(1 for n in names
                 if any(x["success"] for x in comp[n]))
    print(f"\n{'rule':34} {'success':>9} {'rate':>7} {'med RMSD':>9} "
          f"{'moved':>6}")
    res = {}
    for lab, _ in RULES:
        k = sum(picks[lab][n]["success"] for n in names)
        rm = [picks[lab][n]["rmsd"] for n in names
              if picks[lab][n]["rmsd"] is not None]
        mv = sum(1 for n in names if picks[lab][n]["sample"]
                 != base[n]["sample"])
        res[lab] = k
        print(f"  {lab:32} {k:>4}/{len(names)} {100*k/len(names):6.1f} % "
              f"{statistics.median(rm):8.2f} {mv:>6}")
    print(f"  {'ORACLE best-of-5 (ceiling)':32} {oracle:>4}/{len(names)} "
          f"{100*oracle/len(names):6.1f} %")

    # -------- paired tests against the baseline --------
    print("\n=== paired against conf baseline (exact McNemar) ===")
    for lab, _ in RULES[1:]:
        b01 = sum(1 for n in names
                  if picks[lab][n]["success"] and not base[n]["success"])
        b10 = sum(1 for n in names
                  if base[n]["success"] and not picks[lab][n]["success"])
        m = b01 + b10
        eff = 100 * (res[lab] - res["conf (baseline = rank 0)"]) / len(names)
        print(f"  {lab:32} {eff:+6.1f} pp   discordant {m:>3} "
              f"(rule {b01}, base {b10})   p = "
              f"{two_sided_binom(min(b01, b10), m):.4f}")

    # -------- random-swap ablation: is ANY change as good? --------
    print("\n=== random-swap ablation (same number of moves as SHIPPED) ===")
    shipped = "pb18 + pb22 + conf  [SHIPPED]"
    nmv = sum(1 for n in names
              if picks[shipped][n]["sample"] != base[n]["sample"])
    rates = []
    for seed in range(200):
        rng = random.Random(seed)
        movers = rng.sample(names, nmv)
        k = 0
        for n in names:
            if n in movers:
                alt = [x for x in comp[n] if x["sample"] != base[n]["sample"]]
                k += rng.choice(alt)["success"] if alt else base[n]["success"]
            else:
                k += base[n]["success"]
        rates.append(100 * k / len(names))
    rates.sort()
    print(f"  moving {nmv} random queries to a random other sample:")
    print(f"    mean {statistics.fmean(rates):.1f} %   "
          f"2.5th pct {rates[4]:.1f} %   97.5th pct {rates[194]:.1f} %")
    print(f"  SHIPPED rule: {100*res[shipped]/len(names):.1f} %   "
          f"baseline: {100*res['conf (baseline = rank 0)']/len(names):.1f} %")
    print("  ^ a rule must beat the random-swap band to be doing anything")
    return 0


if __name__ == "__main__":
    sys.exit(main())
