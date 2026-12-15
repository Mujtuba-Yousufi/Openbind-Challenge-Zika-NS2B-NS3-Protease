"""Does chirality correctness predict BiSyRMSD? Pre-registered readout.

Bands and design fixed in data/cofold_prod/PREDICTION_chirality_rmsd.md
BEFORE this join was run. PRIMARY is the sign test on within-compound RMSD
differences over the 14 mixed compounds; the binary McNemar design cannot
reach p < 0.05 at this discordance and is reported only.

Usage:
  python scripts/bench_chirality_effect.py
"""
from __future__ import annotations

import csv
import math
import pathlib
import statistics
import sys

PROJECT = pathlib.Path(__file__).resolve().parent.parent
D = PROJECT / "data/cofold_prod"
CHIR = D / "bench_chirality_pool.csv"
SCORES = D / "bench_oracle_AD150.csv"
RMSD_CUT, PLI_CUT = 1.5, 0.8


def two_sided_binom(k: int, n: int) -> float:
    if n == 0:
        return 1.0
    return min(1.0, 2 * sum(math.comb(n, i)
                            for i in range(k + 1)) / 2 ** n)


def main() -> int:
    chir = {}
    for r in csv.DictReader(open(CHIR, encoding="utf-8")):
        if r["chiral_ok"] != "":
            chir[(r["name"], int(r["sample"]))] = int(r["chiral_ok"])

    sc = {}
    for r in csv.DictReader(open(SCORES, encoding="utf-8")):
        if r["arm"] != "A":          # Boltz-2, the submission engine
            continue
        key = (r["name"], int(r["sample"]))
        sc[key] = {
            "rmsd": None if r["BiSyRMSD"] == "" else float(r["BiSyRMSD"]),
            "success": int(r["success"]),
            "conf": None if r["confidence"] == "" else float(r["confidence"]),
        }

    # group by compound, splitting samples on chirality
    comp: dict[str, dict[str, list]] = {}
    for (name, s), ok in chir.items():
        row = sc.get((name, s))
        if row is None or row["rmsd"] is None:
            continue
        comp.setdefault(name, {"ok": [], "bad": []})
        comp[name]["ok" if ok else "bad"].append({**row, "sample": s})

    mixed = {k: v for k, v in comp.items() if v["ok"] and v["bad"]}
    only_ok = [k for k, v in comp.items() if v["ok"] and not v["bad"]]
    only_bad = [k for k, v in comp.items() if v["bad"] and not v["ok"]]
    print(f"compounds with scoreable samples on BOTH sides (mixed): "
          f"{len(mixed)}")
    print(f"  chirality-correct only: {len(only_ok)}   "
          f"chirality-wrong only: {len(only_bad)}")

    # ---------------- PRIMARY: sign test on within-compound means ----------
    diffs = []
    print(f"\n{'compound':22} {'n_ok':>4} {'n_bad':>5} "
          f"{'mean ok':>8} {'mean bad':>9} {'delta':>8}")
    for name in sorted(mixed):
        v = mixed[name]
        mo = statistics.fmean(x["rmsd"] for x in v["ok"])
        mb = statistics.fmean(x["rmsd"] for x in v["bad"])
        diffs.append((name, mb - mo))
        print(f"  {name:20} {len(v['ok']):>4} {len(v['bad']):>5} "
              f"{mo:8.2f} {mb:9.2f} {mb-mo:+8.2f}")

    n = len(diffs)
    better = sum(1 for _, d in diffs if d > 0)    # wrong worse => correct better
    worse = sum(1 for _, d in diffs if d < 0)
    ties = n - better - worse
    med = statistics.median(d for _, d in diffs) if diffs else float("nan")
    p = two_sided_binom(min(better, worse), better + worse)
    print(f"\n=== PRIMARY: sign test, n = {n} mixed compounds ===")
    print(f"  chirality-correct samples have LOWER mean RMSD in "
          f"{better}/{better+worse} compounds (ties {ties})")
    print(f"  median within-compound delta (wrong - correct): {med:+.2f} A")
    print(f"  exact two-sided sign test p = {p:.4f}")

    # ---------------- SECONDARY (underpowered by design) -------------------
    b01 = b10 = 0
    for name in sorted(mixed):
        v = mixed[name]
        so = max(x["success"] for x in v["ok"])
        sb = max(x["success"] for x in v["bad"])
        if so and not sb:
            b01 += 1
        elif sb and not so:
            b10 += 1
    m = b01 + b10
    print(f"\n=== SECONDARY (cannot decide): binary BiSyRMSD<{RMSD_CUT} ===")
    print(f"  discordant {m} (correct-only passes {b01}, wrong-only {b10})"
          f"   exact McNemar p = {two_sided_binom(min(b01, b10), m):.4f}")
    print(f"  best p achievable at m = {m}: "
          f"{two_sided_binom(0, m):.4f}")

    # ---------------- DESCRIPTIVE ONLY: between-compound --------------------
    def pool_med(keys):
        v = [x["rmsd"] for k in keys for x in
             (comp[k]["ok"] + comp[k]["bad"])]
        return statistics.median(v) if v else float("nan")
    print(f"\n=== DESCRIPTIVE ONLY (confounded by difficulty) ===")
    print(f"  always-correct compounds (n={len(only_ok)}): "
          f"median RMSD {pool_med(only_ok):.2f} A")
    print(f"  always-wrong compounds   (n={len(only_bad)}): "
          f"median RMSD {pool_med(only_bad):.2f} A")
    print("  ^ not evidence: hard compounds may get chirality wrong BECAUSE "
          "they are hard")

    # ---------------- read against the declared bands ----------------------
    print("\n" + "=" * 66)
    print("PRE-REGISTERED BANDS (PREDICTION_chirality_rmsd.md)")
    print("=" * 66)
    checks = [
        (f"sign split {better}:{worse} in band 7:7..12:2",
         7 <= better <= 12),
        (f"median delta {med:+.2f} A in band -0.1..+0.8",
         -0.1 <= med <= 0.8),
        (f"discordant {m} in band 3..7", 3 <= m <= 7),
    ]
    for label, ok in checks:
        print(f"  [{'HIT ' if ok else 'MISS'}] {label}")
    print("\nDECISION, by the rule fixed in advance:")
    if p < 0.05 and med >= 0.3:
        print("  p < 0.05 and median delta >= +0.3 A -> chirality IS a real "
              "selection signal. Build and oracle-bound a chirality rule.")
    elif p < 0.05:
        print(f"  p < 0.05 but median delta {med:+.2f} A < +0.3 A -> real but "
              "too small to act on. Record and close.")
    elif better < worse:
        print("  chirality-correct samples are WORSE -> record the reversal "
              "and close.")
    else:
        print(f"  p = {p:.4f} >= 0.05 -> NOT RESOLVABLE at n = {n}. "
              "Close the chirality line.")
        print("  [!] Do NOT extend the sample to chase this; that is the "
              "PLAN.md §7y error.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
