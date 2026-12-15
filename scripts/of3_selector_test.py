"""Test ligand-specific confidence selectors against `sample_ranking_score`.

Pre-registered in `data/cofold_prod/PREDICTION_of3_selector.md`. Zero GPU: the
poses and their success labels are already scored on disk; this only reads the
confidence JSONs OpenFold3 wrote beside each structure.

PRIMARY (declared on mechanism, before looking): chain_pair_iptm[(B, C)], the
NS3-ligand interface confidence. The protein fold is always right on this
target, so a global ranking score is near-blind to the thing that varies.

Usage:
  python scripts/of3_selector_test.py --samples bench_armC_samples \\
      --conf-root //wsl.localhost/Ubuntu<WSLHOME>/of3_work/armC_out
"""
from __future__ import annotations

import argparse
import collections
import csv
import json
import math
import pathlib
import sys

PROJECT = pathlib.Path(__file__).resolve().parent.parent
DATA = PROJECT / "data/cofold_prod"


def selectors() -> dict:
    """name -> f(conf dict) -> float, higher is better. None = unavailable."""
    def pair(d, key, field):
        v = d.get(field)
        if not isinstance(v, dict):
            return None
        # keys are stringified tuples, e.g. "(B, C)"
        for k in (key, key.replace(" ", "")):
            if k in v:
                return v[k]
        return None

    return {
        # the current rule, and the comparator
        "sample_ranking_score": lambda d: d.get("sample_ranking_score"),
        # PRIMARY
        "chain_pair_iptm(B,C)": lambda d: pair(d, "(B, C)", "chain_pair_iptm"),
        # secondaries, all declared in the pre-registration
        "chain_ptm[C]": lambda d: (d.get("chain_ptm") or {}).get("C"),
        "chain_pair_iptm(A,C)": lambda d: pair(d, "(A, C)", "chain_pair_iptm"),
        "bespoke_iptm(B,C)": lambda d: pair(d, "(B, C)", "bespoke_iptm"),
        "bespoke_iptm(A,C)": lambda d: pair(d, "(A, C)", "bespoke_iptm"),
        "iptm": lambda d: d.get("iptm"),
        "ptm": lambda d: d.get("ptm"),
        "avg_plddt": lambda d: d.get("avg_plddt"),
        "1-disorder": lambda d: (None if d.get("disorder") is None
                                 else 1.0 - d["disorder"]),
        "-gpde": lambda d: (None if d.get("gpde") is None else -d["gpde"]),
    }


def mcnemar_exact(b01: int, b10: int) -> float:
    """Two-sided exact McNemar. b01 = rule-only wins, b10 = comparator-only."""
    n = b01 + b10
    if n == 0:
        return 1.0
    k = min(b01, b10)
    tail = sum(math.comb(n, i) for i in range(k + 1)) / (2 ** n)
    return min(1.0, 2 * tail)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--samples", required=True,
                    help="stem under data/cofold_prod, e.g. bench_armC_samples")
    ap.add_argument("--conf-root", required=True,
                    help="directory holding <query>/seed_*/...json")
    args = ap.parse_args()

    rows = list(csv.DictReader(open(DATA / (args.samples + ".csv"),
                                    encoding="utf-8")))
    by = collections.defaultdict(dict)
    for r in rows:
        by[r["name"]][str(r["sample"])] = r
    print(f"{args.samples}: {len(by)} compounds, "
          f"{sorted({len(v) for v in by.values()})} samples each")

    root = pathlib.Path(args.conf_root)
    if not root.is_dir():
        print(f"ABORT: {root} is not a directory", file=sys.stderr)
        return 1

    # load every confidence file and key it by (query, sample)
    conf: dict = {}
    for p in root.rglob("*_confidences_aggregated.json"):
        stem = p.name.replace("_confidences_aggregated.json", "")
        # <query>_seed_<n>_sample_<k>
        if "_sample_" not in stem:
            continue
        head, k = stem.rsplit("_sample_", 1)
        query = head.rsplit("_seed_", 1)[0]
        try:
            conf[(query, k)] = json.loads(p.read_text(encoding="utf-8"))
        except json.JSONDecodeError:
            print(f"  WARN unreadable {p.name}", file=sys.stderr)
    print(f"confidence files read: {len(conf)}")

    missing = [(n, s) for n in by for s in by[n] if (n, s) not in conf]
    if missing:
        print(f"ABORT: {len(missing)} scored samples have no confidence file, "
              f"e.g. {missing[:3]}", file=sys.stderr)
        return 1

    sels = selectors()
    # availability check first -- a selector that is None anywhere is dropped,
    # because an argmax over partial data is not the rule it claims to be
    usable = []
    for name, fn in sels.items():
        vals = [fn(conf[(n, s)]) for n in by for s in by[n]]
        if any(v is None for v in vals):
            print(f"  dropped {name}: missing for "
                  f"{sum(1 for v in vals if v is None)} samples")
        else:
            usable.append(name)

    def picked(name):
        out = {}
        for n in by:
            best = max(by[n], key=lambda s: sels[name](conf[(n, s)]))
            out[n] = int(by[n][best]["success"] == "1")
        return out

    base = picked("sample_ranking_score")
    oracle = {n: int(any(r["success"] == "1" for r in by[n].values()))
              for n in by}
    nq = len(by)
    print()
    print(f"{'selector':24s} {'hits':>9s} {'vs current':>11s} "
          f"{'disc(+/-)':>11s} {'McNemar p':>10s}")
    print("-" * 70)
    print(f"{'ORACLE best-of-N':24s} {sum(oracle.values()):>4d}/{nq:<4d} "
          f"{'(ceiling)':>11s}")
    results = []
    for name in usable:
        got = picked(name)
        b01 = sum(1 for n in by if got[n] and not base[n])
        b10 = sum(1 for n in by if base[n] and not got[n])
        p = mcnemar_exact(b01, b10)
        d = sum(got.values()) - sum(base.values())
        results.append((name, sum(got.values()), d, b01, b10, p))
    for name, hits, d, b01, b10, p in results:
        tag = "  <-- PRIMARY" if name == "chain_pair_iptm(B,C)" else (
            "  (current)" if name == "sample_ranking_score" else "")
        print(f"{name:24s} {hits:>4d}/{nq:<4d} {d:>+10d} "
              f"{str(b01) + '/' + str(b10):>11s} {p:>10.4f}{tag}")

    prim = next((r for r in results if r[0] == "chain_pair_iptm(B,C)"), None)
    if prim:
        print()
        print(f"S1 primary beats current      : "
              f"{'YES' if prim[2] > 0 else 'NO'} ({prim[2]:+d} compounds)")
        print(f"S2 primary gains >= +5        : "
              f"{'YES' if prim[2] >= 5 else 'NO'}")
        best = max(results, key=lambda r: r[1])
        print(f"S3 no selector reaches oracle : "
              f"{'YES' if best[1] < sum(oracle.values()) else 'NO'} "
              f"(best {best[0]} at {best[1]}/{nq}, oracle "
              f"{sum(oracle.values())}/{nq})")
        print()
        print(f"DECISION: adopt primary = "
              f"{'YES' if (prim[2] > 0 and prim[2] >= 5) else 'NO'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
