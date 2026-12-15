"""Rebuild the submission with PoseBusters-filter then confidence-rank.

PLAN.md 6 records the baselines' selection rule as "PoseBusters-filter,
confidence-rank". Taking `model_0` implemented only the confidence half. This
adds the filter.

## Why the rule has to be built around the unknown backend config

Which PoseBusters configuration the challenge gates on is not public (18-check
or 22-check; they differ by ~8 pp here). That makes the obvious rule unsafe:

* **Filter on pb22** -- if the backend actually gates on 18 checks, this swaps
  out poses that would have *passed*, for a different pose of unknown accuracy.
  That can lose points.
* **Filter on pb18** -- safe under both. It only ever replaces a pose that
  fails pb18, and pb22 is a subset of pb18, so such a pose scores zero under
  either backend. Replacing a certain zero cannot lose points.

So the shipped rule filters on **pb18 only**:

  RULE A   if any sample passes pb18: take the highest-confidence pb18 passer,
           else keep model_0 (nothing better exists in the pool).

Note rank 0 is the global confidence argmax in all 400 cases, so whenever
rank 0 passes pb18 Rule A returns rank 0 unchanged. **The pose changes only for
compounds that were scoring zero.**

  RULE A+  same, but when rank 0 FAILS pb18, break ties toward samples that
           also pass pb22. Still only ever touches zero-scoring compounds, so
           still non-negative, and it picks up free 22-check passes.

A+ is what gets written. Both are reported.

## What this does NOT establish

It raises the measurable *ceiling*, not the success rate. BiSyRMSD and
lDDT-PLI remain unmeasurable on blinded compounds, and a PB-passing pose can
still be in the wrong place. Do not read 92 % as a predicted score.

Usage:
  python scripts/rebuild_submission_pbfilter.py [--write]
"""
from __future__ import annotations

import argparse
import collections
import csv
import pathlib
import shutil
import sys

PROJECT = pathlib.Path(__file__).resolve().parent.parent
PRED = pathlib.Path(
    "<WINHOME>/boltz_prod/out/boltz_results_inputs/predictions"
)
OUT = PROJECT / "data/cofold_prod"
POOL = OUT / "cofold_pool_posebusters.csv"
SUB = OUT / "submission"


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--write", action="store_true",
                    help="actually overwrite the submission PDBs")
    args = ap.parse_args()

    rows = list(csv.DictReader(open(POOL, encoding="utf-8")))
    by: dict[str, list[dict]] = collections.defaultdict(list)
    for r in rows:
        r["sample"] = int(r["sample"])
        r["pb18"] = int(r["pb18"])
        r["pb22"] = int(r["pb22"])
        r["confidence"] = float(r["confidence"])
        by[r["name"]].append(r)
    for v in by.values():
        v.sort(key=lambda r: r["sample"])

    n = len(by)
    print(f"{n} compounds, {len(rows)} samples")

    # sanity: rank 0 must be the confidence argmax, or Rule A's "keeps rank 0
    # whenever rank 0 passes" claim is not true by construction
    not_argmax = [
        k for k, v in by.items()
        if max(range(len(v)), key=lambda i: v[i]["confidence"]) != 0
    ]
    print(f"rank 0 is confidence argmax: {n - len(not_argmax)}/{n}")
    if not_argmax:
        print(f"  WARNING: {len(not_argmax)} exceptions, e.g. {not_argmax[:5]}")

    def rule_a(v):
        ok = [r for r in v if r["pb18"]]
        if not ok:
            return v[0], "no pb18 passer, kept rank 0"
        pick = max(ok, key=lambda r: r["confidence"])
        return pick, ("kept rank 0" if pick["sample"] == 0
                      else f"swapped to sample {pick['sample']}")

    def rule_a_plus(v):
        if v[0]["pb18"]:
            return v[0], "rank 0 passes pb18, untouched"
        ok = [r for r in v if r["pb18"]]
        if not ok:
            return v[0], "no pb18 passer, kept rank 0"
        best22 = [r for r in ok if r["pb22"]]
        pool = best22 if best22 else ok
        pick = max(pool, key=lambda r: r["confidence"])
        tag = "swapped (pb22-preferring)" if best22 else "swapped (pb18 only)"
        return pick, f"{tag} to sample {pick['sample']}"

    stats = {}
    for label, rule in (("rank 0 only", lambda v: (v[0], "")),
                        ("RULE A", rule_a),
                        ("RULE A+", rule_a_plus)):
        picks = {k: rule(v)[0] for k, v in by.items()}
        p18 = sum(p["pb18"] for p in picks.values())
        p22 = sum(p["pb22"] for p in picks.values())
        moved = sum(1 for k, p in picks.items() if p["sample"] != 0)
        stats[label] = (p18, p22, moved, picks)

    print(f"\n{'rule':16s} {'pb18':>14s} {'pb22':>14s} {'poses moved':>12s}")
    for label in ("rank 0 only", "RULE A", "RULE A+"):
        p18, p22, moved, _ = stats[label]
        print(f"{label:16s} {p18:4d}/{n} {100*p18/n:6.1f}% "
              f"{p22:4d}/{n} {100*p22/n:6.1f}% {moved:12d}")

    # the non-negativity audit: every moved pose must have had a FAILING rank 0
    _, _, _, picks = stats["RULE A+"]
    moved = [k for k, p in picks.items() if p["sample"] != 0]
    unsafe = [k for k in moved if by[k][0]["pb18"] == 1]
    print(f"\nnon-negativity audit (RULE A+):")
    print(f"  poses moved                       : {len(moved)}")
    print(f"  of those, rank 0 had PASSED pb18  : {len(unsafe)}  "
          f"(must be 0)")
    if unsafe:
        print(f"  UNSAFE: {unsafe[:10]}")
        return 1

    stuck = [k for k, v in by.items() if not any(r["pb18"] for r in v)]
    print(f"\nirreducible: {len(stuck)} compounds have NO pb18-passing sample")
    print(f"  these are the only ones a clash repair or a potentials rerun")
    print(f"  still has to address -- down from the 129 that rank 0 failed")

    sel = pathlib.Path(OUT / "selected_poses.csv")
    with open(sel, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["name", "sample", "confidence", "pb18", "pb22", "why"])
        for k, v in sorted(by.items()):
            p, why = rule_a_plus(v)
            w.writerow([k, p["sample"], p["confidence"], p["pb18"],
                        p["pb22"], why])
    print(f"\nselection table: {sel}")

    if not args.write:
        print("\n(dry run -- pass --write to overwrite the submission PDBs)")
        return 0

    nw = 0
    for k, v in by.items():
        p, _ = rule_a_plus(v)
        src = PRED / k / f"{k}_model_{p['sample']}.pdb"
        shutil.copyfile(src, SUB / f"{k}.pdb")
        nw += 1
    print(f"\nwrote {nw} submission PDBs to {SUB}")
    print(f"  {len(moved)} of them are no longer model_0")
    return 0


if __name__ == "__main__":
    sys.exit(main())
