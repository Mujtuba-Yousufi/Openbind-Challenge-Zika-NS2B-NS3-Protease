"""Test the within-pool medoid selector against its oracle and random ablation.

Pre-registered in data/cofold_prod/PREREG_medoid_selector.md: bar is >= 36 of
149 on arm A, set from the null distribution before any medoid was computed.

Reuses the superposition from pose_spread.py. The only new thing is the rule:
pick the pose with the minimum summed ligand RMSD to its pool-mates.

Usage:
  python scripts/medoid_select.py --arm A
"""
from __future__ import annotations

import argparse
import collections
import csv
import math
import pathlib
import sys

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from pose_spread import kabsch, parse  # noqa: E402

PROJECT = pathlib.Path(__file__).resolve().parent.parent
SCORED = PROJECT / "data/cofold_prod/bench_oracle_AD150.csv"
BENCH = pathlib.Path("<WINHOME>/boltz_bench")
# arm -> directories holding boltz prediction trees, in priority order
ARM_DIRS = {
    "A": ["armA", "armA2"],
    "D": ["armD", "armD2"],
}


def pose_files(arm: str) -> dict[str, dict[int, pathlib.Path]]:
    out: dict[str, dict[int, pathlib.Path]] = collections.defaultdict(dict)
    for d in ARM_DIRS[arm]:
        for p in (BENCH / d).rglob("*_model_*.pdb"):
            stem = p.stem                      # <name>_model_<k>
            name, _, k = stem.rpartition("_model_")
            if not k.isdigit():
                continue
            out[name].setdefault(int(k), p)
    return out


def medoid(paths: dict[int, pathlib.Path]) -> tuple[int | None, str]:
    """Return (sample index of the medoid, note)."""
    parsed = []
    for k in sorted(paths):
        ca, names, lig = parse(paths[k])
        if len(lig) == 0:
            return None, "no LIG atoms"
        parsed.append((k, ca, names, lig))
    if len(parsed) < 2:
        return None, "fewer than 2 poses"
    if any(q[2] != parsed[0][2] for q in parsed):
        return None, "LIG atom name list differs"
    if any(len(q[1]) != len(parsed[0][1]) for q in parsed):
        return None, "CA count differs"

    ref_ca = parsed[0][1]
    aligned = []
    for _, ca, _, lig in parsed:
        rot, tr = kabsch(ca, ref_ca)
        aligned.append((rot @ lig.T).T + tr)

    n = len(aligned)
    tot = [0.0] * n
    for i in range(n):
        for j in range(i + 1, n):
            d = aligned[i] - aligned[j]
            r = float(np.sqrt((d * d).sum(1).mean()))
            tot[i] += r
            tot[j] += r
    best = min(range(n), key=lambda i: tot[i])
    return parsed[best][0], ""


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--arm", default="A", choices=sorted(ARM_DIRS))
    a = ap.parse_args()

    scored = collections.defaultdict(dict)
    conf = collections.defaultdict(dict)
    for r in csv.DictReader(open(SCORED)):
        if r["arm"] != a.arm:
            continue
        scored[r["name"]][int(r["sample"])] = int(r["success"])
        conf[r["name"]][int(r["sample"])] = float(r["confidence"])
    print(f"arm {a.arm}: {len(scored)} scored compounds")

    files = pose_files(a.arm)
    print(f"pose trees: {len(files)} names on disk")

    rows, notes = [], collections.Counter()
    for name, suc in sorted(scored.items()):
        if name not in files:
            notes["no pose files"] += 1
            continue
        paths = {k: v for k, v in files[name].items() if k in suc}
        if len(paths) != len(suc):
            notes[f"sample mismatch {len(paths)}v{len(suc)}"] += 1
            continue
        k, note = medoid(paths)
        if k is None:
            notes[note] += 1
            continue
        rows.append(dict(
            name=name, n_sample=len(suc), medoid=k,
            medoid_success=suc[k],
            argmax=max(suc, key=lambda s: conf[name][s]),
            argmax_success=suc[max(suc, key=lambda s: conf[name][s])],
            n_success=sum(suc.values()),
        ))
    if notes:
        print("EXCLUDED:", dict(notes), file=sys.stderr)

    n = len(rows)
    orc = sum(1 for r in rows if r["n_success"] > 0)
    rnd = sum(r["n_success"] / r["n_sample"] for r in rows)
    var = sum((r["n_success"] / r["n_sample"])
              * (1 - r["n_success"] / r["n_sample"]) for r in rows)
    sd = math.sqrt(var)
    med = sum(r["medoid_success"] for r in rows)
    arg = sum(r["argmax_success"] for r in rows)

    print(f"\nn = {n} compounds compared on one instrument")
    print(f"  oracle best-of-5     {orc:6d}   {100*orc/n:5.1f} %")
    print(f"  MEDOID               {med:6d}   {100*med/n:5.1f} %")
    print(f"  confidence argmax    {arg:6d}   {100*arg/n:5.1f} %")
    print(f"  random (exact)       {rnd:8.2f}   {100*rnd/n:5.1f} %"
          f"   SD {sd:.3f}")
    print(f"\n  medoid - random = {med-rnd:+.2f} compounds, "
          f"z = {(med-rnd)/sd:+.2f}")
    print(f"  medoid - argmax = {med-arg:+d} compounds")
    print(f"  captured {100*(med-rnd)/(orc-rnd):.0f} % of the "
          f"{orc-rnd:.1f}-compound oracle headroom")

    mixed = [r for r in rows if 0 < r["n_success"] < r["n_sample"]]
    if mixed:
        mr = sum(r["n_success"] / r["n_sample"] for r in mixed)
        print(f"\n  on the {len(mixed)} MIXED compounds (the only ones any rule "
              f"can act on):")
        print(f"    medoid {sum(r['medoid_success'] for r in mixed)}"
              f"   argmax {sum(r['argmax_success'] for r in mixed)}"
              f"   random {mr:.2f}   oracle {len(mixed)}")

    out = PROJECT / f"data/cofold_prod/medoid_arm{a.arm}.csv"
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print(f"\nwrote {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
