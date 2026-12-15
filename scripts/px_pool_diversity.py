"""Stage 1 of PREREG_multiseed_protenix.md: did adding a seed break the collapse?

The precondition for the whole arm. A selector can only recover a pose that
exists in the pool, and our single-seed Protenix pools are 92.2 % single-cluster
at 3.0 A with a median pairwise ligand RMSD of 0.30 A -- one answer per pool, so
nothing to select between. This measures whether a second model seed changes
that, with the single-seed numbers computed as the CONTROL ARM IN THE SAME RUN
rather than quoted from an earlier one ([[comparison-needs-one-instrument]]).

Reference-free: our own samples against each other, pocket-CA superposed.

  n_modes          clusters at --cut by single-linkage over the RMSD matrix
  single-cluster   n_modes == 1 -- THE definition the 92.2 % control uses
  star             every sample within --cut of sample 1; reported too, but it
                   is a DIFFERENT instrument and must not be compared with the
                   92.2 %
  median pairwise  median over the pool's off-diagonal RMSDs

⭐ The three disagree, and the control run settled which one the recorded
figure is: on the seed-42 pool, single-linkage gives exactly **369/400 =
92.2 %**, the star criterion 90.2 %, and max-pairwise 89.2 %. The stop rule is
therefore evaluated on **single-linkage**, measured before any seed-101 output
existed ([[comparison-needs-one-instrument]]).

PRE-REGISTERED STOP RULE: if the merged pool is >= 85 % single-cluster by
single-linkage, the knob did not engage -- file the null and submit nothing.

Usage:
  python scripts/px_pool_diversity.py \
      --pool <WINHOME>/px_prod/pdb400 --pool <WINHOME>/px_prod/pdb400s2 \
      --out data/cofold_prod/multiseed_diversity.csv
"""
from __future__ import annotations

import argparse
import csv
import io
import pathlib
import statistics
import sys

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from px_multiseed_select import pool_geometry, samples  # noqa: E402

PROJECT = pathlib.Path(__file__).resolve().parent.parent


def modes(D: np.ndarray, cut: float) -> int:
    """Single-linkage cluster count at `cut`."""
    n = len(D)
    lab = list(range(n))

    def find(i):
        while lab[i] != i:
            lab[i] = lab[lab[i]]
            i = lab[i]
        return i

    for i in range(n):
        for j in range(i + 1, n):
            if D[i, j] <= cut:
                a, b = find(i), find(j)
                if a != b:
                    lab[a] = b
    return len({find(i) for i in range(n)})


def describe(paths, cut):
    if len(paths) < 2:
        return None
    keep, D = pool_geometry(paths)
    off = [D[i, j] for i in range(len(keep)) for j in range(i + 1, len(keep))]
    return {
        "n": len(keep),
        "single_cluster": int(max(D[0]) <= cut),
        "median_pair": round(float(statistics.median(off)), 3),
        "max_pair": round(float(max(off)), 3),
        "n_modes": modes(D, cut),
    }


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--pool", action="append", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--cut", type=float, default=3.0)
    a = ap.parse_args()

    pools = [pathlib.Path(p) for p in a.pool]
    names = sorted(r["Molecule_Name"] for r in csv.DictReader(
        io.open(PROJECT / "data/test_blinded.csv", encoding="utf-8")))

    rows = []
    for name in names:
        per = [samples(p, name) for p in pools]
        merged = [q for s in per for q in s]
        rec = {"name": name}
        for i, (p, s) in enumerate(zip(pools, per)):
            d = describe(s, a.cut)
            if d:
                rec.update({"%s_n" % p.name: d["n"],
                            "%s_single" % p.name: d["single_cluster"],
                            "%s_median" % p.name: d["median_pair"],
                            "%s_modes" % p.name: d["n_modes"]})
        d = describe(merged, a.cut)
        if d:
            rec.update({"merged_n": d["n"], "merged_single": d["single_cluster"],
                        "merged_median": d["median_pair"],
                        "merged_max": d["max_pair"],
                        "merged_modes": d["n_modes"]})
        rows.append(rec)

    cols = []
    for r in rows:
        for k in r:
            if k not in cols:
                cols.append(k)
    with io.open(a.out, "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)

    print("%-28s %5s %14s %14s %8s" % ("pool", "n", "single-cluster",
                                       "median pair", "modes"))
    arms = [(p.name, "%s_single" % p.name, "%s_median" % p.name,
             "%s_modes" % p.name) for p in pools]
    arms.append(("MERGED", "merged_single", "merged_median", "merged_modes"))
    merged_frac = None
    for label, ks, km, kk in arms:
        have = [r for r in rows if ks in r]
        if not have:
            continue
        frac = 100.0 * sum(r[ks] for r in have) / len(have)
        med = statistics.median(r[km] for r in have)
        mod = statistics.mean(float(r[kk]) for r in have)
        print("%-28s %5d %13.1f %% %12.3f A %8.2f"
              % (label, len(have), frac, med, mod))
        frac1 = 100.0 * sum(1 for r in have if int(r[kk]) == 1) / len(have)
        print("%-28s %5s %13.1f %% (single-linkage, the control's definition)"
              % ("", "", frac1))
        if label == "MERGED":
            merged_frac = frac1

    print()
    if merged_frac is None:
        print("no merged pool measured")
        return 1
    print("PRE-REGISTERED STOP RULE: merged single-cluster %.1f %% "
          "vs threshold 85 %%" % merged_frac)
    if merged_frac >= 85.0:
        print("  -> STOP. The knob did not engage; file the null, submit nothing.")
    else:
        print("  -> PROCEED to Stage 2 (stereo-gated medoid selection).")
    print("-> %s" % a.out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
