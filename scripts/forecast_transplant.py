"""Forecast the transplant's success rate on the actual 400, not on the pool.

The leave-one-out retrospective on the public pool gives ~49 % under 1.2 A,
well short of the 81.2 % bar. But that number is measured on a chemically
DIVERSE set: a random public ligand's nearest neighbour may be only distantly
related, whereas a challenge compound from the dominant congeneric series has
dozens of siblings in the pool. So the retrospective may understate the 400.

That is a testable claim, not an excuse. The method:

  1. `template_pose_consistency.py` measured P(core error < 1.2 A) as a
     function of the number of SHARED ATOMS (n_mcs) -- monotonic, saturating
     near 87 % above 16 atoms. That curve is a transfer function.
  2. Measure the 400's own best-template n_mcs distribution.
  3. Push (2) through (1) to get a forecast, and compare the 400's n_mcs
     distribution against the pool's leave-one-out distribution to say plainly
     whether the 400 really are better covered.

Both the selection rule and the calibration use only information available
blind (shared-atom count, size disparity) -- never the answer.

The result is still a CEILING: it assumes the template's core coordinates are
copied exactly, with no conformer-embedding or minimisation error, and it
ignores the lDDT-PLI cost of a wrong receptor conformer.
"""
from __future__ import annotations

import argparse
import collections
import csv
import pathlib

import numpy as np
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import rdFingerprintGenerator, rdFMCS

RDLogger.DisableLog("rdApp.*")

TOP_K = 15
MCS_TIMEOUT = 5
PLI_BUDGET = 1.2
BINS = [(3, 5), (6, 8), (9, 11), (12, 15), (16, 20), (21, 999)]


def best_template(q: Chem.Mol, tmols, tfps, gen):
    """Blind selection: most shared atoms, tie-break least size disparity."""
    fp = gen.GetFingerprint(q)
    sims = DataStructs.BulkTanimotoSimilarity(fp, tfps)
    order = sorted(range(len(tmols)), key=lambda j: -sims[j])[:TOP_K]
    best = None
    for j in order:
        t = tmols[j]
        r = rdFMCS.FindMCS([q, t], ringMatchesRingOnly=True,
                           completeRingsOnly=True, matchValences=False,
                           bondCompare=rdFMCS.BondCompare.CompareOrderExact,
                           atomCompare=rdFMCS.AtomCompare.CompareElements,
                           timeout=MCS_TIMEOUT)
        if r.canceled or r.numAtoms < 3:
            continue
        nm = r.numAtoms
        disp = abs(q.GetNumAtoms() - t.GetNumAtoms())
        key = (nm, -disp)
        if best is None or key > best[0]:
            best = (key, j, nm, disp, sims[j])
    return best


def curve_from_pairs(csv_path: str) -> dict:
    """P(error < budget | n_mcs bin), measured on leave-one-out selections.

    Uses the SAME selection rule as the forecast, so the calibration matches
    the estimator rather than being borrowed from all pairs indiscriminately.
    """
    rows = []
    for r in csv.DictReader(open(csv_path, encoding="utf-8")):
        if r["same_molecule"] == "True":
            continue
        rows.append({"a": r["entry_a"], "b": r["entry_b"],
                     "n_mcs": int(r["n_mcs"]), "n_a": int(r["n_a"]),
                     "n_b": int(r["n_b"]),
                     "rmsd": float(r["mcs_rmsd"])})
    cand = collections.defaultdict(list)
    for r in rows:
        cand[r["a"]].append(r)
        cand[r["b"]].append(r)
    picked = []
    for e, g in cand.items():
        picked.append(max(g, key=lambda r: (r["n_mcs"],
                                            -abs(r["n_a"] - r["n_b"]))))
    out = {}
    for lo, hi in BINS:
        sel = [r for r in picked if lo <= r["n_mcs"] <= hi]
        if sel:
            v = np.array([r["rmsd"] for r in sel])
            out[(lo, hi)] = (float((v < PLI_BUDGET).mean()), len(sel))
    return out, picked


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--challenge", required=True)
    ap.add_argument("--sdf", required=True)
    ap.add_argument("--pairs", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    tmols = []
    for m in Chem.SDMolSupplier(args.sdf, removeHs=True):
        if m is not None and int(m.GetProp("site")) == 0:
            tmols.append(m)
    gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
    tfps = [gen.GetFingerprint(m) for m in tmols]
    print(f"active-site templates: {len(tmols)}")

    curve, pool_picked = curve_from_pairs(args.pairs)
    print()
    print("=== calibration, measured leave-one-out on the pool ===")
    print(f"{'n_mcs':>10}  {'n':>4}  {'P(err < ' + str(PLI_BUDGET) + ' A)':>16}")
    for (lo, hi), (p, n) in sorted(curve.items()):
        print(f"{str(lo) + '-' + str(hi):>10}  {n:>4}  {100 * p:>15.0f} %")

    chal = list(csv.DictReader(open(args.challenge, encoding="utf-8")))
    print()
    print(f"challenge compounds: {len(chal)}")

    rows = []
    for i, r in enumerate(chal, 1):
        q = Chem.MolFromSmiles(r["SMILES"])
        if q is None:
            rows.append({"Molecule_Name": r["Molecule_Name"], "n_q": "",
                         "best_entry": "", "n_mcs": 0, "mcs_frac": 0,
                         "disparity": "", "tanimoto": ""})
            continue
        q = Chem.RemoveAllHs(q)
        b = best_template(q, tmols, tfps, gen)
        if b is None:
            rows.append({"Molecule_Name": r["Molecule_Name"],
                         "n_q": q.GetNumAtoms(), "best_entry": "", "n_mcs": 0,
                         "mcs_frac": 0, "disparity": "", "tanimoto": ""})
            continue
        _k, j, nm, disp, sim = b
        t = tmols[j]
        rows.append({
            "Molecule_Name": r["Molecule_Name"],
            "n_q": q.GetNumAtoms(),
            "best_entry": t.GetProp("entry"),
            "best_code": t.GetProp("lig_code"),
            "n_t": t.GetNumAtoms(),
            "n_mcs": nm,
            "mcs_frac": round(nm / min(q.GetNumAtoms(), t.GetNumAtoms()), 3),
            "disparity": disp,
            "tanimoto": round(float(sim), 3),
        })
        if i % 50 == 0:
            print(f"  {i}/{len(chal)}")

    # ---- the comparison that decides whether the pool understates the 400 ----
    cn = np.array([r["n_mcs"] for r in rows])
    pn = np.array([r["n_mcs"] for r in pool_picked])
    print()
    print("=== best-template shared atoms: the 400 vs the pool's own LOO ===")
    print(f"{'':>18} {'median':>7} {'25th':>6} {'75th':>6} {'>=12':>7} {'>=16':>7}")
    for tag, v in (("the 400", cn), ("pool (LOO)", pn)):
        print(f"{tag:>18} {np.median(v):>7.0f} {np.percentile(v, 25):>6.0f} "
              f"{np.percentile(v, 75):>6.0f} "
              f"{100 * (v >= 12).mean():>6.0f} % {100 * (v >= 16).mean():>6.0f} %")

    # ---- forecast ----
    print()
    print("=== forecast: push the 400's n_mcs through the measured curve ===")
    exp, counted = 0.0, 0
    print(f"{'n_mcs':>10}  {'compounds':>10}  {'P':>5}  {'expected':>9}")
    for lo, hi in BINS:
        k = int(((cn >= lo) & (cn <= hi)).sum())
        if not k:
            continue
        p = curve.get((lo, hi), (None, 0))[0]
        if p is None:
            print(f"{str(lo) + '-' + str(hi):>10}  {k:>10}  {'n/a':>5}  "
                  f"{'uncalibrated':>9}")
            continue
        exp += k * p
        counted += k
        print(f"{str(lo) + '-' + str(hi):>10}  {k:>10}  {p:>5.2f}  "
              f"{k * p:>9.1f}")
    nolow = int((cn < 3).sum())
    if nolow:
        print(f"{'<3':>10}  {nolow:>10}  {0.0:>5.2f}  {0.0:>9.1f}")
    print()
    print(f"  forecast success: {exp:.0f}/{len(rows)} = "
          f"{100 * exp / len(rows):.1f} %   (calibrated on {counted} of "
          f"{len(rows)})")
    print(f"  bar to beat: 81.2 % (rank 10, vanilla AF3)")
    print()
    print("  CEILING, not a forecast of the built thing: it assumes the")
    print("  template core is copied exactly, adds no embedding or")
    print("  minimisation error, and ignores receptor-conformer cost to")
    print("  lDDT-PLI and the NaN band of PLAN.md 7c/7d.")

    with open(args.out, "w", newline="", encoding="utf-8") as fh:
        keys = ["Molecule_Name", "n_q", "best_entry", "best_code", "n_t",
                "n_mcs", "mcs_frac", "disparity", "tanimoto"]
        w = csv.DictWriter(fh, fieldnames=keys, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    print(f"\nwrote {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
