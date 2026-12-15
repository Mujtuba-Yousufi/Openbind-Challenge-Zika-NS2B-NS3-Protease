"""Does chemical similarity predict pose? The transplant lives or dies here.

A template transplant assumes that if compound X shares a core with a
crystallised ligand T, X's core sits where T's core sits. That is an empirical
claim about this pocket, and the aligned library can test it before a line of
transplant code is written: every pair of template ligands is a transplant
whose answer is already known.

For each pair, the MCS is found and the RMSD between the matched atoms is
measured IN THE COMMON FRAME WITH NO SUPERPOSITION. No fitting is the point --
a transplant copies coordinates, so the error it will make is exactly the
distance between where the template's core is and where the query
  core really is.

Two things make the number honest:

  * **Symmetry.** An MCS mapping is arbitrary across symmetric groups, so a
    flipped phenyl reads as ~2.5 A of error that no transplant would make. The
    RMSD is minimised over all substructure matches in both molecules.
  * **A noise floor.** Pairs that are the SAME molecule in different crystals
    measure crystallographic reproducibility plus the residual frame error --
    the floor below which no method can resolve anything. A similarity-pose
    relationship is only readable against that floor.

Read the output as a predicted error budget: lDDT-PLI > 0.8 fails at roughly
1.2 A of ligand error (measured, see PLAN.md Finding 1), so the fraction of
high-MCS pairs under ~1.2 A is the transplant's predicted ceiling.
"""
from __future__ import annotations

import argparse
import collections
import csv
import itertools
import json
import pathlib

import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import rdFingerprintGenerator, rdFMCS

RDLogger.DisableLog("rdApp.*")

TOP_K = 10            # fingerprint neighbours per template to run MCS on
MAX_MATCHES = 64      # cap on symmetry-equivalent mappings per molecule
MCS_TIMEOUT = 5
PLI_BUDGET = 1.2      # A; measured lDDT-PLI 0.8 crossing (PLAN.md Finding 1)


def mcs_pair(a: Chem.Mol, b: Chem.Mol):
    """MCS of a and b; returns (query, n_mcs_atoms) or (None, 0)."""
    r = rdFMCS.FindMCS([a, b], ringMatchesRingOnly=True,
                       completeRingsOnly=True, matchValences=False,
                       bondCompare=rdFMCS.BondCompare.CompareOrderExact,
                       atomCompare=rdFMCS.AtomCompare.CompareElements,
                       timeout=MCS_TIMEOUT)
    if r.canceled or not r.smartsString:
        return None, 0
    q = Chem.MolFromSmarts(r.smartsString)
    return (q, r.numAtoms) if q is not None else (None, 0)


def sym_rmsd(a: Chem.Mol, b: Chem.Mol, q: Chem.Mol) -> float | None:
    """Min RMSD over all MCS mappings, no superposition."""
    ma = a.GetSubstructMatches(q, uniquify=False, maxMatches=MAX_MATCHES)
    mb = b.GetSubstructMatches(q, uniquify=False, maxMatches=MAX_MATCHES)
    if not ma or not mb:
        return None
    ca = a.GetConformer().GetPositions()
    cb = b.GetConformer().GetPositions()
    best = None
    for ia in ma:
        A = ca[list(ia)]
        for ib in mb:
            d = A - cb[list(ib)]
            v = float(np.sqrt((d ** 2).sum(axis=1).mean()))
            if best is None or v < best:
                best = v
    return best


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--sdf", required=True)
    ap.add_argument("--site", type=int, default=0)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    mols = []
    for m in Chem.SDMolSupplier(args.sdf, removeHs=True):
        if m is None or int(m.GetProp("site")) != args.site:
            continue
        mols.append(m)
    print(f"site-{args.site} templates with 3D poses: {len(mols)}")

    gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
    fps = [gen.GetFingerprint(m) for m in mols]
    smis = [Chem.MolToSmiles(m) for m in mols]
    n = len(mols)

    # candidate pairs: fingerprint neighbours, plus every identical-molecule
    # pair (the noise floor) however its fingerprint ranks
    from rdkit import DataStructs
    pairs = set()
    for i in range(n):
        sims = DataStructs.BulkTanimotoSimilarity(fps[i], fps)
        order = sorted(range(n), key=lambda j: -sims[j])
        for j in order[:TOP_K + 1]:
            if i != j:
                pairs.add((min(i, j), max(i, j)))
    for i, j in itertools.combinations(range(n), 2):
        if smis[i] == smis[j]:
            pairs.add((i, j))
    pairs = sorted(pairs)
    print(f"candidate pairs: {len(pairs)}")

    rows = []
    for k, (i, j) in enumerate(pairs, 1):
        a, b = mols[i], mols[j]
        q, nm = mcs_pair(a, b)
        if q is None or nm < 3:
            continue
        r = sym_rmsd(a, b, q)
        if r is None:
            continue
        na, nb = a.GetNumAtoms(), b.GetNumAtoms()
        rows.append({
            "entry_a": a.GetProp("entry"), "entry_b": b.GetProp("entry"),
            "code_a": a.GetProp("lig_code"), "code_b": b.GetProp("lig_code"),
            "n_a": na, "n_b": nb, "n_mcs": nm,
            # coverage of the SMALLER molecule: the transplant's own framing is
            # "how much of the query does the template supply"
            "mcs_frac": round(nm / min(na, nb), 3),
            "same_molecule": smis[i] == smis[j],
            "mcs_rmsd": round(r, 3),
        })
        if k % 300 == 0:
            print(f"  {k}/{len(pairs)}")

    print(f"scored pairs: {len(rows)}")
    same = [r for r in rows if r["same_molecule"]]
    diff = [r for r in rows if not r["same_molecule"]]

    print()
    print("=== noise floor: SAME molecule, different crystal ===")
    if same:
        v = np.array([r["mcs_rmsd"] for r in same])
        print(f"  n={len(same)}  median {np.median(v):.2f}  "
              f"mean {v.mean():.2f}  90th {np.percentile(v, 90):.2f}  "
              f"max {v.max():.2f} A")
        print(f"  under {PLI_BUDGET} A: "
              f"{int((v < PLI_BUDGET).sum())}/{len(v)} "
              f"({100 * (v < PLI_BUDGET).mean():.0f} %)")
        for r in sorted(same, key=lambda r: -r["mcs_rmsd"])[:4]:
            print(f"    {r['entry_a']}/{r['entry_b']} {r['code_a']}: "
                  f"{r['mcs_rmsd']:.2f} A")
    else:
        print("  none -- no molecule is crystallised twice in this set")

    print()
    print("=== DIFFERENT molecules, by how much core they share ===")
    print(f"{'mcs_frac':>12}  {'n':>4}  {'median':>7} {'90th':>6} "
          f"{'max':>6}   {'< ' + str(PLI_BUDGET) + ' A':>10}")
    bins = [(0.0, 0.3), (0.3, 0.5), (0.5, 0.7), (0.7, 0.85),
            (0.85, 0.999), (0.999, 1.001)]
    for lo, hi in bins:
        sel = [r for r in diff if lo <= r["mcs_frac"] < hi]
        if not sel:
            continue
        v = np.array([r["mcs_rmsd"] for r in sel])
        frac = 100 * (v < PLI_BUDGET).mean()
        tag = "1.0 (contained)" if lo > 0.99 else f"{lo:.2f}-{hi:.2f}"
        print(f"{tag:>12}  {len(sel):>4}  {np.median(v):>7.2f} "
              f"{np.percentile(v, 90):>6.2f} {v.max():>6.2f}   "
              f"{frac:>9.0f} %")

    hi_cov = [r for r in diff if r["mcs_frac"] >= 0.7]
    if hi_cov:
        v = np.array([r["mcs_rmsd"] for r in hi_cov])
        print()
        print(f"=== the transplant's operating regime (mcs_frac >= 0.7, "
              f"n={len(hi_cov)}) ===")
        print(f"  median {np.median(v):.2f} A, "
              f"{100 * (v < PLI_BUDGET).mean():.0f} % under {PLI_BUDGET} A, "
              f"{100 * (v < 1.5).mean():.0f} % under 1.5 A")
        print("  Read as a CEILING, not a forecast: these pairs are both")
        print("  crystallised, so the template's own core is exact. A real")
        print("  query contributes embedding error on top.")

    with open(args.out, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print(f"\nwrote {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
