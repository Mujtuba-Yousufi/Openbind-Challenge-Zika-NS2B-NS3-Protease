"""Recompute the proxy against the template the transplant ACTUALLY chose.

Without this the paired test is contaminated. `template_pose_consistency.py`
picked each query's partner from its top-10 fingerprint neighbours, while
`transplant.py` searches 30 and applies its own leakage exclusion, so the two
can land on different templates. Comparing the proxy's prediction for template
T1 against the real score of a transplant built from T2 would measure template
choice, not the proxy's validity.

So: for each query, take the template named in the transplant log and measure
the MCS-atom RMSD between the query's TRUE crystal ligand and THAT template's
crystal ligand, in the common frame with no superposition, minimised over
symmetry-equivalent mappings -- exactly the proxy definition, on exactly the
pairing that was built.

This reads the query's crystal coordinates, which is legitimate here: it is
measuring the reference, not informing the prediction. The prediction was
already written, blind, by transplant.py.
"""
from __future__ import annotations

import argparse
import csv
import json

import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import rdFMCS

RDLogger.DisableLog("rdApp.*")

MAX_MATCHES = 64
MCS_TIMEOUT = 5


def sym_rmsd(a: Chem.Mol, b: Chem.Mol) -> tuple[float | None, int]:
    r = rdFMCS.FindMCS([a, b], ringMatchesRingOnly=True,
                       completeRingsOnly=True, matchValences=False,
                       bondCompare=rdFMCS.BondCompare.CompareOrderExact,
                       atomCompare=rdFMCS.AtomCompare.CompareElements,
                       timeout=MCS_TIMEOUT)
    if r.canceled or not r.smartsString or r.numAtoms < 3:
        return None, 0
    q = Chem.MolFromSmarts(r.smartsString)
    if q is None:
        return None, 0
    ma = a.GetSubstructMatches(q, uniquify=False, maxMatches=MAX_MATCHES)
    mb = b.GetSubstructMatches(q, uniquify=False, maxMatches=MAX_MATCHES)
    if not ma or not mb:
        return None, 0
    ca, cb = a.GetConformer().GetPositions(), b.GetConformer().GetPositions()
    best = None
    for ia in ma:
        A = ca[list(ia)]
        for ib in mb:
            d = A - cb[list(ib)]
            v = float(np.sqrt((d ** 2).sum(axis=1).mean()))
            if best is None or v < best:
                best = v
    return best, r.numAtoms


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--sdf", required=True)
    ap.add_argument("--log", required=True)
    ap.add_argument("--old-proxy", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    mols = {}
    for m in Chem.SDMolSupplier(args.sdf, removeHs=True):
        if m is not None:
            mols[m.GetProp("entry")] = m

    old = json.load(open(args.old_proxy, encoding="utf-8"))
    rows = [r for r in csv.DictReader(open(args.log, encoding="utf-8"))
            if r["status"] == "ok"]
    print(f"transplants to re-pair: {len(rows)}")

    out, same_t, diff_t, missing = {}, 0, 0, 0
    for r in rows:
        qe, te = r["entry"], r["template"]
        if qe not in mols or te not in mols:
            missing += 1
            continue
        v, nm = sym_rmsd(mols[qe], mols[te])
        if v is None:
            missing += 1
            continue
        out[qe] = {"n_mcs": nm, "proxy_mcs_rmsd": round(v, 3),
                   "template": te}
        o = old.get(qe, {})
        if o and abs(int(o["n_mcs"]) - nm) <= 1:
            same_t += 1
        else:
            diff_t += 1

    print(f"  re-measured: {len(out)}; unusable: {missing}")
    print(f"  consistent with the old partner (|dn_mcs| <= 1): {same_t}")
    print(f"  different template chosen: {diff_t}")

    if out:
        a = np.array([v["proxy_mcs_rmsd"] for v in out.values()])
        b = np.array([old[k]["proxy_mcs_rmsd"] for k in out if k in old])
        print()
        print(f"  exact proxy: median {np.median(a):.2f} A, "
              f"pass(<1.2) {100 * (a < 1.2).mean():.0f} %")
        if len(b):
            print(f"  old   proxy: median {np.median(b):.2f} A, "
                  f"pass(<1.2) {100 * (b < 1.2).mean():.0f} %")
            print("  -> the exact proxy is the one to compare against.")

    json.dump(out, open(args.out, "w", encoding="utf-8"), indent=1)
    print(f"wrote {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
