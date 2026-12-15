"""d_cat on the REFERENCE (crystal) ligands -- the geometric prior, not a fit.

Why this is not circular. PLAN.md 8a declined a d_cat *ranking* rule because it
was discovered by inspecting success rates on the same pool (+3.4 pp,
p = 0.2266). This measures something different and prior to any success rate:
how far the TRUE ligand centroid sits from the catalytic Ser OG, over every
reference in bench150.

That turns d_cat into a near-proof rather than a correlation. Centroid
displacement is bounded by RMSD (Jensen), and |d_cat_pred - d_cat_ref| is
bounded by the centroid displacement, so

    BiSyRMSD < 1.5 A  =>  |d_cat_pred - d_cat_ref| < 1.5 A

(up to the binding-site superposition error on the Ser OG itself, which is
small). So if the references top out at R_max, every predicted pose with
d_cat > R_max + 1.5 CANNOT score, whatever its confidence or PoseBusters row.
No success rate is used to establish that.

READ-ONLY.

Usage:
  python scripts/ref_dcat.py
"""
from __future__ import annotations

import csv
import pathlib
import statistics
import sys

import gemmi
import numpy as np

PROJECT = pathlib.Path(__file__).resolve().parent.parent
BENCH = PROJECT / "data/cofold_prod/bench150.csv"
ALIGNED = PROJECT / "data/library/aligned"
OUT = PROJECT / "data/cofold_prod/ref_dcat.csv"
CAT_MOTIF, CAT_OFF = "GTSGSP", 2
SKIP = {"HOH", "DOD"}


def ref_d_cat(pdb: pathlib.Path, lig_code: str):
    """Centroid of the reference ligand to the catalytic Ser OG, any chain."""
    st = gemmi.read_structure(str(pdb))
    st.remove_waters()
    st.remove_hydrogens()
    og = None
    for chain in st[0]:
        res = [r for r in chain]
        seq = gemmi.one_letter_code([r.name for r in res])
        if CAT_MOTIF in seq:
            cand = res[seq.index(CAT_MOTIF) + CAT_OFF]
            if cand.name == "SER":
                a = next((x for x in cand if x.name == "OG"), None)
                if a is not None:
                    og = np.array([a.pos.x, a.pos.y, a.pos.z])
                    break
    if og is None:
        return None, None, "no GTSGSP catalytic Ser OG"
    # the aligned references name the reference ligand LIG (chain C); fall
    # back to the deposition's own 3-letter code.
    lig = []
    for want in ("LIG", lig_code):
        for chain in st[0]:
            for r in chain:
                if r.name == want:
                    lig += [[a.pos.x, a.pos.y, a.pos.z] for a in r]
        if lig:
            break
    if not lig:
        return None, None, f"no LIG or {lig_code} residue"
    lig = np.asarray(lig)
    c = lig.mean(0)
    dmin = float(np.linalg.norm(lig - og, axis=1).min())
    return float(np.linalg.norm(c - og)), dmin, ""


def main() -> int:
    rows = list(csv.DictReader(open(BENCH, encoding="utf-8")))
    out, bad = [], []
    for r in rows:
        p = ALIGNED / f"{r['entry']}.pdb"
        if not p.exists():
            bad.append((r["entry"], "no aligned pdb"))
            continue
        d, dmin, err = ref_d_cat(p, r["lig_code"])
        if d is None:
            bad.append((r["entry"], err))
            continue
        out.append({"entry": r["entry"], "lig_code": r["lig_code"],
                    "n_heavy": r["n_heavy"], "stage": r["stage"],
                    "ref_d_cat": round(d, 2), "ref_d_cat_min": round(dmin, 2)})

    with open(OUT, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0].keys()))
        w.writeheader()
        w.writerows(out)

    ds = sorted(x["ref_d_cat"] for x in out)
    print(f"references measured: {len(out)}/{len(rows)}"
          + (f"   unmeasurable: {len(bad)}" if bad else ""))
    for e, why in bad[:10]:
        print(f"    {e}: {why}")
    print()
    print("=== TRUE ligand centroid to catalytic Ser OG, over the references ===")
    print(f"  min {ds[0]:.2f}   median {statistics.median(ds):.2f}   "
          f"mean {statistics.fmean(ds):.2f}   max {ds[-1]:.2f} A")
    for q in (0.5, 0.9, 0.95, 0.99, 1.0):
        print(f"    p{int(q*100):<3} {ds[min(int(q * len(ds)), len(ds) - 1)]:6.2f} A")
    print()
    for t in (5, 6, 7, 8, 9, 10, 12):
        n = sum(1 for d in ds if d > t)
        print(f"  references with true d_cat > {t:>2} A: {n:>3}/{len(ds)} "
              f"({100*n/len(ds):4.1f} %)")
    print()
    print("=== the implied hard cutoff ===")
    print(f"  R_max = {ds[-1]:.2f} A, so a pose with d_cat > "
          f"{ds[-1] + 1.5:.2f} A cannot reach BiSyRMSD < 1.5 A.")
    print(f"  Using p99 = {ds[int(0.99 * len(ds))]:.2f} A instead: cutoff "
          f"{ds[int(0.99 * len(ds))] + 1.5:.2f} A.")
    dsmin = sorted(x["ref_d_cat_min"] for x in out)
    print(f"\n  (closest ligand ATOM to the Ser OG: median "
          f"{statistics.median(dsmin):.2f}, max {dsmin[-1]:.2f} A)")
    print(f"\nwrote {OUT}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
