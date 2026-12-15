"""How much slack does the d_cat bound actually need? Measures it, no assertion.

The bound used by `PREDICTION_offsite_pocket.md` is

    BiSyRMSD < 1.5 A  =>  |d_cat_pred - d_cat_ref| < 1.5 + s

where `s` is the displacement of the catalytic Ser OG between the predicted and
the reference structure AFTER the binding-site superposition that BiSyRMSD is
computed in. `d_cat` is an internal distance so it needs no frame, but the two
distances are measured to two different copies of the Ser OG, and `s` is the
gap between them. Asserting `s` is small is exactly the kind of step this
project has been burned by, so measure it over all 150 bench references.

Superposition: CA atoms of the chain-B residues whose CA lies within 12 A of the
reference ligand centroid -- the binding site, which is what BiSyRMSD uses --
paired by MOTIF-anchored offset, not by residue number
(`residue-number-pairing-blind-to-offset`), and reported with its own fit RMSD
so a bad pairing is visible rather than silent.

READ-ONLY.

Usage:
  python scripts/dcat_bound_slack.py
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
PRED = pathlib.Path("<WINHOME>/boltz_bench")
MOTIF, MOTIF_OFF = "GTSGSP", 2
SITE_R = 12.0


def chain_with_motif(st):
    for chain in st[0]:
        res = list(chain)
        seq = gemmi.one_letter_code([r.name for r in res])
        if MOTIF in seq:
            return res, seq.index(MOTIF) + MOTIF_OFF
    return None, None


def xyz(a):
    return np.array([a.pos.x, a.pos.y, a.pos.z])


def kabsch(P, Q):
    """Rotation+translation taking P onto Q, and the fit RMSD."""
    pc, qc = P.mean(0), Q.mean(0)
    H = (P - pc).T @ (Q - qc)
    U, _, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    R = Vt.T @ np.diag([1, 1, d]) @ U.T
    fit = R @ (P - pc).T + qc[:, None]
    return R, pc, qc, float(np.sqrt(((fit.T - Q) ** 2).sum(1).mean()))


def main() -> int:
    rows = list(csv.DictReader(open(BENCH, encoding="utf-8")))
    slack, fits, skipped = [], [], []
    for r in rows:
        name = f"{r['entry']}_{r['lig_code']}"
        refp = ALIGNED / f"{r['entry']}.pdb"
        pp = None
        for sfx in ("", "2"):
            cand = (PRED / f"armA{sfx}/out/boltz_results_inputs/predictions"
                    / name / f"{name}_model_0.pdb")
            if cand.exists():
                pp = cand
                break
        if pp is None or not refp.exists():
            skipped.append((name, "no prediction" if pp is None else "no ref"))
            continue
        rs = gemmi.read_structure(str(refp))
        ps = gemmi.read_structure(str(pp))
        for st in (rs, ps):
            st.remove_waters()
            st.remove_hydrogens()

        rres, rser = chain_with_motif(rs)
        pres, pser = chain_with_motif(ps)
        if rres is None or pres is None:
            skipped.append((name, "no motif"))
            continue
        lig = []
        for chain in rs[0]:
            for res in chain:
                if res.name in ("LIG", r["lig_code"]):
                    lig += [xyz(a) for a in res]
        if not lig:
            skipped.append((name, "no reference ligand"))
            continue
        c = np.asarray(lig).mean(0)

        # pair by offset from the motif-anchored serine, so a construct
        # numbering difference cannot shift the pairing
        P, Q = [], []
        for off in range(-rser, len(rres) - rser):
            i, j = rser + off, pser + off
            if not (0 <= i < len(rres) and 0 <= j < len(pres)):
                continue
            ri, pj = rres[i], pres[j]
            if ri.name != pj.name:
                continue
            a = next((x for x in ri if x.name == "CA"), None)
            b = next((x for x in pj if x.name == "CA"), None)
            if a is None or b is None:
                continue
            if np.linalg.norm(xyz(a) - c) > SITE_R:
                continue
            Q.append(xyz(a))
            P.append(xyz(b))
        if len(P) < 12:
            skipped.append((name, f"only {len(P)} site CA pairs"))
            continue
        R, pc, qc, fit = kabsch(np.asarray(P), np.asarray(Q))

        ra = next((x for x in rres[rser] if x.name == "OG"), None)
        pa = next((x for x in pres[pser] if x.name == "OG"), None)
        if ra is None or pa is None:
            skipped.append((name, "no Ser OG"))
            continue
        moved = R @ (xyz(pa) - pc) + qc
        slack.append(float(np.linalg.norm(moved - xyz(ra))))
        fits.append(fit)

    print(f"measured {len(slack)}/{len(rows)}   skipped {len(skipped)}")
    for n, why in skipped[:8]:
        print(f"    {n}: {why}")
    if not slack:
        return 1
    slack.sort()
    fits.sort()
    print()
    print("=== binding-site fit RMSD (the pairing's own sanity check) ===")
    print(f"  median {statistics.median(fits):.2f}   p95 "
          f"{fits[int(.95*len(fits))]:.2f}   max {fits[-1]:.2f} A")
    print()
    print("=== s: catalytic Ser OG displacement after that superposition ===")
    print(f"  median {statistics.median(slack):.2f}   p95 "
          f"{slack[int(.95*len(slack))]:.2f}   max {slack[-1]:.2f} A")
    print()
    rmax = 9.69
    for lab, s in (("median", statistics.median(slack)),
                   ("p95", slack[int(.95 * len(slack))]),
                   ("MAX", slack[-1])):
        print(f"  cutoff with s = {lab:6} ({s:.2f} A): d_cat > "
              f"{rmax + 1.5 + s:.2f} A cannot score")
    print()
    print("  the 10 shipped off-site poses sit at 18.84-23.04 A, so they clear")
    print(f"  even the max-slack cutoff by "
          f"{18.84 - (rmax + 1.5 + slack[-1]):.2f}-"
          f"{23.04 - (rmax + 1.5 + slack[-1]):.2f} A")
    return 0


if __name__ == "__main__":
    sys.exit(main())
