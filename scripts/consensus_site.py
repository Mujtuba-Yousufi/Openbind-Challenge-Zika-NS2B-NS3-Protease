"""Where is the consensus ligand site, and which poses sit in it?

Three of the 32 potentials poses move ~27.3 A from their template-free pose,
with protein contacts fully retained. That is a relocation to a second site,
not a nudge, and the three displacements agree to within 0.2 A, so it is the
SAME second site in all three.

Without a reference structure there is no ground truth, but there is a strong
consensus: 368 of 400 compounds already pass PoseBusters, they share one
protein construct, and a cofolding model placing the same series of inhibitors
should put them in one pocket. So:

  1. superpose every model onto one reference protein by paired CA atoms;
  2. take the ligand centroid of a sample of PASSING compounds -> consensus
     site, plus its spread;
  3. report, for each of the 32, how far the template-free pose and the
     potentials pose sit from that consensus.

This says which of the two poses is in the pocket the rest of the series
occupies. It still does not measure accuracy -- the consensus could be wrong
together -- but a pose 27 A outside it is not plausibly a binding pose.

Usage:
  python scripts/consensus_site.py [--n-ref 60]
"""
from __future__ import annotations

import argparse
import csv
import pathlib
import statistics
import sys

import gemmi
import numpy as np

PROJECT = pathlib.Path(__file__).resolve().parent.parent
PROD = pathlib.Path(
    "<WINHOME>/boltz_prod/out/boltz_results_inputs/predictions"
)
POT = pathlib.Path(
    "<WINHOME>/boltz_pot/out/boltz_results_inputs/predictions"
)
OUT = PROJECT / "data/cofold_prod"


def parse(pdb: pathlib.Path):
    st = gemmi.read_structure(str(pdb))
    st.remove_waters()
    st.remove_hydrogens()
    lig, ca = [], {}
    for chain in st[0]:
        for res in chain:
            if res.name == "LIG":
                for a in res:
                    lig.append([a.pos.x, a.pos.y, a.pos.z])
                continue
            for a in res:
                if a.name == "CA":
                    ca[(chain.name, res.seqid.num)] = [
                        a.pos.x, a.pos.y, a.pos.z
                    ]
    return np.asarray(lig), ca


def kabsch(P: np.ndarray, Q: np.ndarray):
    pc, qc = P.mean(0), Q.mean(0)
    H = (P - pc).T @ (Q - qc)
    U, _, Vt = np.linalg.svd(H)
    D = np.diag([1.0, 1.0, np.sign(np.linalg.det(Vt.T @ U.T))])
    R = Vt.T @ D @ U.T
    return R, qc - R @ pc


def centroid_in_ref(pdb: pathlib.Path, ref_ca: dict) -> np.ndarray | None:
    lig, ca = parse(pdb)
    if len(lig) == 0:
        return None
    keys = sorted(set(ca) & set(ref_ca))
    if len(keys) < 50:
        return None
    R, t = kabsch(
        np.asarray([ca[k] for k in keys]),
        np.asarray([ref_ca[k] for k in keys]),
    )
    return ((R @ lig.T).T + t).mean(0)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--n-ref", type=int, default=60)
    args = ap.parse_args()

    sel = list(csv.DictReader(open(OUT / "selected_poses.csv",
                                   encoding="utf-8")))
    stuck = set(OUT.joinpath("stuck32.txt").read_text(encoding="utf-8").split())
    passing = [r for r in sel if int(r["pb18"]) and r["name"] not in stuck]

    ref_name = passing[0]["name"]
    _, ref_ca = parse(
        PROD / ref_name / f"{ref_name}_model_{passing[0]['sample']}.pdb"
    )
    print(f"reference frame: {ref_name} "
          f"(model_{passing[0]['sample']}), {len(ref_ca)} CA")

    cents = []
    for r in passing[: args.n_ref]:
        c = centroid_in_ref(
            PROD / r["name"] / f"{r['name']}_model_{r['sample']}.pdb", ref_ca
        )
        if c is not None:
            cents.append(c)
    C = np.asarray(cents)
    consensus = np.median(C, axis=0)
    spread = [float(np.linalg.norm(c - consensus)) for c in C]
    print(f"consensus site from {len(C)} PASSING compounds")
    print(f"  spread about the median: median {statistics.median(spread):.2f} "
          f"A, 90th pct {sorted(spread)[int(0.9 * len(spread))]:.2f} A, "
          f"max {max(spread):.2f} A")
    inpocket = sum(1 for s in spread if s < 5.0)
    print(f"  {inpocket}/{len(C)} of the passing sample lie within 5 A of it")

    pool: dict[str, list[dict]] = {}
    for r in csv.DictReader(
        open(OUT / "potentials_pool_posebusters.csv", encoding="utf-8")
    ):
        pool.setdefault(r["name"], []).append(r)
    pick = {}
    for k, v in pool.items():
        ok = [r for r in v if int(r["pb18"])]
        best22 = [r for r in ok if int(r["pb22"])]
        cand = best22 if best22 else ok
        pick[k] = int(
            max(cand, key=lambda r: float(r["confidence"]))["sample"]
        ) if cand else 0
    shipped = {r["name"]: int(r["sample"]) for r in sel}

    rows = []
    for name in sorted(stuck):
        a = centroid_in_ref(
            PROD / name / f"{name}_model_{shipped[name]}.pdb", ref_ca
        )
        b = centroid_in_ref(
            POT / name / f"{name}_model_{pick[name]}.pdb", ref_ca
        )
        rows.append({
            "name": name,
            "d_consensus_prod": round(float(np.linalg.norm(a - consensus)), 2),
            "d_consensus_pot": round(float(np.linalg.norm(b - consensus)), 2),
        })

    path = OUT / "potentials_consensus_site.csv"
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    dp = [r["d_consensus_prod"] for r in rows]
    dq = [r["d_consensus_pot"] for r in rows]
    print("")
    print(f"the 32, distance from the consensus site:")
    print(f"  template-free shipped pose: median {statistics.median(dp):.2f} "
          f"A, max {max(dp):.2f} A, {sum(1 for x in dp if x < 5)}/32 in pocket")
    print(f"  potentials selected pose  : median {statistics.median(dq):.2f} "
          f"A, max {max(dq):.2f} A, {sum(1 for x in dq if x < 5)}/32 in pocket")
    print("")
    print("compounds where EITHER pose is > 5 A out:")
    for r in rows:
        if r["d_consensus_prod"] > 5 or r["d_consensus_pot"] > 5:
            moved = ("OUT of pocket"
                     if r["d_consensus_pot"] > 5 >= r["d_consensus_prod"]
                     else "INTO pocket"
                     if r["d_consensus_prod"] > 5 >= r["d_consensus_pot"]
                     else "out in both")
            print(f"  {r['name']}: prod {r['d_consensus_prod']:6.2f} A  "
                  f"pot {r['d_consensus_pot']:6.2f} A   {moved}")
    print("")
    print(f"table: {path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
