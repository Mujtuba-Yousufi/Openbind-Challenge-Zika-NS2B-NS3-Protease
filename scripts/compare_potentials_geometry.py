"""Did the potentials term fix the clash, or evict the ligand?

The potentials poses pass `minimum_distance_to_protein` with a suspiciously
tight margin: 94 % of the 160 samples land in 0.75-0.80 relative distance
against a 0.75 cutoff, deciles 0.777-0.788. That is the signature of a
constraint being *clamped*, not of a better pose being found. Two outcomes
are consistent with it:

  (a) the ligand was nudged a fraction of an Angstrom out of contact -- the
      pose is essentially the same and now legal;
  (b) the ligand was pushed off the protein, or relocated -- legal and wrong.

(b) is detectable without any reference structure. Three measures per
compound, shipped template-free pose vs selected potentials pose:

  * n_contacts  -- ligand heavy atoms within 4.5 A of any protein heavy atom.
    Eviction shows up as a collapse here.
  * d_min       -- closest ligand-protein heavy-atom approach.
  * disp        -- ligand centroid displacement after superposing the two
    models on their shared protein CA atoms (Kabsch). The protein is
    re-predicted in each run, so a raw coordinate comparison would conflate
    protein frame differences with ligand movement.

Neither run has a reference, so none of this measures accuracy. It only
distinguishes "nudged" from "evicted".

Usage:
  python scripts/compare_potentials_geometry.py
"""
from __future__ import annotations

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
    """(ligand heavy coords, protein heavy coords, {(chain,seqid): CA})."""
    st = gemmi.read_structure(str(pdb))
    st.remove_waters()
    st.remove_hydrogens()
    lig, prot, ca = [], [], {}
    for chain in st[0]:
        for res in chain:
            if res.name == "LIG":
                for a in res:
                    lig.append([a.pos.x, a.pos.y, a.pos.z])
                continue
            for a in res:
                prot.append([a.pos.x, a.pos.y, a.pos.z])
                if a.name == "CA":
                    ca[(chain.name, res.seqid.num)] = [
                        a.pos.x, a.pos.y, a.pos.z
                    ]
    return np.asarray(lig), np.asarray(prot), ca


def kabsch(P: np.ndarray, Q: np.ndarray):
    """Rotation+translation taking P onto Q (both n x 3, paired)."""
    pc, qc = P.mean(0), Q.mean(0)
    H = (P - pc).T @ (Q - qc)
    U, _, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    D = np.diag([1.0, 1.0, d])
    R = Vt.T @ D @ U.T
    return R, qc - R @ pc


def contacts(lig: np.ndarray, prot: np.ndarray, cut: float = 4.5):
    d = np.linalg.norm(lig[:, None, :] - prot[None, :, :], axis=-1)
    return int((d.min(axis=1) < cut).sum()), float(d.min())


def main() -> int:
    names = OUT.joinpath("stuck32.txt").read_text(encoding="utf-8").split()
    sel = {
        r["name"]: r
        for r in csv.DictReader(
            open(OUT / "potentials_pool_posebusters.csv", encoding="utf-8")
        )
    }
    # which potentials sample the merge rule will take, per compound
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

    # which template-free sample is currently shipped
    shipped = {
        r["name"]: int(r["sample"])
        for r in csv.DictReader(open(OUT / "selected_poses.csv",
                                     encoding="utf-8"))
    }

    rows = []
    for name in names:
        a = PROD / name / f"{name}_model_{shipped[name]}.pdb"
        b = POT / name / f"{name}_model_{pick[name]}.pdb"
        la, pa, caa = parse(a)
        lb, pb, cab = parse(b)
        na, da = contacts(la, pa)
        nb, db = contacts(lb, pb)
        keys = sorted(set(caa) & set(cab))
        R, t = kabsch(
            np.asarray([cab[k] for k in keys]),
            np.asarray([caa[k] for k in keys]),
        )
        lb_al = (R @ lb.T).T + t
        disp = float(np.linalg.norm(lb_al.mean(0) - la.mean(0)))
        rows.append({
            "name": name,
            "prod_sample": shipped[name],
            "pot_sample": pick[name],
            "n_ca_paired": len(keys),
            "contacts_prod": na,
            "contacts_pot": nb,
            "d_min_prod": round(da, 3),
            "d_min_pot": round(db, 3),
            "centroid_disp": round(disp, 3),
            "n_lig_heavy": len(la),
        })

    path = OUT / "potentials_geometry.csv"
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    def col(k):
        return [r[k] for r in rows]

    print(f"n = {len(rows)} compounds, CA atoms paired "
          f"{min(col('n_ca_paired'))}-{max(col('n_ca_paired'))}")
    print("")
    print(f"{'measure':24s} {'template-free':>14s} {'potentials':>12s}")
    for lab, ka, kb in (
        ("contacts < 4.5 A (median)", "contacts_prod", "contacts_pot"),
        ("closest approach (median)", "d_min_prod", "d_min_pot"),
    ):
        print(f"{lab:24s} {statistics.median(col(ka)):14.2f} "
              f"{statistics.median(col(kb)):12.2f}")

    lost = [r for r in rows if r["contacts_pot"] < r["contacts_prod"]]
    gained = [r for r in rows if r["contacts_pot"] > r["contacts_prod"]]
    print("")
    print(f"contacts lost in {len(lost)}/{len(rows)}, "
          f"gained in {len(gained)}/{len(rows)}")
    frac = [
        r["contacts_pot"] / r["contacts_prod"]
        for r in rows if r["contacts_prod"]
    ]
    print(f"contact retention ratio: min {min(frac):.2f} "
          f"median {statistics.median(frac):.2f} max {max(frac):.2f}")
    zero = [r["name"] for r in rows if r["contacts_pot"] == 0]
    print(f"compounds with ZERO protein contacts after steering: "
          f"{len(zero)} (eviction) {zero[:5]}")

    d = col("centroid_disp")
    print("")
    print(f"ligand centroid displacement (CA-superposed): min {min(d):.2f} "
          f"median {statistics.median(d):.2f} max {max(d):.2f} A")
    for band, lo, hi in (("<= 1 A (nudge)", 0, 1), ("1-3 A", 1, 3),
                         ("3-8 A", 3, 8), ("> 8 A (relocated)", 8, 1e9)):
        print(f"  {band:20s} {sum(1 for x in d if lo <= x < hi):3d}")
    print("")
    print(f"table: {path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
