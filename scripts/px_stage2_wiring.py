"""Wiring check for the Stage 2 constraint run (PREREG_px_b2_group_swap.md, section 3).

A null that is EXACTLY zero is a wiring bug until proven otherwise
([[bug-masquerading-as-a-null]]). The run script already counts `#pocket:` lines; this
asks the stronger question, off the converted poses: is the constraint BINDING?

For every compound it takes the constraint's own residue list (the catalytic Ser plus the
analogue residues, from `px_stage2_B2.json`) and measures, for each pose, the fraction of
those residues with a heavy atom within a cut of any ligand heavy atom. Two cuts:
  * 4.0 A -- the criterion the analogue residues were chosen by (contact)
  * 6.0 A -- the constraint's own `max_distance`. NOT a useful discriminator on its own:
    the unconstrained shipped Protenix pose already satisfies ~95 % of it, because every
    listed residue lies in a pocket this small. Reported for completeness only.
Controls: the B0 run (the SAME model, seed and inputs with the constraint block removed,
`px_stage2_B0.json`) and the shipped, unconstrained `px` pose. A constraint that is wired in
must raise the 4.0 A contact fraction over B0 on a clear majority of compounds.

This is a diagnostic, not a gate: nothing is swapped or kept on the strength of it.

Usage:
  .venv/Scripts/python.exe scripts/px_stage2_wiring.py \
      --b2-root data/px_constraint/stage2_pdb_B2 --b0-root data/px_constraint/stage2_pdb_B0
"""
from __future__ import annotations

import argparse
import csv
import io
import json
import pathlib
import sys

import gemmi
import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from of3_build_inputs import CHAIN_A, CHAIN_B  # noqa: E402

PROJECT = pathlib.Path(__file__).resolve().parent.parent
CP = PROJECT / "data/cofold_prod"
CUTS = (4.0, 6.0)
AA3 = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
       "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
       "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
       "TYR": "Y", "VAL": "V"}


def residues_of(entry_json: dict):
    return [(c["entity"], c["position"]) for c in
            entry_json["constraint"]["pocket"]["contact_residues"]]


def fractions(pdb: pathlib.Path, want):
    """{cut: fraction of the listed residues within cut of the ligand}. Asserts residue
    identity so a numbering offset cannot read as a distance
    ([[residue-number-pairing-blind-to-offset]])."""
    st = gemmi.read_structure(str(pdb))
    st.remove_waters()
    st.remove_hydrogens()
    model = st[0]
    lig = np.array([[a.pos.x, a.pos.y, a.pos.z] for ch in model for r in ch
                    if r.name == "LIG" for a in r])
    if lig.size == 0:
        raise SystemExit("ABORT: no LIG in %s" % pdb)
    mins = []
    for ent, pos in want:
        cid, ref = ("A", CHAIN_A) if ent == 1 else ("B", CHAIN_B)
        ch = model.find_chain(cid)
        hit = next((r for r in ch if r.seqid.num == pos), None) if ch else None
        if hit is None:
            raise SystemExit("ABORT: %s chain %s has no residue %d" % (pdb.name, cid, pos))
        if AA3.get(hit.name) != ref[pos - 1]:
            raise SystemExit("ABORT: %s chain %s residue %d is %s, construct has %s "
                             "(numbering offset?)" % (pdb.name, cid, pos, hit.name,
                                                      ref[pos - 1]))
        xyz = np.array([[a.pos.x, a.pos.y, a.pos.z] for a in hit])
        mins.append(float(np.sqrt(((xyz[:, None, :] - lig[None, :, :]) ** 2)
                                  .sum(-1)).min()))
    return {c: float(np.mean([m <= c for m in mins])) for c in CUTS}


def top_sample(d: pathlib.Path, name: str):
    best = None
    for p in sorted(d.glob("%s_sample_*_model.pdb" % name)):
        cj = p.with_name(p.name.replace("_model.pdb", "_confidences_aggregated.json"))
        rk = json.loads(cj.read_text("utf-8")).get("ranking_score", float("-inf")) \
            if cj.is_file() else float("-inf")
        if best is None or rk > best[0]:
            best = (rk, p)
    return best[1] if best else None


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--b2-root", required=True)
    ap.add_argument("--b0-root", required=True)
    ap.add_argument("--inputs", default=str(PROJECT / "data/px_constraint/px_stage2_B2.json"))
    ap.add_argument("--control", default=str(CP / "submission_px"))
    a = ap.parse_args()
    r2, r0, ctl = pathlib.Path(a.b2_root), pathlib.Path(a.b0_root), pathlib.Path(a.control)
    jobs = {j["name"]: j for j in json.loads(pathlib.Path(a.inputs).read_text("utf-8"))}
    rows = []
    for name in sorted(jobs):
        want = residues_of(jobs[name])
        for r in (r2, r0):
            if not (r / name).is_dir():
                raise SystemExit("ABORT: no output directory for %s under %s" % (name, r))
        t2, t0 = top_sample(r2 / name, name), top_sample(r0 / name, name)
        f2, f0 = fractions(t2, want), fractions(t0, want)
        fc = fractions(ctl / (name + ".pdb"), want)
        rows.append({"name": name, "n_listed": len(want),
                     "b2_c4": round(f2[4.0], 3), "b0_c4": round(f0[4.0], 3),
                     "px_c4": round(fc[4.0], 3), "b2_c6": round(f2[6.0], 3),
                     "b0_c6": round(f0[6.0], 3), "px_c6": round(fc[6.0], 3)})
    with io.open(PROJECT / "data/px_constraint/px_stage2_wiring.csv", "w",
                 encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print("%-22s %4s | %6s %6s %6s | %6s %6s %6s" % (
        "compound", "res", "B2@4", "B0@4", "px@4", "B2@6", "B0@6", "px@6"))
    for r in rows:
        print("%-22s %4d | %6.3f %6.3f %6.3f | %6.3f %6.3f %6.3f" % (
            r["name"], r["n_listed"], r["b2_c4"], r["b0_c4"], r["px_c4"],
            r["b2_c6"], r["b0_c6"], r["px_c6"]))
    mean = lambda k: float(np.mean([r[k] for r in rows]))  # noqa: E731
    up = sum(1 for r in rows if r["b2_c4"] > r["b0_c4"])
    dn = sum(1 for r in rows if r["b2_c4"] < r["b0_c4"])
    print("\nmean fraction of the listed residues in contact, top-ranked pose:")
    print("  @4.0 A   B2 %.3f   B0 %.3f   shipped px %.3f"
          % (mean("b2_c4"), mean("b0_c4"), mean("px_c4")))
    print("  @6.0 A   B2 %.3f   B0 %.3f   shipped px %.3f"
          % (mean("b2_c6"), mean("b0_c6"), mean("px_c6")))
    print("B2 vs B0 at 4.0 A: higher on %d, lower on %d, equal on %d of %d"
          % (up, dn, len(rows) - up - dn, len(rows)))
    print("\nREAD: the constraint is binding only if B2 sits above B0 on a clear majority. "
          "Equal on ALL is a wiring fault: find it BEFORE writing any null down.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
