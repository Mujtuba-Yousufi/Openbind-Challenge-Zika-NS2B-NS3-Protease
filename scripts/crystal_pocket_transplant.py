"""Transplant the DONOR CRYSTAL's whole pocket, not one sidechain.

⭐⭐⭐ THE REASONING, and it comes straight out of today's measurements. The
ligand-side arm (`induced_fit_rebuild.py` + `induced_fit_gate.py`) died 0 of 4,
all on `minimum_distance_to_protein`, even though every clashing atom had
0.37-2.45 A of reach with the crystal core pinned. Mobile atoms that clash
everywhere they can reach mean the obstruction is not a rotamer and not a
torsion: **our cofolded pocket is simply too tight to hold the crystal binding
mode.** And `induced_fit_receptor.py` showed the converse on `350` -- give the
pocket the crystal's own conformation for the one offending residue and the pose
becomes admissible (pb22 1).

So: substitute EVERY pocket residue's distal sidechain with the donor crystal's,
wherever the residue identity is confirmed by the identity-verified CA pairing,
and re-gate. The pocket conformation we install is the one experimentally
observed to accommodate this ligand series.

⚠️ RISK, priced honestly. This is a far larger receptor change than `350`'s
three atoms, and `lDDT-LP` is currently 0.9786. The defence is that the true
structure for these compounds is a crystal of the same series in the same
crystal form, so the donor's pocket should be CLOSER to truth than a pocket our
model folded around a pose the crystal says is 5-8 A wrong. That is an argument,
not a measurement, and it is why nothing here ships without the gate.

⛔ Backbone and CB are never touched, so the fold, the chain trace and every
backbone-dependent metric are untouched.

Usage:
  .venv/Scripts/python.exe scripts/crystal_pocket_transplant.py [--radius 6.0]
"""
from __future__ import annotations

import argparse
import csv
import io
import pathlib
import sys
import tempfile

import numpy as np
from posebusters import PoseBusters
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from crystal_core_check import join_frames  # noqa: E402
from induced_fit_premise import atoms_by_res, number_map  # noqa: E402
from induced_fit_probe import NEAR_BB  # noqa: E402
from score_submission import (  # noqa: E402
    IDENTITY_CHECKS,
    PB_EXCLUDE_SUBSTR,
    ligand_mol,
    split_complex,
)

RDLogger.DisableLog("rdApp.*")
PROJECT = pathlib.Path(__file__).resolve().parent.parent
CP = PROJECT / "data/cofold_prod"
POSES = CP / "crystal_work/pdb"
ALIGNED = PROJECT / "data/library/aligned"
OUT = CP / "pocket_transplant"
CAND = ["blind_challenge_091", "blind_challenge_095", "blind_challenge_096",
        "blind_challenge_322", "blind_challenge_352"]


def gate(path: pathlib.Path, smi: str, buster, buster_id):
    with tempfile.TemporaryDirectory() as td:
        tmp = pathlib.Path(td)
        prot_p, lig_p = split_complex(path, tmp)
        mol, err = ligand_mol(lig_p, smi)
        if mol is None:
            return 0, 0, ["ligand build failed: %s" % err]
        row = buster.bust([mol], None, str(prot_p)).iloc[0].to_dict()
        base = [k for k in row if k not in IDENTITY_CHECKS
                and PB_EXCLUDE_SUBSTR not in k.lower()]
        bad = [k for k in base if not bool(row[k])]
        ok18 = not bad
        pb22, idbad = 0, []
        ref = Chem.AddHs(Chem.MolFromSmiles(smi))
        if AllChem.EmbedMolecule(ref, randomSeed=0xC0FFEE) == 0:
            ref = Chem.RemoveAllHs(ref)
            idrow = buster_id.bust([mol], ref, str(prot_p)).iloc[0].to_dict()
            present = [k for k in IDENTITY_CHECKS if k in idrow]
            if len(present) == len(IDENTITY_CHECKS):
                idbad = [k for k in present if not bool(idrow[k])]
                pb22 = int(ok18 and not idbad)
        return int(ok18), pb22, bad + idbad


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--radius", type=float, default=6.0)
    a = ap.parse_args()

    tmpl_of = {r["name"]: r["template"] for r in csv.DictReader(
        io.open(CP / "crystal_transplant.csv", encoding="utf-8"))}
    smiles = {r["Molecule_Name"]: r["SMILES"] for r in csv.DictReader(
        io.open(PROJECT / "data/test_blinded.csv", encoding="utf-8"))}
    buster = PoseBusters(config="dock", max_workers=0)
    buster_id = PoseBusters(config="redock", max_workers=0)
    OUT.mkdir(parents=True, exist_ok=True)

    print("Pocket transplant: donor crystal sidechains beyond CB, every "
          "identity-confirmed\nresidue with any atom within %.1f A of the "
          "ligand. Backbone + CB untouched.\n" % a.radius)
    rows = []
    for name in CAND:
        pose = POSES / ("%s.pdb" % name)
        ent = tmpl_of.get(name, "")
        tp = ALIGNED / ("%s.pdb" % ent.split("_")[0])
        print("=" * 72)
        print("%s   donor %s" % (name, ent))
        print("=" * 72)
        if not (pose.is_file() and tp.is_file()):
            print("  missing input"); continue
        jf = join_frames(pose, tp)
        if jf is None:
            print("  cannot join"); continue
        R, t, fit, npair, _m, ident = jf

        our_res, lig = atoms_by_res(pose)
        L = np.array([x[1] for x in lig])
        tm_res, _tl = atoms_by_res(tp)
        nmap = number_map(pose, tp)

        # pocket = residues with any heavy atom within radius of the ligand
        pocket = []
        for k, (resn, ats) in our_res.items():
            X = np.array([v[0] for v in ats.values()])
            if np.min(np.linalg.norm(
                    X[:, None, :] - L[None, :, :], axis=2)) <= a.radius:
                pocket.append(k)
        # build the substitution table
        subs, skipped = {}, []
        for k in pocket:
            resn = our_res[k][0]
            tgt = nmap.get(k)
            if tgt is None:
                skipped.append((k, resn, "unpaired")); continue
            tch, tnum, tresn = tgt
            if tresn != resn:
                skipped.append((k, resn, "donor %s" % tresn)); continue
            donor = tm_res.get((tch, tnum))
            if donor is None or donor[0] != resn:
                skipped.append((k, resn, "absent")); continue
            subs[k] = donor
        print("  join fit %.3f A / %d pairs / identity %.3f | pocket %d res | "
              "substitutable %d | skipped %d"
              % (fit, npair, ident, len(pocket), len(subs), len(skipped)))

        dst = OUT / ("%s.pdb" % name)
        moved, nat = [], 0
        with io.open(dst, "w", encoding="utf-8", newline="") as fh:
            for ln in io.open(pose, encoding="utf-8"):
                if ln[:6].strip() not in ("ATOM", "HETATM"):
                    fh.write(ln); continue
                nm = ln[12:16].strip()
                ch = ln[21]
                try:
                    num = int(ln[22:26])
                except ValueError:
                    fh.write(ln); continue
                k = (ch, num)
                if k not in subs or nm in NEAR_BB:
                    fh.write(ln); continue
                tx = subs[k][1].get(nm)
                if tx is None:
                    fh.write(ln); continue
                new = tx[0] @ R.T + t
                old = np.array([float(ln[30:38]), float(ln[38:46]),
                                float(ln[46:54])])
                moved.append(float(np.linalg.norm(new - old)))
                nat += 1
                fh.write("%s%8.3f%8.3f%8.3f%s"
                         % (ln[:30], new[0], new[1], new[2], ln[54:]))
        print("  substituted %d sidechain atoms | median shift %.2f A | "
              "max %.2f A" % (nat, float(np.median(moved)) if moved else 0.0,
                              max(moved) if moved else 0.0))
        pb18, pb22, bad = gate(dst, smiles[name], buster, buster_id)
        print("  pb18 %d | pb22 %d%s"
              % (pb18, pb22, ("  failures: " + ", ".join(bad)) if bad else ""))
        rows.append((name, len(subs), nat,
                     float(np.median(moved)) if moved else 0.0, pb18, pb22))
        print()

    print("=" * 72)
    print("RESULT")
    print("=" * 72)
    print("%-22s %-8s %-7s %-10s %-6s %s"
          % ("compound", "res sub", "atoms", "med shift", "pb18", "pb22"))
    for nm, nr, nat, md, p18, p22 in rows:
        print("%-22s %-8d %-7d %-10.2f %-6d %d" % (nm, nr, nat, md, p18, p22))
    k = sum(r[5] for r in rows)
    print()
    print("admissible after pocket transplant: %d of %d" % (k, len(rows)))
    with io.open(CP / "pocket_transplant.csv", "w", encoding="utf-8",
                 newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["name", "n_res_sub", "n_atoms", "median_shift",
                    "pb18", "pb22"])
        w.writerows(rows)
    print("-> %s" % (CP / "pocket_transplant.csv"))
    if k == 0:
        print()
        print("⛔ Even the crystal's own pocket cannot admit these poses.")
        print("   ⚠ Do NOT read this as a single mechanism -- measured, the")
        print("   residual overlaps decompose two ways (PLAN.md §8ao):")
        print("     * BACKBONE-blocked (322, 352): a backbone carbonyl is in")
        print("       the way and we will not move backbone.")
        print("     * DONOR-CONTRADICTED (091, 095, 096): the blocking atom is")
        print("       a sidechain the DONOR CRYSTAL ITSELF places there, so the")
        print("       transplanted pose puts a ligand atom where that very")
        print("       structure says protein sits. The MCS core maps but the")
        print("       molecule does not fit -- the corroboration covered the")
        print("       core and was silent about the rest.")
        print("   Binding-mode replacement is CLOSED for these compounds.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
