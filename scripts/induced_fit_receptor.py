"""The receptor-side route of PREREG_induced_fit_periphery.md: substitute the
DONOR CRYSTAL's own sidechain rotamer and re-gate.

Scope: `blind_challenge_350` only. Its single clash is **crystal-placed**
(ligand C3 sits 0.05 A from a donor heavy atom), so the crystal and our fold
genuinely disagree there and no ligand-side move is legitimate -- the external
evidence says the atom belongs where it is. `induced_fit_premise.py` showed the
donor's own ASP120 rotamer clears it (sidechain moves 4.28 A, proxy clashes
2 -> 0).

⚠️ UNLIKE the ligand-side arm, this CHANGES THE RECEPTOR, so it carries
`lDDT-LP` / `lDDT-PLI` risk that the ligand-side arm does not. The mitigating
argument is that the substituted rotamer is the experimentally observed one for
this ligand series, not a guess -- but it is still a change to a receptor
currently scoring `lDDT-LP = 0.9786`, and only backbone + CB are preserved.

⛔ Writes a candidate and gates it. Ships nothing.

Usage:
  .venv/Scripts/python.exe scripts/induced_fit_receptor.py
"""
from __future__ import annotations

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
    split_complex,
)

RDLogger.DisableLog("rdApp.*")
PROJECT = pathlib.Path(__file__).resolve().parent.parent
CP = PROJECT / "data/cofold_prod"
POSES = CP / "crystal_work/pdb"
ALIGNED = PROJECT / "data/library/aligned"
OUT = CP / "induced_fit"
NAME = "blind_challenge_350"
RESIDUE = ("B", 120, "ASP")


def main() -> int:
    tmpl_of = {r["name"]: r["template"] for r in csv.DictReader(
        io.open(CP / "crystal_transplant.csv", encoding="utf-8"))}
    smiles = {r["Molecule_Name"]: r["SMILES"] for r in csv.DictReader(
        io.open(PROJECT / "data/test_blinded.csv", encoding="utf-8"))}
    pose = POSES / ("%s.pdb" % NAME)
    ent = tmpl_of[NAME]
    tp = ALIGNED / ("%s.pdb" % ent.split("_")[0])
    print("%s  donor %s  substituting %s%d/%s sidechain beyond CB\n"
          % (NAME, ent, RESIDUE[2], RESIDUE[1], RESIDUE[0]))

    jf = join_frames(pose, tp)
    if jf is None:
        print("cannot join"); return 1
    R, t, fit, npair, _m, ident = jf
    print("join: fit %.3f A over %d CA pairs, identity %.3f"
          % (fit, npair, ident))

    tm_res, _tl = atoms_by_res(tp)
    nmap = number_map(pose, tp)
    key = (RESIDUE[0], RESIDUE[1])
    tgt = nmap.get(key)
    if tgt is None:
        print("⛔ no identity-verified pair for %s" % (key,)); return 1
    tch, tnum, tresn = tgt
    if tresn != RESIDUE[2]:
        print("⛔ donor has %s, not %s" % (tresn, RESIDUE[2])); return 1
    donor = tm_res.get((tch, tnum))
    if donor is None or donor[0] != RESIDUE[2]:
        print("⛔ donor residue absent"); return 1
    print("paired to donor %s%d/%s, identity confirmed" % (tresn, tnum, tch))

    # rewrite the pose PDB, replacing only this residue's distal sidechain
    OUT.mkdir(parents=True, exist_ok=True)
    dst = OUT / ("%s_receptor.pdb" % NAME)
    moved, kept = [], 0
    with io.open(dst, "w", encoding="utf-8", newline="") as fh:
        for ln in io.open(pose, encoding="utf-8"):
            if ln[:6].strip() not in ("ATOM", "HETATM"):
                fh.write(ln)
                continue
            nm = ln[12:16].strip()
            ch = ln[21]
            try:
                num = int(ln[22:26])
            except ValueError:
                fh.write(ln); continue
            if (ch, num) != key or nm in NEAR_BB:
                fh.write(ln)
                kept += 1
                continue
            tx = donor[1].get(nm)
            if tx is None:
                fh.write(ln); kept += 1; continue
            new = tx[0] @ R.T + t
            old = np.array([float(ln[30:38]), float(ln[38:46]),
                            float(ln[46:54])])
            moved.append((nm, float(np.linalg.norm(new - old))))
            fh.write("%s%8.3f%8.3f%8.3f%s"
                     % (ln[:30], new[0], new[1], new[2], ln[54:]))
    print("substituted atoms: %s"
          % ", ".join("%s %.2f A" % (n, d) for n, d in moved))
    print("unchanged atoms: %d" % kept)
    print("-> %s" % dst)

    # gate it with the production check logic
    buster = PoseBusters(config="dock", max_workers=0)
    buster_id = PoseBusters(config="redock", max_workers=0)
    with tempfile.TemporaryDirectory() as td:
        tmp = pathlib.Path(td)
        prot_p, lig_p = split_complex(dst, tmp)
        from score_submission import ligand_mol
        mol, err = ligand_mol(lig_p, smiles[NAME])
        if mol is None:
            print("⛔ ligand build failed: %s" % err); return 1
        row = buster.bust([mol], None, str(prot_p)).iloc[0].to_dict()
        base = [k for k in row if k not in IDENTITY_CHECKS
                and PB_EXCLUDE_SUBSTR not in k.lower()]
        bad = [k for k in base if not bool(row[k])]
        ok18 = not bad
        pb22 = 0
        idbad = []
        ref = Chem.AddHs(Chem.MolFromSmiles(smiles[NAME]))
        if AllChem.EmbedMolecule(ref, randomSeed=0xC0FFEE) == 0:
            ref = Chem.RemoveAllHs(ref)
            idrow = buster_id.bust([mol], ref, str(prot_p)).iloc[0].to_dict()
            present = [k for k in IDENTITY_CHECKS if k in idrow]
            if len(present) == len(IDENTITY_CHECKS):
                idbad = [k for k in present if not bool(idrow[k])]
                pb22 = int(ok18 and not idbad)
    print()
    print("pb18 %d | pb22 %d" % (int(ok18), pb22))
    if bad:
        print("  PB18 failures: %s" % ", ".join(bad))
    if idbad:
        print("  PB22 failures: %s" % ", ".join(idbad))
    print()
    if pb22:
        print("✅ ADMISSIBLE. %s becomes a crystal-corroborated, admissible"
              % NAME)
        print("   binding-mode replacement -- but it is ONE compound, so it is")
        print("   banked to stack onto a future archive, not spent on a slot.")
        print("   ⚠️ It changes the receptor; price the lDDT risk before using.")
        return 0
    print("⛔ still inadmissible: the receptor-side route is closed too.")
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
