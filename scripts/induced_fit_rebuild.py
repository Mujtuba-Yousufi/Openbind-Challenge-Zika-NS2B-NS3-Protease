"""Stage 1 (+ optional Stage 2) of PREREG_induced_fit_periphery.md.

Pin the CRYSTAL-DERIVED CORE of a clash-blocked transplant and re-search only
the remaining torsions, selecting against protein clash. The receptor is never
touched.

⭐ Core atoms are defined by external evidence, not by an MCS recomputation: an
atom is core when it lies within `CORE_D` of a donor-crystal heavy atom after
the identity-verified join (`induced_fit_blame.py`).

⛔ `maxAttempts=40` on every coordMap embed -- an uncapped one has spun for
70 min on a single compound in this project ([[coordmap-embed-spins-unbounded]]).

Stage 1 answers the pre-registered feasibility question: with the core held,
**how far can the clashing atom actually move?** If that is less than the
required relief, the atom is on a rigid fragment and the compound is dropped.

Usage:
  .venv/Scripts/python.exe scripts/induced_fit_rebuild.py            # Stage 1
  .venv/Scripts/python.exe scripts/induced_fit_rebuild.py --write    # + Stage 2
"""
from __future__ import annotations

import argparse
import csv
import io
import pathlib
import sys
import time

import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, rdMolAlign
from rdkit.Geometry import Point3D

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from build_template_library import kabsch  # noqa: E402
from crystal_core_check import join_frames, load_templates  # noqa: E402
from induced_fit_premise import atoms_by_res, flatten  # noqa: E402
from induced_fit_probe import CUT, VDW  # noqa: E402
from stereo_rebuild import split_lig  # noqa: E402

RDLogger.DisableLog("rdApp.*")
PROJECT = pathlib.Path(__file__).resolve().parent.parent
CP = PROJECT / "data/cofold_prod"
POSES = CP / "crystal_work/pdb"
ALIGNED = PROJECT / "data/library/aligned"
OUT = CP / "induced_fit"

CAND = ["blind_challenge_095", "blind_challenge_096",
        "blind_challenge_322", "blind_challenge_352"]
RELIEF = {"blind_challenge_095": 0.37, "blind_challenge_096": 0.38,
          "blind_challenge_322": 0.16, "blind_challenge_352": 0.74}
CORE_D = 0.5          # A; crystal-placed if this close to a donor heavy atom
CORE_TOL = 0.25       # A; prereg: core must stay this close after re-search
NCONF = 300
MAXATT = 40
MIN_SURVIVORS = 2     # prereg whole-arm kill


def prot_arrays(pose: pathlib.Path):
    res, lig = atoms_by_res(pose)
    pa = flatten(res)
    P = np.array([a[2] for a in pa])
    rp = np.array([VDW.get(a[3], 1.70) for a in pa])
    return pa, P, rp, lig


def nclash(L: np.ndarray, els, P, rp):
    rl = np.array([VDW.get(e, 1.70) for e in els])
    D = np.linalg.norm(P[:, None, :] - L[None, :, :], axis=2)
    thr = CUT * (rp[:, None] + rl[None, :])
    return int((D < thr).sum())


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--write", action="store_true")
    a = ap.parse_args()

    tmpl_of = {r["name"]: r["template"] for r in csv.DictReader(
        io.open(CP / "crystal_transplant.csv", encoding="utf-8"))}
    smiles = {r["Molecule_Name"]: r["SMILES"] for r in csv.DictReader(
        io.open(PROJECT / "data/test_blinded.csv", encoding="utf-8"))}
    tmpls = load_templates()

    print("Stage 1: core pinned (within %.1f A of a donor heavy atom), "
          "%d conformers,\nmaxAttempts=%d. Core must stay within %.2f A.\n"
          % (CORE_D, NCONF, MAXATT, CORE_TOL))
    rows = []
    for name in CAND:
        pose = POSES / ("%s.pdb" % name)
        ent = tmpl_of.get(name, "")
        tp = ALIGNED / ("%s.pdb" % ent.split("_")[0])
        tm = tmpls.get(ent)
        print("=" * 72)
        print("%s  donor %s   required relief %.2f A"
              % (name, ent, RELIEF[name]))
        print("=" * 72)
        if not (pose.is_file() and tp.is_file()) or tm is None:
            print("  missing input")
            continue
        jf = join_frames(pose, tp)
        if jf is None:
            print("  cannot join")
            continue
        R, t, fit, _n, _m, _i = jf
        D = tm.GetConformer().GetPositions() @ R.T + t

        q = Chem.RemoveAllHs(Chem.MolFromSmiles(smiles[name]))
        lig, _f = split_lig(pose, q)
        if lig is None:
            print("  split_lig failed")
            continue
        X0 = lig.GetConformer().GetPositions()
        els = [at.GetSymbol().upper() for at in lig.GetAtoms()]
        dmin = np.array([np.min(np.linalg.norm(D - x, axis=1)) for x in X0])
        core = np.where(dmin < CORE_D)[0]
        peri = np.where(dmin >= CORE_D)[0]
        print("  atoms %d | crystal-placed core %d | periphery %d (join fit "
              "%.3f A)" % (len(X0), len(core), len(peri), fit))
        if len(core) < 6:
            print("  ⛔ core too small to pin (%d)" % len(core))
            continue

        pa, P, rp, ligpdb = prot_arrays(pose)
        base_clash = nclash(X0, els, P, rp)
        # the clashing atoms, by index
        rl = np.array([VDW.get(e, 1.70) for e in els])
        Dm = np.linalg.norm(P[:, None, :] - X0[None, :, :], axis=2)
        thr = CUT * (rp[:, None] + rl[None, :])
        bad = sorted(set(np.where(Dm < thr)[1].tolist()))
        print("  baseline clashing pairs %d on ligand atoms %s"
              % (base_clash, bad))

        cmap = {int(i): Point3D(*X0[i]) for i in core}
        mol = Chem.Mol(lig)
        ps = AllChem.ETKDGv3()
        ps.randomSeed = 0xC0FFEE
        ps.maxIterations = 200
        t0 = time.time()
        cids = AllChem.EmbedMultipleConfs(
            mol, numConfs=NCONF, coordMap=cmap, maxAttempts=MAXATT,
            randomSeed=0xC0FFEE, useRandomCoords=False)
        print("  embedded %d/%d conformers in %.1f s"
              % (len(cids), NCONF, time.time() - t0))
        if not len(cids):
            print("  ⛔ no conformer satisfies the pinned core")
            rows.append((name, 0, 0.0, 0, False))
            continue

        best = None
        disp_max = 0.0
        clean = 0
        for cid in cids:
            Y = mol.GetConformer(cid).GetPositions()
            Rk, tk = kabsch(Y[core], X0[core])
            Y = Y @ Rk.T + tk
            crmsd = float(np.sqrt(((Y[core] - X0[core]) ** 2).sum(1).mean()))
            if crmsd > CORE_TOL:
                continue
            d = float(max(np.linalg.norm(Y[i] - X0[i]) for i in bad))
            disp_max = max(disp_max, d)
            nc = nclash(Y, els, P, rp)
            if nc == 0:
                clean += 1
            # keep the globally best pose: fewest clashes, then least movement.
            # ⚠ The pre-registered Stage 2 gate is pb22, NOT this vdW proxy,
            # so a pose with a residual proxy clash still has to be offered to
            # PoseBusters rather than discarded here.
            tot = float(np.sqrt(((Y - X0) ** 2).sum(1).mean()))
            if best is None or (nc, tot) < (best[3], best[0]):
                best = (tot, crmsd, Y.copy(), nc)
        feasible = disp_max >= RELIEF[name]
        print("  core-respecting conformers | max clashing-atom displacement "
              "%.2f A (need %.2f)" % (disp_max, RELIEF[name]))
        print("  clash-FREE conformers found: %d" % clean)
        if best:
            print("  best pose: %d proxy clashes, all-atom shift %.2f A, "
                  "core RMSD %.3f A" % (best[3], best[0], best[1]))
        print("  -> Stage 1 (filed rule: displacement >= relief): %s"
              % ("PASS" if feasible else
                 "⛔ RIGID: cannot reach the required relief"))
        rows.append((name, clean, disp_max, len(cids), bool(feasible),
                     best[3] if best else -1))
        if a.write and best is not None:
            OUT.mkdir(parents=True, exist_ok=True)
            m2 = Chem.Mol(lig)
            c = m2.GetConformer()
            for i in range(m2.GetNumAtoms()):
                c.SetAtomPosition(i, [float(v) for v in best[2][i]])
            Chem.MolToMolFile(m2, str(OUT / ("%s.sdf" % name)))
            print("  wrote %s" % (OUT / ("%s.sdf" % name)))
        print()

    print("=" * 72)
    print("STAGE 1 VERDICT (prereg: stop if fewer than %d survive)"
          % MIN_SURVIVORS)
    print("=" * 72)
    print("%-22s %-10s %-11s %-11s %s" % (
        "compound", "clashfree", "max disp", "min clash", "stage1"))
    for nm, clean, disp, _nc, ok, mn in rows:
        print("%-22s %-10d %-11.2f %-11d %s"
              % (nm, clean, disp, mn, "PASS" if ok else "RIGID"))
    surv = [r for r in rows if r[4]]
    print()
    print("survivors: %d of %d" % (len(surv), len(CAND)))
    if len(surv) < MIN_SURVIVORS:
        print("⛔ STOP per the pre-registration. Arm closed; record it.")
        return 1
    print("✅ Stage 1 passes -- proceed to Stage 2 (pb22 gate on the written "
          "poses).")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
