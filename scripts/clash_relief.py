"""PREREG_clash_relief.md: continuous sub-Angstrom relief of clash-only failures.

[STOP][STOP] This arm reopens a conclusion CLAUDE.md calls closed, and it does so
on a measurement. sec 8ao closed the clash ceiling with two DISCRETE experiments
(core-pinned conformer re-search 0/4, whole-pocket rotamer substitution 0/5).
But the failures are continuous and tiny: `359` misses admissibility by
**0.007 A** and 6 of 9 miss by under 0.4 A. A conformer re-embed moves atoms in
large jumps and a rotamer swap is a discrete flip; neither can deliver a
controlled 0.007 A nudge.

[*] And the standing objection does not apply. "The 57 misses average 3.2-4.2 A
so refinement cannot score" (F212) is about ACCURACY. This arm buys
ADMISSIBILITY on poses already built from external evidence.

Method, fixed by the prereg: find violating pairs under PoseBusters' own
criterion, move each offending ligand atom to a target just past the limit, then
MMFF-minimise with the violators restrained to their targets and every other
heavy atom held tightly in place. MMFF carries bond lengths, angles and internal
sterics, which the other pb18 checks then gate independently.

Acceptance: pb22 == 1 (via stereo_gate.py, INVOKED) AND max atom displacement
<= 0.60 A AND all-heavy RMSD <= 0.25 A AND d_cat <= 11.83 A AND unchanged CIP.

Usage:
  .venv/Scripts/python.exe scripts/clash_relief.py
  .venv/Scripts/python.exe scripts/clash_relief.py --control
"""
from __future__ import annotations

import argparse
import collections
import csv
import io
import pathlib
import subprocess
import sys

import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from induced_fit_probe import CUT, VDW  # noqa: E402
from site_audit_all400 import catalytic_atoms, load  # noqa: E402
from stereo_write_pdb import lig_line_indices, read_lig  # noqa: E402

RDLogger.DisableLog("rdApp.*")
PROJECT = pathlib.Path(__file__).resolve().parent.parent
CP = PROJECT / "data/cofold_prod"
BLIND = PROJECT / "data/test_blinded.csv"

# --- pre-registered constants -----------------------------------------------
MAX_ATOM_DISPL = 0.60    # A; a pose allowed to move far is a NEW prediction
MAX_RMSD = 0.25          # A; all-heavy-atom
DCAT_MAX = 11.83
# AMENDMENT 1: target a RELATIVE distance, not an absolute limit from my own
# radii table. PoseBusters' criterion is d / (vdw_i + vdw_j) < 0.75, and its
# radii sum runs ~1% LARGER than this VDW table (for 359: 3.2500 vs 3.22 A), so
# an absolute target computed here landed 0.022 A short of the real threshold.
TARGET_REL = 0.80        # push to this x sum_vdw -- ~6% over PB's 0.75
CHECK_REL = 0.79         # keep iterating while any pair is below this
ROUNDS = 12
STEP_CAP = 0.15          # A; per-round per-atom cap, so relief stays gentle
K_HOLD = 200.0           # kcal/mol/A^2 on atoms that must not move
K_TARGET = 100.0         # on atoms being pushed out of a clash
CLASH_ONLY = {"minimum_distance_to_protein", "volume_overlap_with_protein"}
CONTROL = ["039", "248", "336", "345", "349", "353", "360"]


def smiles_map():
    return {r["Molecule_Name"]: r["SMILES"]
            for r in csv.DictReader(io.open(BLIND, encoding="utf-8"))}


def protein_atoms(pdb: pathlib.Path):
    """Protein heavy atoms (everything that is not LIG), as (xyz, element)."""
    xyz, el = [], []
    for ln in io.open(pdb, encoding="utf-8"):
        if not ln.startswith(("ATOM  ", "HETATM")):
            continue
        if ln[17:20].strip() == "LIG":
            continue
        e = (ln[76:78].strip() or ln[12:16].strip()[:1]).upper()
        if e == "H":
            continue
        xyz.append([float(ln[30:38]), float(ln[38:46]), float(ln[46:54])])
        el.append(e)
    return np.array(xyz), el


def violations(P, rp, L, rl, rel=CUT):
    """Pairs with d < rel x (vdw_i + vdw_j). `rel` defaults to PoseBusters'
    own 0.75 so the REPORTED counts stay comparable with every earlier table;
    the relief LOOP calls it with CHECK_REL."""
    D = np.linalg.norm(P[:, None, :] - L[None, :, :], axis=2)
    thr = rel * (rp[:, None] + rl[None, :])
    ii, jj = np.where(D < thr)
    return ii, jj, D, thr


def cips(mol):
    return tuple(Chem.FindChiralCenters(mol, force=True,
                                        includeUnassigned=True,
                                        useLegacyImplementation=False)) \
        if hasattr(Chem, "FindChiralCenters") else tuple(
            Chem.FindMolChiralCenters(mol, force=True,
                                      includeUnassigned=True,
                                      useLegacyImplementation=False))


def relieve(mol: Chem.Mol, P: np.ndarray, rp: np.ndarray):
    """Iterative continuous relief. Returns (mol, n_round, hist)."""
    heavy = mol.GetNumAtoms()
    rl = np.array([VDW.get(a.GetSymbol().upper(), 1.70)
                   for a in mol.GetAtoms()])
    molh = Chem.AddHs(mol, addCoords=True)
    start = np.array(molh.GetConformer().GetPositions()[:heavy])
    hist = []

    for rnd in range(1, ROUNDS + 1):
        conf = molh.GetConformer()
        Lpos = np.array(conf.GetPositions()[:heavy])
        # iterate against CHECK_REL so the loop cannot stop just under the bar
        ii, jj, D, thr = violations(P, rp, Lpos, rl, rel=CHECK_REL)
        if not len(ii):
            hist.append((rnd - 1, 0, 0.0))
            break
        worst = float((thr[ii, jj] - D[ii, jj]).max())
        hist.append((rnd - 1, int(len(ii)), worst))

        # accumulate a relief vector per offending ligand atom
        push = collections.defaultdict(lambda: np.zeros(3))
        for i, j in zip(ii, jj):
            v = Lpos[j] - P[i]
            n = float(np.linalg.norm(v))
            if n < 1e-6:
                continue
            # aim at TARGET_REL x sum_vdw, above the CHECK_REL loop bound
            need = float(TARGET_REL * (rp[i] + rl[j]) - D[i, j])
            push[j] += (v / n) * need
        if not push:
            break

        moved_any = False
        for j, vec in push.items():
            m = float(np.linalg.norm(vec))
            if m < 1e-9:
                continue
            if m > STEP_CAP:
                vec = vec * (STEP_CAP / m)
            tgt = Lpos[j] + vec
            conf.SetAtomPosition(int(j), [float(v) for v in tgt])
            moved_any = True
        if not moved_any:
            break

        props = AllChem.MMFFGetMoleculeProperties(molh)
        if props is not None:
            ff = AllChem.MMFFGetMoleculeForceField(molh, props)
            for a in range(heavy):
                ff.MMFFAddPositionConstraint(
                    a, 0.0, K_TARGET if a in push else K_HOLD)
            try:
                ff.Minimize(maxIts=500)
            except Exception:  # noqa: BLE001
                pass

    conf = molh.GetConformer()
    end = np.array(conf.GetPositions()[:heavy])
    out = Chem.Mol(mol)
    oc = out.GetConformer()
    for a in range(heavy):
        oc.SetAtomPosition(a, [float(v) for v in end[a]])
    Chem.AssignStereochemistryFrom3D(out)
    d = np.linalg.norm(end - start, axis=1)
    return out, hist, float(d.max()), float(np.sqrt((d ** 2).mean()))


def write_relieved(src: pathlib.Path, mol: Chem.Mol, dst: pathlib.Path):
    """Rewrite ONLY the LIG coordinate columns; everything else byte-identical.

    [*] Atom order is the PDB's own: `read_lig` collects LIG atoms in file
    order, so mol atom i is the i-th LIG line.
    """
    lines, idx = lig_line_indices(src)
    if len(idx) != mol.GetNumAtoms():
        return False
    pos = mol.GetConformer().GetPositions()
    for k, li in enumerate(idx):
        ln = lines[li]
        x, y, z = pos[k]
        lines[li] = "%s%8.3f%8.3f%8.3f%s" % (ln[:30], x, y, z, ln[54:])
    io.open(dst, "w", encoding="utf-8", newline="").write("".join(lines))
    return True


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--control", action="store_true",
                    help="run the 7 pb22 PASSERS through the identical path")
    a = ap.parse_args()

    smiles = smiles_map()
    sources = {}

    if a.control:
        # [STOP][STOP][STOP] The filed null: if relief BREAKS a passer the arm is
        # unsafe at any yield. Identical code path, identical constants.
        for s in CONTROL:
            n = "blind_challenge_%s" % s
            sources[n] = CP / "crystal_work/pdb" / ("%s.pdb" % n)
        work = CP / "clash_relief_control"
        print("CONTROL: the %d poses that ALREADY pass pb22" % len(CONTROL))
    else:
        # candidate set BY RULE: pb22 failures whose failing checks are a
        # non-empty subset of the clash checks, and whose pose is on disk
        def harvest(csvp, posedir):
            got = {}
            if not (CP / csvp).is_file():
                return got
            for r in csv.DictReader(io.open(CP / csvp, encoding="utf-8")):
                if r.get("pb22") == "1":
                    continue
                note = r.get("note", "")
                bad = {c.strip() for c in note.replace("PB18:", "")
                       .replace("PB22:", "").split(",") if c.strip()}
                p = CP / posedir / ("%s.pdb" % r["name"])
                if bad and bad <= CLASH_ONLY and p.is_file():
                    got[r["name"]] = p
            return got
        sources.update(harvest("crystal_work/pb.csv", "crystal_work/pdb"))
        sources.update(harvest("graft_rescue_pb_authoritative.csv",
                               "graft_rescue_work/pdb"))
        work = CP / "clash_relief_work"
        expect = {"blind_challenge_%s" % s for s in
                  ("091", "095", "096", "146", "322", "350", "352",
                   "359", "369", "373")}
        assert set(sources) == expect, (
            "candidate set drifted: %s" % sorted(set(sources) ^ expect))
        print("CANDIDATES (pb22 failures on clash checks ONLY): %d"
              % len(sources))

    (work / "pdb").mkdir(parents=True, exist_ok=True)
    for old in (work / "pdb").glob("*.pdb"):
        old.unlink()

    print()
    print("%-22s %-9s %-9s %-9s %-9s %-7s %s"
          % ("compound", "pairs_in", "worst_def", "pairs_out", "max_displ",
             "rmsd", "CIP"))
    rows = []
    for name in sorted(sources):
        src = sources[name]
        tmpl = Chem.MolFromSmiles(smiles[name])
        mol = read_lig(src, tmpl)
        if mol is None:
            print("%-22s  ligand unreadable" % name)
            continue
        P, el = protein_atoms(src)
        rp = np.array([VDW.get(e, 1.70) for e in el])
        cip0 = cips(mol)

        out, hist, dmax, drms = relieve(mol, P, rp)
        pairs_in = hist[0][1] if hist else 0
        worst_in = hist[0][2] if hist else 0.0
        # final violation count, measured on the written geometry
        rl = np.array([VDW.get(at.GetSymbol().upper(), 1.70)
                       for at in out.GetAtoms()])
        ii, jj, _D, _t = violations(
            P, rp, np.array(out.GetConformer().GetPositions()), rl)
        cip1 = cips(out)
        same = (cip0 == cip1)
        ok = write_relieved(src, out, work / "pdb" / ("%s.pdb" % name))
        print("%-22s %-9d %-9.3f %-9d %-9.3f %-7.3f %s%s"
              % (name, pairs_in, worst_in, len(ii), dmax, drms,
                 "same" if same else "** CHANGED **",
                 "" if ok else "  (write FAILED)"))
        rows.append({"name": name, "pairs_in": pairs_in,
                     "worst_deficit": round(worst_in, 4),
                     "pairs_out": len(ii), "max_displ": round(dmax, 4),
                     "rmsd": round(drms, 4), "cip_same": int(same),
                     "rounds": len(hist), "written": int(ok)})

    # --- the authoritative gate, INVOKED not reimplemented ------------------
    print()
    gcsv = work / "pb.csv"
    gg = subprocess.run(
        [sys.executable, str(PROJECT / "scripts/stereo_gate.py"),
         "--dir", str(work / "pdb"), "--out", str(gcsv)],
        capture_output=True, text=True)
    grows = {r["name"]: r for r in csv.DictReader(
        io.open(gcsv, encoding="utf-8"))} if gcsv.is_file() else {}
    if not grows:
        print("GATE ERROR: %s" % (gg.stdout + gg.stderr)[-500:])
        return 1

    def d_cat(pdb):
        lig, _, bres = load(pdb)
        cat, _e = catalytic_atoms(bres)
        if cat is None or lig.size == 0:
            return None
        return float(np.linalg.norm(lig.mean(axis=0) - cat["ser"][0]))

    print("GATE -- filed rule: pb22==1 AND max_displ<=%.2f AND rmsd<=%.2f "
          "AND d_cat<=%.2f AND CIP unchanged"
          % (MAX_ATOM_DISPL, MAX_RMSD, DCAT_MAX))
    print("%-22s %-5s %-5s %-9s %-7s %-8s %-4s %s"
          % ("compound", "pb18", "pb22", "max_displ", "rmsd", "d_cat", "acc",
             "failed checks"))
    nacc = 0
    for r in rows:
        g = grows.get(r["name"], {})
        r["pb18"] = int(g.get("pb18") == "1")
        r["pb22"] = int(g.get("pb22") == "1")
        r["note"] = g.get("note", "")
        dc = d_cat(work / "pdb" / ("%s.pdb" % r["name"]))
        r["d_cat"] = "" if dc is None else round(dc, 3)
        r["accepted"] = int(
            r["pb22"] == 1 and r["cip_same"] == 1
            and r["max_displ"] <= MAX_ATOM_DISPL and r["rmsd"] <= MAX_RMSD
            and dc is not None and dc <= DCAT_MAX)
        nacc += r["accepted"]
        print("%-22s %-5d %-5d %-9.3f %-7.3f %-8s %-4s %s"
              % (r["name"], r["pb18"], r["pb22"], r["max_displ"], r["rmsd"],
                 r["d_cat"], "YES" if r["accepted"] else "-",
                 r["note"][:52]))

    out_csv = CP / ("clash_relief_control.csv" if a.control
                    else "clash_relief.csv")
    keys = ["name", "pairs_in", "worst_deficit", "pairs_out", "rounds",
            "max_displ", "rmsd", "cip_same", "pb18", "pb22", "d_cat",
            "accepted", "note"]
    with io.open(out_csv, "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=keys, extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow(r)
    print()
    if a.control:
        npass = sum(r["pb22"] for r in rows)
        print("CONTROL RESULT: %d of %d passers still pass pb22"
              % (npass, len(rows)))
        if npass < len(rows):
            print("[STOP][STOP] THE PROCEDURE BREAKS PASSERS -- filed stop rule "
                  "fires, the arm STOPS regardless of how many it fixed")
        else:
            print("[*] relief is safe on poses that were already admissible")
    else:
        print("ACCEPTED %d of %d" % (nacc, len(rows)))
        print("[STOP] 146 and 350 are measured but DO NOT SHIP from this arm "
              "(146's series pose is live; 350 has a receptor-side recovery)")
    print("wrote %s" % out_csv.relative_to(PROJECT))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
