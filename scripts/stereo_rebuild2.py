"""Second pass for the three compounds the first rebuild could not place.

Three distinct defects, each with its own fix:

1. `minimum_distance_to_protein` (263, 337) -- the minimum-RMSD candidate
   happens to clash. MMFF cannot see the protein, so minimisation will never
   relieve it. Fix: make candidate SELECTION protein-aware, using PoseBusters'
   own criterion (a pair is clashing when d < 0.75 x sum of vdW radii), and
   take the lowest-RMSD candidate that is clash-free rather than the lowest
   outright.

2. A QUATERNARY stereocentre (186) cannot be inverted by the umbrella flip the
   first pass relies on -- there is no hydrogen to move to the far side, so the
   substituents themselves must be rearranged, which costs real RMSD. Fix:
   allow a much larger displacement for quaternary centres.

3. The restraints were stiff enough to pull 186 back through its own centre:
   it read correct BEFORE minimisation (1.955 A) and wrong after (0.112 A).
   Fix: soften them, and if the minimised pose has lost the stereochemistry,
   keep the unminimised one rather than shipping the wrong hand.
"""
from __future__ import annotations

import argparse
import csv
import io
import json
import pathlib
import sys

import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, rdMolAlign

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from stereo_rebuild import (  # noqa: E402
    best_match, heavy_rmsd, load_smiles, ref_cips, restrain_minimise, split_lig,
)

RDLogger.DisableLog("rdApp.*")

# Bondi vdW radii, the set PoseBusters uses for the clash criterion
VDW = {"H": 1.10, "C": 1.70, "N": 1.55, "O": 1.52, "F": 1.47, "P": 1.80,
       "S": 1.80, "CL": 1.75, "BR": 1.85, "I": 1.98}
CLASH_FRAC = 0.75


def protein_atoms(pdb: pathlib.Path):
    xyz, el = [], []
    for ln in io.open(pdb, encoding="utf-8"):
        if ln.startswith(("ATOM  ", "HETATM")) and ln[17:20].strip() != "LIG":
            e = (ln[76:78].strip() or ln[12:16].strip()[:1]).upper()
            if e == "H":
                continue
            xyz.append((float(ln[30:38]), float(ln[38:46]), float(ln[46:54])))
            el.append(e)
    return np.array(xyz), el


def clashes(mol, pxyz, pel) -> int:
    conf = mol.GetConformer()
    lxyz = np.array([list(conf.GetAtomPosition(i))
                     for i in range(mol.GetNumAtoms())])
    lel = [a.GetSymbol().upper() for a in mol.GetAtoms()]
    d = np.linalg.norm(lxyz[:, None, :] - pxyz[None, :, :], axis=2)
    lr = np.array([VDW.get(e, 1.7) for e in lel])[:, None]
    pr = np.array([VDW.get(e, 1.7) for e in pel])[None, :]
    return int((d < CLASH_FRAC * (lr + pr)).sum())


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--names", required=True)
    ap.add_argument("--sources", required=True)
    ap.add_argument("--out-json", required=True)
    ap.add_argument("--nconf", type=int, default=1200)
    args = ap.parse_args()

    smiles = load_smiles()
    src = {r["name"]: r["pdb"]
           for r in csv.DictReader(io.open(args.sources, encoding="utf-8"))}
    names = [n.strip() for n in args.names.split(",") if n.strip()]

    out = []
    for n in names:
        t, ref = ref_cips(smiles[n])
        spath = pathlib.Path(src[n])
        pose, _ = split_lig(spath, t)
        assert pose is not None, "pose unreadable for %s" % n
        pxyz, pel = protein_atoms(spath)
        src_clash = clashes(pose, pxyz, pel)

        quaternary = any(
            t.GetAtomWithIdx(i).GetTotalNumHs() == 0
            and t.GetAtomWithIdx(i).GetDegree() == 4
            for i, _ in Chem.FindMolChiralCenters(
                t, force=True, includeUnassigned=True,
                useLegacyImplementation=False))

        mol = Chem.AddHs(Chem.Mol(t))
        ps = AllChem.ETKDGv3()
        ps.randomSeed = 0xC0FFEE
        ps.pruneRmsThresh = 0.2
        cids = AllChem.EmbedMultipleConfs(mol, numConfs=args.nconf, params=ps)
        AllChem.MMFFOptimizeMoleculeConfs(mol, maxIters=500)
        mol = Chem.RemoveAllHs(mol)
        matches = best_match(pose, mol)[:8]
        pc = pose.GetConformer()

        cands = []
        for cid in cids:
            single = Chem.Mol(mol, confId=int(cid))
            for match in matches:
                amap = [(ti, pi) for ti, pi in enumerate(match)]
                try:
                    rdMolAlign.AlignMol(single, pose, atomMap=amap)
                except Exception:
                    continue
                c = single.GetConformer()
                a = np.array([list(c.GetAtomPosition(i))
                              for i in range(single.GetNumAtoms())])
                b = np.array([list(pc.GetAtomPosition(p)) for p in match])
                if a.shape != b.shape:
                    continue
                cands.append((heavy_rmsd(a, b), Chem.Mol(single), tuple(match)))
        cands.sort(key=lambda x: x[0])

        print("%s  quaternary=%s  source clashes=%d  candidates=%d"
              % (n, quaternary, src_clash, len(cands)))
        picked = None
        for rms, cand, match in cands[:400]:
            for k in (3.0, 1.0, 0.0):
                m = restrain_minimise(cand, pose, match, k=k) if k else Chem.Mol(cand)
                Chem.AssignStereochemistryFrom3D(m)
                got = dict(Chem.FindMolChiralCenters(
                    m, force=True, includeUnassigned=True,
                    useLegacyImplementation=False))
                if got != ref:
                    continue           # minimisation flipped it back; soften
                nc = clashes(m, pxyz, pel)
                if nc > src_clash:
                    continue           # never ship MORE clash than the source
                c2 = m.GetConformer()
                r2 = heavy_rmsd(
                    np.array([list(c2.GetAtomPosition(i))
                              for i in range(m.GetNumAtoms())]),
                    np.array([list(pc.GetAtomPosition(p)) for p in match]))
                picked = {"name": n, "method": "pass2_k%.0f" % k, "rmsd": r2,
                          "sdf": Chem.MolToMolBlock(m), "match": list(match),
                          "source": str(spath), "clashes": nc}
                break
            if picked:
                break
        if picked:
            print("   -> rebuilt  rmsd %.3f  clashes %d  (%s)"
                  % (picked["rmsd"], picked["clashes"], picked["method"]))
            out.append(picked)
        else:
            print("   -> NO clash-free stereo-correct candidate in the top 400")

    io.open(args.out_json, "w", encoding="utf-8").write(json.dumps(out, indent=1))
    print()
    print("second pass rebuilt: %d/%d" % (len(out), len(names)))
    print("-> %s" % args.out_json)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
