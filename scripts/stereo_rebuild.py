"""Construct a stereochemically correct pose for compounds no pool can gate.

## Why a new script and not `chirality_swap.py`

That script SWAPS: it looks for another pose in the pool that already passes
pb22. For these 16 compounds there is none -- every sample of both engines
carries the wrong hand at the same centre (0/10 CIP-correct in the Protenix
pool, verified straight off the 3D coordinates, not through PoseBusters). The
engines' handedness is also near-deterministic per compound (45 of 84 chiral
compounds read 0/10, 26 read 10/10, only 13 are mixed), so re-sampling the same
engine cannot help either. The pose has to be BUILT.

## Method

For each compound, take the best source pose and re-embed the molecule from its
reference SMILES -- which carries the correct stereochemistry -- as close to
that pose as the chirality constraint allows:

  A. all-heavy-atom coordMap embedding: distance geometry is asked to satisfy
     the correct parity AND the pose coordinates at once, so it settles at the
     minimum displacement that fixes the centre;
  B. fallback: enumerate conformers of the correct isomer and keep the one that
     best overlays the pose.

Then MMFF-minimise under harmonic position restraints toward the source pose,
so internal geometry is clean without the pose drifting.

Nothing here is trusted: every output is re-read, its CIP codes are recomputed
from the written coordinates, and a pose whose stereochemistry is still wrong
is DROPPED rather than shipped.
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
from rdkit.Chem import AllChem, rdMolAlign, rdMolTransforms  # noqa: F401
from rdkit.Geometry import Point3D

RDLogger.DisableLog("rdApp.*")

PROJECT = pathlib.Path(__file__).resolve().parent.parent
OUT = PROJECT / "data/cofold_prod"
BLIND = PROJECT / "data/test_blinded.csv"
PX_POOL = pathlib.Path("<WINHOME>/px_prod/pdb400")


def load_smiles() -> dict:
    with io.open(BLIND, encoding="utf-8") as fh:
        return {r["Molecule_Name"]: r["SMILES"] for r in csv.DictReader(fh)}


def ref_cips(smi: str):
    t = Chem.MolFromSmiles(smi)
    Chem.AssignStereochemistry(t, cleanIt=True, force=True)
    return t, dict(Chem.FindMolChiralCenters(
        t, force=True, includeUnassigned=True, useLegacyImplementation=False))


def split_lig(pdb: pathlib.Path, template):
    """Ligand as an RWMol with pose coordinates, bond orders from the template.

    Returns (mol, pdb_atom_indices) so the written file can keep atom order.
    """
    cplx = Chem.MolFromPDBFile(str(pdb), removeHs=False, sanitize=False)
    if cplx is None:
        return None, None
    lig, amap, order = Chem.RWMol(), {}, []
    src = cplx.GetConformer()
    for a in cplx.GetAtoms():
        if a.GetPDBResidueInfo().GetResidueName().strip() == "LIG":
            amap[a.GetIdx()] = lig.AddAtom(Chem.Atom(a.GetAtomicNum()))
            order.append(a.GetIdx())
    for b in cplx.GetBonds():
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        if i in amap and j in amap:
            lig.AddBond(amap[i], amap[j], b.GetBondType())
    conf = Chem.Conformer(lig.GetNumAtoms())
    for o, nw in amap.items():
        conf.SetAtomPosition(nw, src.GetAtomPosition(o))
    m = lig.GetMol()
    m.AddConformer(conf, assignId=True)
    try:
        Chem.SanitizeMol(m)
        m = AllChem.AssignBondOrdersFromTemplate(template, m)
    except Exception:
        return None, None
    m = Chem.RemoveAllHs(m)
    Chem.AssignStereochemistryFrom3D(m)
    return m, order


def best_match(target, probe):
    """Atom map probe->target minimising nothing yet; symmetry-aware list."""
    ms = target.GetSubstructMatches(probe, uniquify=False,
                                    useChirality=False, maxMatches=2000)
    return ms


def heavy_rmsd(a_pos, b_pos):
    d = a_pos - b_pos
    return float(np.sqrt((d * d).sum(axis=1).mean()))


def embed_coordmap(template, pose, seeds=(0xC0FFEE, 7, 101, 2024, 31337)):
    """Method A -- correct parity AND pose coordinates in one embedding."""
    best = None
    pose_conf = pose.GetConformer()
    for match in best_match(pose, template)[:8]:
        cmap = {ti: pose_conf.GetAtomPosition(pi)
                for ti, pi in enumerate(match)}
        for sd in seeds:
            # coordMap is an EmbedMolecule kwarg; ETKDGv3 params do not carry
            # it. AddHs appends hydrogens, so heavy-atom indices are preserved
            # and the map stays valid.
            mol = Chem.AddHs(Chem.Mol(template))
            if AllChem.EmbedMolecule(
                    mol, coordMap=dict(cmap), randomSeed=sd,
                    useRandomCoords=True, useBasicKnowledge=True,
                    enforceChirality=True, maxAttempts=50) != 0:
                continue
            mol = Chem.RemoveAllHs(mol)
            r = score_candidate(mol, pose, match)
            if r and (best is None or r[0] < best[0]):
                best = r
    return best


def embed_conformers(template, pose, n=400, seed=0xC0FFEE):
    """Method B -- enumerate the correct isomer, keep the best overlay."""
    mol = Chem.AddHs(Chem.Mol(template))
    ps = AllChem.ETKDGv3()
    ps.randomSeed = seed
    ps.pruneRmsThresh = 0.25
    cids = AllChem.EmbedMultipleConfs(mol, numConfs=n, params=ps)
    if not len(cids):
        return None
    AllChem.MMFFOptimizeMoleculeConfs(mol, maxIters=400)
    mol = Chem.RemoveAllHs(mol)
    best = None
    matches = best_match(pose, mol)[:8]
    for cid in cids:
        single = Chem.Mol(mol, confId=int(cid))
        for match in matches:
            amap = [(ti, pi) for ti, pi in enumerate(match)]
            try:
                rdMolAlign.AlignMol(single, pose, atomMap=amap)
            except Exception:
                continue
            r = score_candidate(single, pose, match)
            if r and (best is None or r[0] < best[0]):
                best = r
    return best


def score_candidate(mol, pose, match):
    """RMSD of the candidate to the pose over the matched heavy atoms."""
    if mol.GetNumConformers() == 0:
        return None
    c, pc = mol.GetConformer(), pose.GetConformer()
    try:
        a = np.array([list(c.GetAtomPosition(ti)) for ti in range(mol.GetNumAtoms())])
        b = np.array([list(pc.GetAtomPosition(pi)) for pi in match])
    except Exception:
        return None
    if a.shape != b.shape:
        return None
    return (heavy_rmsd(a, b), Chem.Mol(mol), tuple(match))


def restrain_minimise(mol, pose, match, k=12.0, iters=800):
    """MMFF with harmonic restraints to the pose: clean geometry, no drift."""
    mh = Chem.AddHs(mol, addCoords=True)
    props = AllChem.MMFFGetMoleculeProperties(mh)
    if props is None:
        return mol
    ff = AllChem.MMFFGetMoleculeForceField(mh, props)
    pc = pose.GetConformer()
    for ti, pi in enumerate(match):
        p = pc.GetAtomPosition(pi)
        idx = ff.AddExtraPoint(p.x, p.y, p.z, fixed=True) - 1
        ff.AddDistanceConstraint(idx, ti, 0.0, 0.0, k)
    ff.Initialize()
    ff.Minimize(maxIts=iters)
    out = Chem.RemoveAllHs(mh)
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--names", default="")
    ap.add_argument("--sources", required=True,
                    help="csv: name,pdb  -- the source pose per compound")
    ap.add_argument("--out-json", required=True)
    args = ap.parse_args()

    smiles = load_smiles()
    src = {}
    with io.open(args.sources, encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            src[r["name"]] = r["pdb"]
    names = [n.strip() for n in args.names.split(",") if n.strip()] or sorted(src)

    results = []
    print("%-22s %7s %8s %8s %s" % ("compound", "method", "rmsd", "stereo", "note"))
    for n in names:
        t, ref = ref_cips(smiles[n])
        pose, _order = split_lig(pathlib.Path(src[n]), t)
        if pose is None:
            print("%-22s %7s %8s %8s %s" % (n, "-", "-", "-", "pose unreadable"))
            continue
        cands = []
        a = embed_coordmap(t, pose)
        if a:
            cands.append(("coordMap", a))
        b = embed_conformers(t, pose)
        if b:
            cands.append(("confs", b))
        picked = None
        for meth, (rms, mol, match) in sorted(cands, key=lambda x: x[1][0]):
            fixed = restrain_minimise(mol, pose, match)
            Chem.AssignStereochemistryFrom3D(fixed)
            got = dict(Chem.FindMolChiralCenters(
                fixed, force=True, includeUnassigned=True,
                useLegacyImplementation=False))
            ok = got == ref
            pc = pose.GetConformer()
            fc = fixed.GetConformer()
            rms2 = heavy_rmsd(
                np.array([list(fc.GetAtomPosition(i))
                          for i in range(fixed.GetNumAtoms())]),
                np.array([list(pc.GetAtomPosition(p)) for p in match]))
            print("%-22s %7s %8.3f %8s %s"
                  % (n, meth, rms2, "OK" if ok else "WRONG",
                     "pre-min %.3f" % rms))
            if ok and (picked is None or rms2 < picked["rmsd"]):
                picked = {"name": n, "method": meth, "rmsd": rms2,
                          "sdf": Chem.MolToMolBlock(fixed),
                          "match": list(match), "source": src[n]}
        if picked is None:
            print("%-22s %7s %8s %8s %s" % (n, "-", "-", "FAIL",
                                            "no stereo-correct candidate"))
        else:
            results.append(picked)

    io.open(args.out_json, "w", encoding="utf-8").write(
        json.dumps(results, indent=1))
    print()
    print("rebuilt with correct stereochemistry: %d/%d" % (len(results), len(names)))
    print("-> %s" % args.out_json)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
