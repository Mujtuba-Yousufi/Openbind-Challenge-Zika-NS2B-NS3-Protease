"""Third pass: rebuild a QUATERNARY stereocentre by anchoring part of the molecule.

Why passes 1 and 2 could not do this (`blind_challenge_186`, the last certain
zero in the submission):

A quaternary centre has no hydrogen to send to the far side, so the umbrella
flip that rebuilt the other 15 compounds at 0.11-0.50 A is geometrically
unavailable. Inverting it means genuinely exchanging two substituents. For 186
the centre carries two ring bonds and two exocyclic arms -- `CNC=O` (4 atoms)
and `Nc1ccc2c(c1)CNC2` (10 atoms) -- so **14 of its 24 heavy atoms must move.**

Pass 2 scored candidates by all-heavy RMSD to the source pose and restrained
every matched atom to it. Both of those fight the inversion: the score charges
the candidate for 58 % of the molecule that *cannot* stay, and the restraints
pull the centre back through itself (recorded at the time: correct at 1.955 A
before minimisation, wrong at 0.112 A after).

⭐ The fix is to pick an ANCHOR -- a rigid substructure whose position we keep --
then align, score and restrain on the anchor ONLY, letting the arms relax
wherever the correct parity puts them.

Two anchors are plausible and we do not get to assume which binds:

  `core` -- the fused ring system carrying the centre, plus the chloride
            (10 atoms: chlorophenyl + cyclopentane)
  `arm`  -- the largest exocyclic branch (10 atoms: the aminoisoindoline)

Both are generated, both face the same gate, and `all` is run as a control so
the pass-2 failure is reproduced rather than asserted.

⛔ RMSD to the source is NOT a quality measure here. It is a least-commitment
tie-break. The 90 % scoring rate measured for the other 15 rebuilds does NOT
transfer: those preserved the binding mode almost exactly, and this one cannot.
What the gate guarantees is only that the pose stops being a certain zero.

Usage:
  python scripts/stereo_rebuild3.py --name blind_challenge_186 \
      --out-json data/cofold_prod/stereo_repair_pass3.json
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
    best_match, heavy_rmsd, load_smiles, ref_cips, split_lig,
)
from stereo_rebuild2 import clashes, protein_atoms  # noqa: E402

RDLogger.DisableLog("rdApp.*")

PROJECT = pathlib.Path(__file__).resolve().parent.parent
SHIPPED = PROJECT / "data/cofold_prod/submission_stereo"


def ring_system(t, centre):
    """The fused ring component containing `centre`."""
    rings = [set(r) for r in t.GetRingInfo().AtomRings()]
    comp = {centre}
    changed = True
    while changed:
        changed = False
        for r in rings:
            if r & comp and not r <= comp:
                comp |= r
                changed = True
    return comp


def exocyclic_branches(t, centre, comp):
    """Atom sets of the branches leaving `centre` outside the ring system."""
    out = []
    for nb in t.GetAtomWithIdx(centre).GetNeighbors():
        if nb.GetIdx() in comp:
            continue
        seen, stack = {nb.GetIdx()}, [nb.GetIdx()]
        while stack:
            a = stack.pop()
            for m in t.GetAtomWithIdx(a).GetNeighbors():
                j = m.GetIdx()
                if j not in seen and j != centre:
                    seen.add(j)
                    stack.append(j)
        out.append(seen)
    out.sort(key=len, reverse=True)
    return out


def anchor_sets(t, centre):
    comp = ring_system(t, centre)
    core = set(comp)
    for i in sorted(comp):
        for n in t.GetAtomWithIdx(i).GetNeighbors():
            if n.GetIdx() not in comp and n.GetDegree() == 1:
                core.add(n.GetIdx())
    sets = {"core": sorted(core | {centre})}
    br = exocyclic_branches(t, centre, comp)
    if br:
        sets["arm"] = sorted(br[0] | {centre})
    sets["all"] = list(range(t.GetNumAtoms()))
    return sets, comp, br


def restrain_subset(mol, pose, match, keep, k, iters=800):
    """MMFF restrained to the pose on `keep` (template indices) ONLY.

    The rest of the molecule relaxes freely -- that is the whole point: the
    arms have to move for the parity to be correct, so restraining them is
    restraining the inversion itself.
    """
    mh = Chem.AddHs(mol, addCoords=True)
    props = AllChem.MMFFGetMoleculeProperties(mh)
    if props is None:
        return Chem.Mol(mol)
    ff = AllChem.MMFFGetMoleculeForceField(mh, props)
    pc = pose.GetConformer()
    keep = set(keep)
    for ti, pi in enumerate(match):
        if ti not in keep:
            continue
        p = pc.GetAtomPosition(pi)
        idx = ff.AddExtraPoint(p.x, p.y, p.z, fixed=True) - 1
        ff.AddDistanceConstraint(idx, ti, 0.0, 0.0, k)
    ff.Initialize()
    ff.Minimize(maxIts=iters)
    return Chem.RemoveAllHs(mh)


def subset_rmsd(mol, pose, match, idxs):
    c, pc = mol.GetConformer(), pose.GetConformer()
    a = np.array([list(c.GetAtomPosition(i)) for i in idxs])
    b = np.array([list(pc.GetAtomPosition(match[i])) for i in idxs])
    return heavy_rmsd(a, b)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--name", required=True)
    ap.add_argument("--out-json", required=True)
    ap.add_argument("--nconf", type=int, default=2000)
    ap.add_argument("--top", type=int, default=600)
    a = ap.parse_args()

    name = a.name
    smiles = load_smiles()[name]
    t, ref = ref_cips(smiles)
    centres = [i for i, _ in Chem.FindMolChiralCenters(
        t, force=True, includeUnassigned=True, useLegacyImplementation=False)]
    assert len(centres) == 1, "expected one stereocentre, got %d" % len(centres)
    centre = centres[0]
    at = t.GetAtomWithIdx(centre)
    quaternary = at.GetTotalNumHs() == 0 and at.GetDegree() == 4
    print("%s  %s" % (name, smiles))
    print("  stereocentre idx %d, target CIP %s, quaternary=%s, in ring=%s"
          % (centre, ref[centre], quaternary, at.IsInRing()))

    spath = SHIPPED / ("%s.pdb" % name)
    assert spath.is_file(), "shipped pose not found: %s" % spath
    pose, _ = split_lig(spath, t)
    assert pose is not None, "pose unreadable"
    Chem.AssignStereochemistryFrom3D(pose)
    got = dict(Chem.FindMolChiralCenters(
        pose, force=True, includeUnassigned=True,
        useLegacyImplementation=False))
    print("  shipped pose CIP %s vs reference %s" % (got, ref))
    assert got != ref, "the shipped pose is ALREADY correct -- nothing to fix"

    pxyz, pel = protein_atoms(spath)
    src_clash = clashes(pose, pxyz, pel)
    print("  receptor heavy atoms %d, source clashes %d" % (len(pxyz), src_clash))

    sets, comp, br = anchor_sets(t, centre)
    print("  ring system %s" % sorted(comp))
    for i, b in enumerate(br):
        print("  branch %d (%d atoms): %s"
              % (i, len(b), Chem.MolFragmentToSmiles(t, atomsToUse=sorted(b))))
    for k, v in sets.items():
        print("  anchor %-5s %2d atoms %s" % (k, len(v), v))

    mol = Chem.AddHs(Chem.Mol(t))
    ps = AllChem.ETKDGv3()
    ps.randomSeed = 0xC0FFEE
    ps.pruneRmsThresh = 0.15
    cids = list(AllChem.EmbedMultipleConfs(mol, numConfs=a.nconf, params=ps))
    AllChem.MMFFOptimizeMoleculeConfs(mol, maxIters=500)
    mol = Chem.RemoveAllHs(mol)
    print("  embedded %d conformers" % len(cids))

    matches, seen = [], set()
    for m in best_match(pose, t):
        if m not in seen:
            seen.add(m)
            matches.append(m)
        if len(matches) >= 8:
            break
    print("  substructure maps %d" % len(matches))

    results, records = {}, []
    for aname, keep in sets.items():
        cands = []
        for cid in cids:
            for match in matches:
                single = Chem.Mol(mol, confId=int(cid))
                amap = [(i, match[i]) for i in keep]
                try:
                    rdMolAlign.AlignMol(single, pose, atomMap=amap)
                except Exception:
                    continue
                cands.append((subset_rmsd(single, pose, match, keep),
                              Chem.Mol(single), match))
        cands.sort(key=lambda x: x[0])

        passers = []
        for rms, cand, match in cands[:a.top]:
            for k in (3.0, 1.0, 0.3, 0.0):
                m = (restrain_subset(cand, pose, match, keep, k) if k
                     else Chem.Mol(cand))
                Chem.AssignStereochemistryFrom3D(m)
                cip = dict(Chem.FindMolChiralCenters(
                    m, force=True, includeUnassigned=True,
                    useLegacyImplementation=False))
                if cip != ref:
                    continue
                nc = clashes(m, pxyz, pel)
                if nc > src_clash:
                    continue
                a_rms = subset_rmsd(m, pose, match, keep)
                t_rms = subset_rmsd(m, pose, match, range(t.GetNumAtoms()))
                passers.append({
                    "name": name, "source": str(spath),
                    "anchor": aname, "k": k,
                    "anchor_rmsd": a_rms,
                    "all_rmsd": t_rms,
                    # `rmsd` and `method` are the keys stereo_write_pdb.py
                    # reports on; passes 1-2 emitted them, so keep the
                    # contract rather than let the writer drop the record.
                    "rmsd": t_rms,
                    "method": "pass3_anchor_%s_k%.1f" % (aname, k),
                    "clashes": nc, "sdf": Chem.MolToMolBlock(m),
                    "match": list(match),
                })
                break
        passers.sort(key=lambda d: (d["clashes"], d["all_rmsd"]))
        results[aname] = passers
        if passers:
            b0 = passers[0]
            print("  anchor %-5s candidates %5d  gate-passing %4d  "
                  "best: anchor %.3f A  all-heavy %.3f A  clashes %d (k=%.1f)"
                  % (aname, len(cands), len(passers), b0["anchor_rmsd"],
                     b0["all_rmsd"], b0["clashes"], b0["k"]))
        else:
            print("  anchor %-5s candidates %5d  gate-passing    0  "
                  "-> NO stereo-correct clash-free pose" % (aname, len(cands)))
        records.extend(passers[:5])

    print()
    live = {k: v for k, v in results.items() if v and k != "all"}
    if not live:
        print("FAILED: no anchor produced a gate-passing pose")
    else:
        best_anchor = min(live, key=lambda k: (live[k][0]["clashes"],
                                               live[k][0]["all_rmsd"]))
        b = live[best_anchor][0]
        print("SELECTED anchor=%s  all-heavy RMSD %.3f A  clashes %d (source %d)"
              % (best_anchor, b["all_rmsd"], b["clashes"], src_clash))
        print("  least-commitment tie-break only; RMSD is not a quality measure")
        records = [b] + [r for r in records if r is not b]

    io.open(a.out_json, "w", encoding="utf-8").write(json.dumps(records, indent=1))
    print("-> %s  (%d records, best first)" % (a.out_json, len(records)))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
