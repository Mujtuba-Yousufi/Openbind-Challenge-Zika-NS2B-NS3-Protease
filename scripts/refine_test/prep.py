"""Perturb-and-recover test bed: real ZIKV holo pockets, real ligands.

Receptor = the crystal protein with LIG stripped.  Probe = the crystal ligand
displaced by a KNOWN heavy-atom RMSD.  A refinement that cannot pull these
back is not going to fix a co-folded pose.
"""
from __future__ import annotations
import csv, io, json, pathlib, sys
import numpy as np
from rdkit import Chem, RDLogger
RDLogger.DisableLog("rdApp.*")

PROJ = pathlib.Path(__file__).resolve().parents[2]
LIB  = PROJ / "data" / "library"
OUT  = pathlib.Path(__file__).resolve().parent
N_MAX   = 60
TARGETS = [0.0, 1.0, 1.5, 2.0, 3.0]
SEED    = 20261203


def rot(axis, ang):
    axis = axis / np.linalg.norm(axis)
    K = np.array([[0, -axis[2], axis[1]],
                  [axis[2], 0, -axis[0]],
                  [-axis[1], axis[0], 0]])
    return np.eye(3) + np.sin(ang)*K + (1-np.cos(ang))*(K @ K)


def perturb(xyz, target, rng, f_rot=0.7):
    """Rotate about the centroid, then translate, to hit `target` RMSD."""
    if target == 0.0:
        return xyz.copy(), 0.0
    cen = xyz.mean(0)
    axis = rng.normal(size=3)
    lo, hi = 0.0, np.pi
    want = f_rot * target
    for _ in range(60):                      # bisect the angle
        mid = 0.5*(lo+hi)
        moved = (xyz - cen) @ rot(axis, mid).T + cen
        r = np.sqrt(((moved-xyz)**2).sum(1).mean())
        if r < want:
            lo = mid
        else:
            hi = mid
    moved = (xyz - cen) @ rot(axis, 0.5*(lo+hi)).T + cen
    r_rot = np.sqrt(((moved-xyz)**2).sum(1).mean())
    # translation is orthogonal to a centroid-preserving rotation
    rem = target**2 - r_rot**2
    if rem > 0:
        d = rng.normal(size=3); d /= np.linalg.norm(d)
        moved = moved + d*np.sqrt(rem)
    return moved, np.sqrt(((moved-xyz)**2).sum(1).mean())


def main() -> int:
    rows = list(csv.DictReader(io.open(LIB/"library.csv", encoding="utf-8")))
    keep = []
    for r in rows:
        if r["site"] != "0":
            continue
        try:
            nh = int(r["n_heavy"])
        except ValueError:
            continue
        if not (15 <= nh <= 40):
            continue
        pdb = LIB/"aligned"/(r["entry"]+".pdb")
        sdf = LIB/"ligands"/(r["entry"]+".sdf")
        if pdb.is_file() and sdf.is_file():
            keep.append((r["entry"], nh))
    keep.sort()
    keep = keep[:N_MAX]
    print("templates in site 0 with 15-40 heavy atoms: %d" % len(keep))

    (OUT/"rec").mkdir(exist_ok=True)
    (OUT/"probe").mkdir(exist_ok=True)
    rng = np.random.default_rng(SEED)
    man = []
    for entry, nh in keep:
        mol = Chem.MolFromMolFile(str(LIB/"ligands"/(entry+".sdf")),
                                  removeHs=True, sanitize=True)
        if mol is None or mol.GetNumConformers() == 0:
            print("  skip %s: ligand will not parse" % entry); continue
        if mol.GetNumAtoms() < 10:
            continue
        # receptor: strip every HETATM named LIG, keep protein
        lines = [l for l in io.open(LIB/"aligned"/(entry+".pdb"),
                                    encoding="utf-8").read().splitlines()
                 if l.startswith(("ATOM", "TER")) and l[17:20].strip() != "LIG"]
        io.open(OUT/"rec"/(entry+".pdb"), "w", encoding="utf-8").write(
            "\n".join(lines) + "\nEND\n")

        conf = mol.GetConformer()
        xyz0 = np.array(conf.GetPositions())
        Chem.MolToMolFile(mol, str(OUT/"probe"/("%s_ref.sdf" % entry)))
        for t in TARGETS:
            moved, got = perturb(xyz0, t, rng)
            m2 = Chem.Mol(mol)
            c2 = m2.GetConformer()
            for i in range(m2.GetNumAtoms()):
                c2.SetAtomPosition(i, moved[i].tolist())
            tag = "%s_d%.1f" % (entry, t)
            Chem.MolToMolFile(m2, str(OUT/"probe"/(tag+".sdf")))
            man.append(dict(entry=entry, n_heavy=int(nh), target=t,
                            start_rmsd=round(float(got), 4), tag=tag))
    io.open(OUT/"manifest.json", "w", encoding="utf-8").write(json.dumps(man, indent=1))
    print("wrote %d probes over %d receptors" % (len(man), len({m['entry'] for m in man})))
    err = [m for m in man if abs(m["start_rmsd"] - m["target"]) > 0.02]
    print("perturbation accuracy: %d of %d off target by >0.02 A" % (len(err), len(man)))
    return 0


raise SystemExit(main())
