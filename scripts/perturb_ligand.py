"""Displace the LIG residue in a submission PDB by a known amount.

Used to calibrate the scorer: for a pure translation by vector v the
heavy-atom RMSD is exactly |v|, so BiSyRMSD must return |v| (or less, if
ligand symmetry admits a better atom mapping). Rotation mode rotates about the
ligand centroid, which leaves the centroid fixed and probes orientation error
rather than position error.

The induced naive (non-symmetry-corrected) heavy-atom RMSD is printed so the
caller can compare it against what the scorer reports.

Usage:
  python perturb_ligand.py --in ref.pdb --out moved.pdb --translate 1.5
  python perturb_ligand.py --in ref.pdb --out moved.pdb --rotate 30
"""
from __future__ import annotations

import argparse
import math
import sys

import gemmi
import numpy as np


def lig_residues(st: gemmi.Structure):
    for chain in st[0]:
        for res in chain:
            if res.name == "LIG":
                yield res


def heavy_coords(res) -> np.ndarray:
    return np.array(
        [[a.pos.x, a.pos.y, a.pos.z] for a in res
         if a.element != gemmi.Element("H")]
    )


def rotation_matrix(axis: np.ndarray, angle_deg: float) -> np.ndarray:
    axis = axis / np.linalg.norm(axis)
    a = math.radians(angle_deg)
    x, y, z = axis
    c, s = math.cos(a), math.sin(a)
    C = 1 - c
    return np.array([
        [x * x * C + c,     x * y * C - z * s, x * z * C + y * s],
        [y * x * C + z * s, y * y * C + c,     y * z * C - x * s],
        [z * x * C - y * s, z * y * C + x * s, z * z * C + c],
    ])


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--in", dest="inp", required=True)
    ap.add_argument("--out", required=True)
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--translate", type=float, help="displacement in Angstrom")
    g.add_argument("--rotate", type=float, help="rotation about centroid, degrees")
    ap.add_argument("--direction", default="1,1,1",
                    help="translation direction / rotation axis (default 1,1,1)")
    args = ap.parse_args()

    st = gemmi.read_structure(args.inp)
    st.setup_entities()

    residues = list(lig_residues(st))
    if not residues:
        raise SystemExit("no LIG residue found")

    direction = np.array([float(x) for x in args.direction.split(",")])
    direction = direction / np.linalg.norm(direction)

    before = np.vstack([heavy_coords(r) for r in residues])

    if args.translate is not None:
        shift = direction * args.translate
        for res in residues:
            for atom in res:
                atom.pos = gemmi.Position(
                    atom.pos.x + shift[0],
                    atom.pos.y + shift[1],
                    atom.pos.z + shift[2],
                )
        label = f"translate {args.translate:.3f} A along {args.direction}"
    else:
        R = rotation_matrix(direction, args.rotate)
        centroid = before.mean(axis=0)
        for res in residues:
            for atom in res:
                v = np.array([atom.pos.x, atom.pos.y, atom.pos.z]) - centroid
                w = R @ v + centroid
                atom.pos = gemmi.Position(*w)
        label = f"rotate {args.rotate:.3f} deg about centroid, axis {args.direction}"

    after = np.vstack([heavy_coords(r) for r in residues])
    rmsd = float(np.sqrt(((after - before) ** 2).sum(axis=1).mean()))

    st.write_pdb(args.out)
    print(f"{args.out}: {label}; induced naive heavy-atom RMSD = {rmsd:.4f} A "
          f"({before.shape[0]} heavy atoms)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
