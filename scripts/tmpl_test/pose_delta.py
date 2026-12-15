"""Compare two of3 runs' poses AFTER superposing the receptor.

DO NOT IMPORT THIS MODULE. It is a flat script: the comparison runs at
module level, so `from pose_delta import atoms` re-runs the entire pilot
and prints a SECOND median next to yours, under a different definition
(pooled per-sample vs per-compound). Copy the helpers instead.

Raw-coordinate RMSD between two runs is not the quantity of interest: of3 writes
each prediction in its own arbitrary global frame, so a rigid-body offset shows
up as a large "difference" while the ligand sits in exactly the same place in
the pocket. Superpose on protein CA first, then measure the ligand. Prints both
so the rigid part is visible rather than assumed.

Usage: pose_delta.py <dir_A> <dir_B>
"""
import glob
import sys

import numpy as np


def atoms(path):
    """(CA coords, ligand heavy-atom coords) from an of3 model pdb."""
    ca, lig = [], []
    for l in open(path):
        if not l.startswith(("ATOM", "HETATM")):
            continue
        xyz = (float(l[30:38]), float(l[38:46]), float(l[46:54]))
        resn = l[17:20].strip()
        if resn == "LIG" or l[21] == "C":
            el = (l[76:78].strip() or l[12:16].strip()[:1]).upper()
            if el != "H":
                lig.append(xyz)
        elif l[12:16] == " CA ":
            ca.append(xyz)
    return np.array(ca), np.array(lig)


def kabsch(P, Q):
    """Rotation+translation taking P onto Q (both (n,3))."""
    pc, qc = P.mean(0), Q.mean(0)
    H = (P - pc).T @ (Q - qc)
    U, _, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    D = np.diag([1.0, 1.0, d])
    R = Vt.T @ D @ U.T
    return R, qc - R @ pc


def rms(a, b):
    return float(np.sqrt(((a - b) ** 2).sum(axis=1).mean()))


A, B = sys.argv[1], sys.argv[2]
fa = sorted(glob.glob(f"{A}/**/*_model.pdb", recursive=True))
fb = sorted(glob.glob(f"{B}/**/*_model.pdb", recursive=True))
print("A: %d poses   B: %d poses" % (len(fa), len(fb)))
assert fa and fb and len(fa) == len(fb), "pose counts differ"

print("\n  i |  CA raw |  CA fit | lig raw | lig after CA fit")
print(" ---+---------+---------+---------+------------------")
rows = []
for i, (pa, pb) in enumerate(zip(fa, fb)):
    ca_a, lg_a = atoms(pa)
    ca_b, lg_b = atoms(pb)
    assert ca_a.shape == ca_b.shape, (ca_a.shape, ca_b.shape)
    assert lg_a.shape == lg_b.shape, (lg_a.shape, lg_b.shape)
    R, t = kabsch(ca_a, ca_b)
    ca_fit = (R @ ca_a.T).T + t
    lg_fit = (R @ lg_a.T).T + t
    rows.append(rms(lg_fit, lg_b))
    print(
        "  %d | %7.3f | %7.3f | %7.3f | %7.3f"
        % (i, rms(ca_a, ca_b), rms(ca_fit, ca_b), rms(lg_a, lg_b), rows[-1])
    )
print(
    "\n  ligand-in-pocket delta: median %.3f A, min %.3f, max %.3f"
    % (float(np.median(rows)), min(rows), max(rows))
)
