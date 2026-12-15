"""Pure geometry helpers for comparing of3 model PDBs. Importable: no
module-level work, unlike `pose_delta.py` which is a flat script.

Chains are kept SEPARATE on purpose. The target is an obligate heterodimer --
NS2B is a 46-residue cofactor peptide that wraps NS3 and contributes to the
closed-conformation pocket -- so an all-CA RMSD after one global superposition
is dominated by NS3 (168 aa) and hides whatever NS2B is doing.
"""
from __future__ import annotations

import numpy as np

LIG_CHAIN = "C"


def parse(path):
    """{'A': CA coords, 'B': CA coords, 'LIG': heavy-atom coords}."""
    ca: dict = {}
    lig: list = []
    for ln in open(path):
        if not ln.startswith(("ATOM", "HETATM")):
            continue
        xyz = (float(ln[30:38]), float(ln[38:46]), float(ln[46:54]))
        ch = ln[21]
        if ln[17:20].strip() == "LIG" or ch == LIG_CHAIN:
            el = (ln[76:78].strip() or ln[12:16].strip()[:1]).upper()
            if el != "H":
                lig.append(xyz)
        elif ln[12:16] == " CA ":
            ca.setdefault(ch, []).append(xyz)
    out = {k: np.array(v) for k, v in ca.items()}
    out["LIG"] = np.array(lig)
    return out


def kabsch(P, Q):
    """Rotation+translation taking P onto Q (both (n,3))."""
    pc, qc = P.mean(0), Q.mean(0)
    H = (P - pc).T @ (Q - qc)
    U, _, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    R = Vt.T @ np.diag([1.0, 1.0, d]) @ U.T
    return R, qc - R @ pc


def rms(a, b) -> float:
    return float(np.sqrt(((a - b) ** 2).sum(1).mean()))


def apply_rt(R, t, X):
    return (R @ X.T).T + t


def deltas(a: dict, b: dict, fit_on: str = "B"):
    """Superpose on ONE chain's CA (default NS3, the rigid core), then report
    every part in that common frame. None if the parts are incomparable."""
    keys = [k for k in a if k != "LIG"]
    if sorted(keys) != sorted(k for k in b if k != "LIG"):
        return None
    if fit_on not in a or len(a[fit_on]) != len(b[fit_on]):
        return None
    if len(a["LIG"]) != len(b["LIG"]) or not len(a["LIG"]):
        return None
    for k in keys:
        if len(a[k]) != len(b[k]):
            return None
    R, t = kabsch(a[fit_on], b[fit_on])
    out = {"ca_" + k: rms(apply_rt(R, t, a[k]), b[k]) for k in keys}
    out["lig"] = rms(apply_rt(R, t, a["LIG"]), b["LIG"])
    out["lig_raw"] = rms(a["LIG"], b["LIG"])
    return out
