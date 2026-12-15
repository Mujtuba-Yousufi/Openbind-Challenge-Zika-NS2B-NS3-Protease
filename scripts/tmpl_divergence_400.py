"""Per-compound templates-on vs templates-off pose divergence over the 400.

Two reasons this is not a plain coordinate RMSD:
  1. of3 writes each prediction in its OWN global frame, so a rigid-body offset
     would read as a huge "difference" while the ligand sits in exactly the same
     place in the pocket. Superpose on protein CA first, then measure the
     ligand ([[of3-templates-no-local-instrument]]).
  2. Samples are paired: same seed, same sample index, one knob changed. So
     compare sample i to sample i, never pool-to-pool.

A compound reading ~0.000 A is the tell that templates never reached it -- the
exact signature of the silent no-op in PLAN.md Finding 156 -- so those are
counted and named, not averaged away.

  python scripts/tmpl_divergence_400.py <off_root> <on_root> [out.csv]
"""
from __future__ import annotations

import pathlib
import sys

import numpy as np


def atoms(path):
    """(CA coords, ligand heavy-atom coords) from an of3 model pdb.

    Copied, not imported: `tmpl_test/pose_delta.py` runs its comparison at
    module level, so importing it re-runs the pilot and prints a second,
    differently-defined median.
    """
    ca, lig = [], []
    for ln in open(path):
        if not ln.startswith(("ATOM", "HETATM")):
            continue
        xyz = (float(ln[30:38]), float(ln[38:46]), float(ln[46:54]))
        if ln[17:20].strip() == "LIG" or ln[21] == "C":
            el = (ln[76:78].strip() or ln[12:16].strip()[:1]).upper()
            if el != "H":
                lig.append(xyz)
        elif ln[12:16] == " CA ":
            ca.append(xyz)
    return np.array(ca), np.array(lig)


def kabsch(P, Q):
    """Rotation+translation taking P onto Q (both (n,3))."""
    pc, qc = P.mean(0), Q.mean(0)
    H = (P - pc).T @ (Q - qc)
    U, _, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    R = Vt.T @ np.diag([1.0, 1.0, d]) @ U.T
    return R, qc - R @ pc

NO_OP_CUT = 0.005          # A; below this the two poses are the same numbers


def rms(a: np.ndarray, b: np.ndarray) -> float:
    return float(np.sqrt(((a - b) ** 2).sum(1).mean()))


def pairs(off: pathlib.Path, on: pathlib.Path):
    """(compound, sample, off_pdb, on_pdb) for every sample present in BOTH."""
    for d in sorted(p for p in off.iterdir() if p.is_dir()):
        other = on / d.name
        if not other.is_dir():
            continue
        for pdb in sorted(d.rglob("*_sample_*_model.pdb")):
            twin = other / pdb.relative_to(d)
            if twin.is_file():
                yield d.name, int(pdb.name.rsplit("_sample_", 1)[1]
                                  .split("_")[0]), pdb, twin


def main(off_root: str, on_root: str, out_csv: str | None) -> int:
    off, on = pathlib.Path(off_root), pathlib.Path(on_root)
    per: dict[str, list[float]] = {}
    rigid: list[float] = []
    ca_fit: list[float] = []
    n = 0
    for name, _s, a, b in pairs(off, on):
        ca_a, lg_a = atoms(a)
        ca_b, lg_b = atoms(b)
        if len(ca_a) != len(ca_b) or len(lg_a) != len(lg_b) or not len(lg_a):
            per.setdefault(name, [])
            continue
        R, t = kabsch(ca_a, ca_b)
        ca_a2 = (R @ ca_a.T).T + t
        lg_a2 = (R @ lg_a.T).T + t
        rigid.append(rms(lg_a, lg_b))
        ca_fit.append(rms(ca_a2, ca_b))
        per.setdefault(name, []).append(rms(lg_a2, lg_b))
        n += 1

    med = {k: float(np.median(v)) if v else float("nan")
           for k, v in per.items()}
    vals = np.array([v for v in med.values() if np.isfinite(v)])
    noop = sorted(k for k, v in med.items() if np.isfinite(v) and v < NO_OP_CUT)
    bad = sorted(k for k, v in med.items() if not np.isfinite(v))

    print("paired samples: %d over %d compounds" % (n, len(per)))
    print("receptor CA after fit : median %.3f A" % np.median(ca_fit))
    print("ligand, raw frames    : median %.3f A" % np.median(rigid))
    print("ligand after CA fit   : median %.3f A   (the quantity of interest)"
          % np.median(vals))
    for q in (5, 25, 50, 75, 95):
        print("    p%-2d %.3f A" % (q, np.percentile(vals, q)))
    print("compounds with median < %.3f A (templates did NOT reach them): %d"
          % (NO_OP_CUT, len(noop)))
    if noop:
        print("   ", noop[:12])
    if bad:
        print("UNCOMPARABLE (atom-count mismatch): %d  %s" % (len(bad), bad[:6]))

    if out_csv:
        with open(out_csv, "w", newline="", encoding="utf-8") as fh:
            fh.write("name,n_samples,median_lig_after_ca_fit\n")
            for k in sorted(per):
                fh.write("%s,%d,%s\n" % (k, len(per[k]),
                                         "" if not np.isfinite(med[k])
                                         else "%.4f" % med[k]))
        print("wrote", out_csv)
    return 0


raise SystemExit(main(sys.argv[1], sys.argv[2],
                      sys.argv[3] if len(sys.argv) > 3 else None))
