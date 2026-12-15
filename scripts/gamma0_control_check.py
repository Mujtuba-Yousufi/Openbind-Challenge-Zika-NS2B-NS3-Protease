"""Prereg stop rule: does the CONTROL arm reproduce the production pool?

⛔ `PREREG_gamma0_displacement.md`: "If the control arm's poses do not reproduce
the production pool to within the known build noise, STOP and diagnose — the
code path differs and nothing in the comparison is trustworthy."

Why this check exists. The production pool came from the `protenix pred` click
CLI; the probe must call `runner/inference.py` directly, because the CLI does
not expose `gamma0`. Both arms of the probe share that entry point, so the
gamma0 comparison is internally single-knob — but if the entry point itself
changes the poses, then the probe is measuring a different model from the one
whose failures motivated the arm, and the 47 both-miss compounds are not the
same 47.

⭐ Same seed (42), same checkpoint, same input JSON, same `gamma0` 0.8. The
expectation is near-identity. Anything beyond the project's measured build noise
is a red flag, not a curiosity.

Usage:
  .venv/Scripts/python.exe scripts/gamma0_control_check.py --ctrl <dir>
"""
from __future__ import annotations

import argparse
import csv
import io
import json
import pathlib
import statistics
import sys

from rdkit import Chem, RDLogger
from rdkit.Chem import rdMolAlign

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from build_template_library import read_complex  # noqa: E402
from gamma0_displacement import moved_lig  # noqa: E402

RDLogger.DisableLog("rdApp.*")
PROJECT = pathlib.Path(__file__).resolve().parent.parent
CP = PROJECT / "data/cofold_prod"
PROD = pathlib.Path("<WINHOME>/px_prod/pdb400")
TOL = 0.30          # A; the project's measured within-seed median pairwise RMSD


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--ctrl", required=True)
    ap.add_argument("--samples", type=int, default=5)
    a = ap.parse_args()
    ctrl = pathlib.Path(a.ctrl)
    if not ctrl.is_dir():
        print("STOP: missing %s" % ctrl)
        return 1

    tgt = [t["name"] for t in json.load(
        io.open(CP / "gamma0_targets.json", encoding="utf-8"))]
    smiles = {r["Molecule_Name"]: r["SMILES"] for r in csv.DictReader(
        io.open(PROJECT / "data/test_blinded.csv", encoding="utf-8"))}

    vals, miss = [], 0
    for name in sorted(tgt):
        q = Chem.RemoveAllHs(Chem.MolFromSmiles(smiles[name]))
        prod0 = PROD / name / ("%s_sample_0_model.pdb" % name)
        if not prod0.is_file():
            miss += 1
            continue
        _s, prod_chains, _l = read_complex(prod0)
        lp, _f = moved_lig(prod0, prod_chains, q)
        if lp is None:
            miss += 1
            continue
        best = None
        # the entry points may order samples differently, so take the BEST
        # match over the control's samples -- this check asks whether the pose
        # EXISTS in the control arm, not whether index k maps to index k
        for k in range(a.samples):
            cp = ctrl / name / ("%s_sample_%d_model.pdb" % (name, k))
            if not cp.is_file():
                continue
            lc, _f2 = moved_lig(cp, prod_chains, q)
            if lc is None:
                continue
            r = rdMolAlign.CalcRMS(lc, lp)
            if best is None or r < best:
                best = r
        if best is None:
            miss += 1
            continue
        vals.append((name, best))

    print("compounds compared: %d (unavailable %d)" % (len(vals), miss))
    if len(vals) < 20:
        print("STOP: too few to judge")
        return 1
    v = sorted(x for _n, x in vals)
    med = statistics.median(v)
    print("best-matching sample vs production, ligand RMSD:")
    print("  median %.3f A | p75 %.3f | p90 %.3f | max %.3f"
          % (med, v[3 * len(v) // 4], v[int(.9 * len(v))], v[-1]))
    print("  tolerance (within-seed median pairwise RMSD, §8ac): %.2f A" % TOL)
    over = [(n, x) for n, x in vals if x > 2.0]
    print("  compounds differing by > 2.0 A: %d" % len(over))
    for n, x in sorted(over, key=lambda t: -t[1])[:5]:
        print("    %-22s %.2f A" % (n, x))
    print()
    if med <= TOL:
        print("PASS: the direct-runner control reproduces the production pool")
        print("  to within build noise, so the probe is measuring the same")
        print("  model whose failures motivated the arm.")
        return 0
    print("⛔ FAIL: the control arm does NOT reproduce production (median")
    print("   %.3f A > %.2f A). The entry point itself changed the poses, so" % (med, TOL))
    print("   the gamma0 comparison is still internally valid but its subject")
    print("   is a different model. Diagnose before reading the primary.")
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
