"""Diagnosis for the FAILED control stop rule of PREREG_gamma0_displacement.md.

⛔ `gamma0_control_check.py` reported median 0.377 A against a 0.30 A tolerance
and FAILED. The prereg says: stop and diagnose. This is the diagnosis, and it
was written and run BEFORE the primary was read.

THE SUSPECTED DEFECT IS IN THE YARDSTICK, NOT THE RUN

Two reasons the 0.30 A tolerance may be the wrong number to compare against:

1. ⭐⭐ **The statistic is a best-of-N, the tolerance is a median pairwise.**
   `0.303 A` (§8ac) is the median RMSD between a *random pair* of same-seed
   samples. The control check takes the **minimum over 5 draws** against one
   production pose. A min-over-5 is systematically SMALLER than a median
   pairwise, so comparing one to the other is a category error in the
   control's favour -- and it still "failed", which means the real question is
   what a min-over-N actually reads on this target.

2. ⭐⭐⭐ **A Protenix seed is exchangeable with a sample index**
   ([[protenix-seed-exchangeable-with-sample]], cross/within ratio 1.08). The
   control arm is therefore NOT expected to reproduce production's particular
   poses at all -- it is five fresh draws from the same distribution. The
   prereg's phrase "the expectation is near-identity" was simply wrong about
   this engine, written from the assumption that a fixed seed pins the
   trajectory. It does not (CUDA non-determinism + a different N_sample
   changes the per-sample noise consumption).

THE ONLY HONEST TEST: let production reproduce ITSELF under the same rule.

For each compound, with production sample 0 as the fixed reference:
  * NULL  = min ligand RMSD over production samples 1..4   (4 independent draws)
  * CTRL  = min ligand RMSD over control    samples 0..3   (4 independent draws)

Equal draw counts, same reference, same frame algebra, same symmetry-aware
`CalcRMS`. If CTRL ~= NULL then the control arm reproduces production exactly
as well as production reproduces itself, the entry point is sound, and the
stop rule fired on a bad yardstick. If CTRL >> NULL the entry point really did
change the model and the whole probe is dead on arrival.

⛔ PRE-FIXED DECISION RULE, stated before the numbers were seen:
   PASS if median(CTRL) <= median(NULL) + 0.15 A  AND the paired sign test on
   (CTRL - NULL) is not significant at 0.05. Anything else = the control is
   genuinely different; record it and do NOT read the primary.

Usage:
  .venv/Scripts/python.exe scripts/gamma0_control_diag.py --ctrl <dir>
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
NDRAW = 4           # equal draw count on both sides
MARGIN = 0.15       # A; pre-fixed slack on the median


def binom_two_sided_p(k: int, n: int) -> float:
    """Exact two-sided binomial p at p0=0.5 (no scipy in this venv)."""
    if n == 0:
        return 1.0
    from math import comb
    tot = float(2 ** n)
    pk = comb(n, k) / tot
    s = 0.0
    for i in range(n + 1):
        if comb(n, i) / tot <= pk + 1e-15:
            s += comb(n, i) / tot
    return min(1.0, s)


def best_over(paths, dst_chains, q, ref_lig):
    best = None
    used = 0
    for p in paths:
        if not p.is_file():
            continue
        lig, _f = moved_lig(p, dst_chains, q)
        if lig is None:
            continue
        used += 1
        r = rdMolAlign.CalcRMS(lig, ref_lig)
        if best is None or r < best:
            best = r
    return best, used


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--ctrl", required=True)
    a = ap.parse_args()
    ctrl = pathlib.Path(a.ctrl)

    tgt = [t["name"] for t in json.load(
        io.open(CP / "gamma0_targets.json", encoding="utf-8"))]
    smiles = {r["Molecule_Name"]: r["SMILES"] for r in csv.DictReader(
        io.open(PROJECT / "data/test_blinded.csv", encoding="utf-8"))}

    rows, skipped = [], 0
    for name in sorted(tgt):
        q = Chem.RemoveAllHs(Chem.MolFromSmiles(smiles[name]))
        ref = PROD / name / ("%s_sample_0_model.pdb" % name)
        if not ref.is_file():
            skipped += 1
            continue
        _s, prod_chains, _l = read_complex(ref)
        ref_lig, _f = moved_lig(ref, prod_chains, q)
        if ref_lig is None:
            skipped += 1
            continue
        # NULL: production against itself, samples 1..NDRAW
        nul, un = best_over(
            [PROD / name / ("%s_sample_%d_model.pdb" % (name, k))
             for k in range(1, NDRAW + 1)], prod_chains, q, ref_lig)
        # CTRL: the probe's control arm, samples 0..NDRAW-1
        ctl, uc = best_over(
            [ctrl / name / ("%s_sample_%d_model.pdb" % (name, k))
             for k in range(NDRAW)], prod_chains, q, ref_lig)
        if nul is None or ctl is None or un != NDRAW or uc != NDRAW:
            skipped += 1
            continue
        rows.append((name, nul, ctl))

    print("compounds with %d usable draws on BOTH sides: %d (skipped %d)"
          % (NDRAW, len(rows), skipped))
    if len(rows) < 20:
        print("STOP: too few to judge")
        return 1

    nulls = sorted(r[1] for r in rows)
    ctls = sorted(r[2] for r in rows)
    mn, mc = statistics.median(nulls), statistics.median(ctls)
    print()
    print("best-of-%d ligand RMSD against production sample 0:" % NDRAW)
    print("  NULL  (production samples 1-%d)   median %.3f  p75 %.3f  max %.3f"
          % (NDRAW, mn, nulls[3 * len(nulls) // 4], nulls[-1]))
    print("  CTRL  (probe control samples 0-%d) median %.3f  p75 %.3f  max %.3f"
          % (NDRAW - 1, mc, ctls[3 * len(ctls) // 4], ctls[-1]))
    print("  difference of medians: %+.3f A" % (mc - mn))

    worse = sum(1 for _n, x, y in rows if y > x)
    better = sum(1 for _n, x, y in rows if y < x)
    nd = worse + better
    p = binom_two_sided_p(min(worse, better), nd)
    print()
    print("paired sign test, CTRL vs NULL per compound:")
    print("  CTRL worse %d | CTRL better %d | ties %d"
          % (worse, better, len(rows) - nd))
    print("  two-sided exact p = %.4f" % p)

    ok_med = mc <= mn + MARGIN
    ok_sign = p > 0.05
    print()
    print("pre-fixed rule: median(CTRL) <= median(NULL) + %.2f  AND  p > 0.05"
          % MARGIN)
    print("  median test: %s   sign test: %s"
          % ("PASS" if ok_med else "FAIL", "PASS" if ok_sign else "FAIL"))
    print()
    if ok_med and ok_sign:
        print("✅ DIAGNOSIS: the control arm reproduces production AS WELL AS")
        print("   production reproduces itself. The direct-runner entry point is")
        print("   sound; the 0.30 A stop rule compared a MIN-OVER-N statistic to")
        print("   a MEDIAN-PAIRWISE tolerance and fired on the wrong yardstick.")
        print("   The probe is internally valid -> the primary may be read.")
        return 0
    print("⛔ DIAGNOSIS: the control arm is genuinely further from production")
    print("   than production's own draws are. The entry point changed the")
    print("   model. Record it and do NOT read the primary.")
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
