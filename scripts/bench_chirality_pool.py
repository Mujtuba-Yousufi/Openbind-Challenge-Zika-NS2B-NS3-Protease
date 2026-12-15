"""Per-sample chirality over the held-out bench150 Boltz-2 pool.

Why: chirality is the one pose property that is measurable on a BLINDED
compound (the SMILES is given), and BiSyRMSD is the only gate that binds
([[openbind-bisyrmsd-is-the-only-gate]]). The challenge backend does not run
`tetrahedral_chirality` -- the AF3 baseline scores 361/400 on pb22 and
400/400 on the leaderboard -- so fixing chirality buys no PoseBusters points.
It is worth something only if chirality correctness PREDICTS BiSyRMSD, which
would make it a free selection signal for the gate that counts.

This script computes the chirality labels ONLY, and prints only the
structural summary (how the pool splits into always-right / mixed /
always-wrong). It deliberately does NOT join to BiSyRMSD: the power follows
from the mixed count, and that has to be read before the effect is
pre-registered. See bench_chirality_effect.py for the readout.

Usage:
  python scripts/bench_chirality_pool.py
"""
from __future__ import annotations

import csv
import pathlib
import sys
import tempfile

from rdkit import Chem, RDLogger

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from chirality_validate import chirality_ok  # noqa: E402

RDLogger.DisableLog("rdApp.*")

PROJECT = pathlib.Path(__file__).resolve().parent.parent
BENCH = PROJECT / "data/cofold_prod/bench150.csv"
OUT = PROJECT / "data/cofold_prod/bench_chirality_pool.csv"
ROOT = pathlib.Path("<WINHOME>/boltz_bench")
SUFFIXES = ("", "2")          # arm A (40 pilot) + arm A2 (109 stage 2)
ARM = "A"                      # Boltz-2: the engine the submission uses


def main() -> int:
    bench = {f"{r['entry']}_{r['lig_code']}": r
             for r in csv.DictReader(open(BENCH, encoding="utf-8"))}

    # only compounds whose SMILES actually specifies a centre are testable
    testable = {}
    for name, r in bench.items():
        m = Chem.MolFromSmiles(r["smiles"])
        if m is None:
            continue
        cips = Chem.FindMolChiralCenters(m, includeUnassigned=True,
                                         useLegacyImplementation=False)
        if [c for c in cips if c[1] != "?"]:
            testable[name] = r["smiles"]
    print(f"testable compounds in bench150: {len(testable)}")

    rows = []
    with tempfile.TemporaryDirectory() as td:
        tmp = pathlib.Path(td)
        for sfx in SUFFIXES:
            pred = (ROOT / f"arm{ARM}{sfx}"
                    / "out/boltz_results_inputs/predictions")
            if not pred.is_dir():
                print(f"ABORT: no predictions at {pred}", file=sys.stderr)
                return 1
            for d in sorted(pred.iterdir()):
                if not d.is_dir() or d.name not in testable:
                    continue
                for pdb in sorted(d.glob(f"{d.name}_model_*.pdb")):
                    idx = int(pdb.stem.split("_model_")[1])
                    ok, ncen, detail = chirality_ok(
                        pdb, testable[d.name], tmp)
                    rows.append({
                        "name": d.name, "sample": idx,
                        "n_centres": ncen,
                        "chiral_ok": "" if ok is None else int(ok),
                        "detail": detail,
                    })
            print(f"  arm {ARM}{sfx}: cumulative {len(rows)} samples")

    with open(OUT, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print(f"wrote {OUT}: {len(rows)} sample rows")

    # ---- structure only. No RMSD. ----
    by: dict[str, list] = {}
    for r in rows:
        by.setdefault(r["name"], []).append(r)
    undecidable = [k for k, v in by.items()
                   if all(x["chiral_ok"] == "" for x in v)]
    hist: dict[int, int] = {}
    for k, v in by.items():
        got = [int(x["chiral_ok"]) for x in v if x["chiral_ok"] != ""]
        if not got:
            continue
        hist[sum(got)] = hist.get(sum(got), 0) + 1
    n = sum(hist.values())
    print(f"\n=== pool structure, {n} decidable compounds "
          f"({len(undecidable)} undecidable) ===")
    for k in sorted(hist):
        print(f"  {k}/5 samples chirality-correct : {hist[k]:>3} compounds")
    always_wrong = hist.get(0, 0)
    always_right = hist.get(5, 0)
    mixed = n - always_wrong - always_right
    print(f"\n  always wrong (0/5) : {always_wrong}")
    print(f"  MIXED (1-4/5)      : {mixed}   <-- the within-compound power unit")
    print(f"  always right (5/5) : {always_right}")
    print(f"\n  per-sample correct : "
          f"{sum(k*v for k, v in hist.items())}/{5*n}")
    print("\nThe MIXED count is the only n that can support a within-compound\n"
          "test of 'does choosing the chirality-correct sample improve\n"
          "BiSyRMSD'. Read it before pre-registering any effect.")
    if undecidable:
        print(f"\nundecidable: {undecidable}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
