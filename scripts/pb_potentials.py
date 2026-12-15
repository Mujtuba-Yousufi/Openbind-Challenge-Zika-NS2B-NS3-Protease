"""PoseBusters the potentials rerun of the 32 pb18-stuck compounds.

Reports the primary outcome against the bands fixed in
`data/cofold_prod/PREDICTION_potentials.md` BEFORE the run existed:

  n_rescued = compounds that gain >= 1 pb18-passing sample

  >= 24  potentials solve this failure class
  12-23  partial; bank the wins, residual is placement not sterics
   4-11  weak
  <= 3   NULL -- indistinguishable from 5 extra template-free draws
         (0 of 160 baseline samples passed; p95 <= 0.01855 per sample, so
          5 fresh draws would rescue 2.86 of 32 at the bound, 0 at the point
          estimate)

The bands are printed verbatim from the constants below so the verdict cannot
be quietly re-thresholded after the fact.

Usage:
  python scripts/pb_potentials.py
"""
from __future__ import annotations

import collections
import csv
import json
import pathlib
import statistics
import sys
import tempfile

from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from score_submission import (  # noqa: E402
    IDENTITY_CHECKS,
    PB_EXCLUDE_SUBSTR,
    ligand_mol,
    split_complex,
)

RDLogger.DisableLog("rdApp.*")

PROJECT = pathlib.Path(__file__).resolve().parent.parent
PRED = pathlib.Path(
    "<WINHOME>/boltz_pot/out/boltz_results_inputs/predictions"
)
OUT = PROJECT / "data/cofold_prod"
BLIND = PROJECT / "data/test_blinded.csv"
N_SAMPLES = 5

# pre-registered in PREDICTION_potentials.md -- do not edit after reading data
BANDS = (
    (24, 999, "potentials SOLVE this failure class; price a full-400 rerun"),
    (12, 23, "PARTIAL: bank the wins; residual is placement, not sterics"),
    (4, 11, "WEAK: above the sampling null but not a fix"),
    (0, 3, "NULL: indistinguishable from 5 extra template-free draws"),
)
POINT_PREDICTION = 20
NULL_AT_P95 = 2.86
# the number of verdict columns the PRODUCTION run's pb18 was computed over
# (pb_pool.py, PoseBusters config "dock", minus IDENTITY_CHECKS and rmsd).
# Asserted per sample: if it drifts, the two runs are not comparable.
N_VERDICT_COLS = 22
BASELINE_REL = "min 0.484 median 0.687 max 0.748"


def main() -> int:
    from posebusters import PoseBusters

    names = OUT.joinpath("stuck32.txt").read_text(encoding="utf-8").split()
    smiles = {
        r["Molecule_Name"]: r["SMILES"]
        for r in csv.DictReader(open(BLIND, encoding="utf-8"))
    }

    buster = PoseBusters(config="dock", max_workers=0)
    buster_id = PoseBusters(config="redock", max_workers=0)

    out = []
    fail18 = collections.Counter()
    with tempfile.TemporaryDirectory() as td:
        tmp = pathlib.Path(td)
        for i, name in enumerate(names, 1):
            smi = smiles[name]
            ref_mol = Chem.AddHs(Chem.MolFromSmiles(smi))
            have_ref = AllChem.EmbedMolecule(ref_mol, randomSeed=0xC0FFEE) == 0
            if have_ref:
                ref_mol = Chem.RemoveAllHs(ref_mol)
            for k in range(N_SAMPLES):
                pdb = PRED / name / f"{name}_model_{k}.pdb"
                rec = {
                    "name": name,
                    "sample": k,
                    "confidence": 0.0,
                    "ligand_iptm": 0.0,
                    "pb18": 0,
                    "pb22": 0,
                    "rel_dist": "",
                    "note": "",
                }
                if not pdb.exists():
                    rec["note"] = "missing prediction"
                    out.append(rec)
                    continue
                cj = PRED / name / f"confidence_{name}_model_{k}.json"
                conf = json.loads(cj.read_text())
                rec["confidence"] = round(conf["confidence_score"], 4)
                rec["ligand_iptm"] = round(conf["ligand_iptm"], 4)
                try:
                    prot_p, lig_p = split_complex(pdb, tmp)
                    mol, err = ligand_mol(lig_p, smi)
                    if mol is None:
                        rec["note"] = err or "ligand build failed"
                        out.append(rec)
                        continue
                    # VERDICT BUST: no full_report, so the column set is
                    # byte-identical to the one pb_pool.py used to produce
                    # 67.8 % / 92.0 %. full_report adds 8 extra booleans --
                    # mol_true_loaded, most_extreme_clash_protein,
                    # not_too_far_away_{waters,organic,inorganic}, and three
                    # sanitization flags -- five of which are structurally
                    # False for a system with no waters or cofactors. Folding
                    # them into the verdict made all 160 samples "fail" and
                    # produced a null that was the exact opposite of the
                    # truth. The assertion below is the guard.
                    row = buster.bust([mol], None, str(prot_p)).iloc[0].to_dict()
                    base = [
                        c for c in row
                        if c not in IDENTITY_CHECKS
                        and PB_EXCLUDE_SUBSTR not in c.lower()
                    ]
                    if len(base) != N_VERDICT_COLS:
                        raise AssertionError(
                            f"verdict column count {len(base)}, expected "
                            f"{N_VERDICT_COLS}; the pb18 definition has "
                            f"drifted from the production run"
                        )
                    # DIAGNOSTIC BUST: full_report, used only for the numeric
                    # clash margin, never for the verdict.
                    frow = buster.bust(
                        [mol], None, str(prot_p), full_report=True
                    ).iloc[0].to_dict()
                    rel = frow.get("most_extreme_relative_distance_protein")
                    if rel is not None and rel == rel:
                        rec["rel_dist"] = round(float(rel), 4)
                    ok18 = all(bool(row[c]) for c in base)
                    rec["pb18"] = int(ok18)
                    if not ok18:
                        bad = [c for c in base if not bool(row[c])]
                        for c in bad:
                            fail18[c] += 1
                        rec["note"] = "PB18: " + ",".join(bad)
                    if have_ref:
                        idrow = buster_id.bust(
                            [mol], ref_mol, str(prot_p)
                        ).iloc[0].to_dict()
                        present = [c for c in IDENTITY_CHECKS if c in idrow]
                        idbad = [c for c in present if not bool(idrow[c])]
                        rec["pb22"] = int(
                            ok18
                            and len(present) == len(IDENTITY_CHECKS)
                            and not idbad
                        )
                        if ok18 and idbad:
                            rec["note"] = "PB22: " + ",".join(idbad)
                except Exception as e:  # noqa: BLE001
                    rec["note"] = f"{type(e).__name__}: {e}"
                out.append(rec)
            print(f"  {i}/{len(names)} {name}", flush=True)

    path = OUT / "potentials_pool_posebusters.csv"
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0].keys()))
        w.writeheader()
        w.writerows(out)

    by = collections.defaultdict(list)
    for r in out:
        by[r["name"]].append(r)
    n = len(by)

    rescued = sorted(k for k, v in by.items() if any(r["pb18"] for r in v))
    r22 = sorted(k for k, v in by.items() if any(r["pb22"] for r in v))
    missing = [r for r in out if r["note"] == "missing prediction"]

    print("")
    print("=" * 68)
    print(f"compounds {n}   samples {len(out)}   "
          f"missing predictions {len(missing)}")
    print(f"PRIMARY OUTCOME  n_rescued = {len(rescued)} of {n}")
    print(f"  point prediction was {POINT_PREDICTION}; "
          f"sampling null was {NULL_AT_P95} at the 95 pct bound")
    verdict = next(
        lab for lo, hi, lab in BANDS if lo <= len(rescued) <= hi
    )
    print("  pre-registered bands:")
    for lo, hi, lab in BANDS:
        mark = "  <== OBSERVED" if lo <= len(rescued) <= hi else ""
        if hi == 999:
            rng = f">= {lo}"
        elif lo == 0:
            rng = f"<= {hi}"
        else:
            rng = f"{lo}-{hi}"
        print(f"    {rng:>7s}  {lab}{mark}")
    print(f"  VERDICT: {verdict}")
    print(f"also gaining a pb22 pass: {len(r22)} of {n}")

    # secondary, declared underpowered in advance: severity vs rescue
    sev: dict[str, float] = {}
    sev_path = OUT / "stuck32_severity.csv"
    for r in csv.DictReader(open(sev_path, encoding="utf-8")):
        if not r["error"]:
            v = float(r["most_extreme_relative_distance_protein"])
            sev[r["name"]] = max(sev.get(r["name"], 0.0), v)
    marg = [k for k in by if sev.get(k, 0.0) >= 0.70]
    mod = [k for k in by if sev.get(k, 0.0) < 0.70]
    rs = set(rescued)
    print("")
    print("SECONDARY (declared underpowered in advance, descriptive only):")
    print(f"  marginal best-of-5 >= 0.70 : "
          f"{sum(1 for k in marg if k in rs)}/{len(marg)} rescued")
    print(f"  moderate best-of-5 <  0.70 : "
          f"{sum(1 for k in mod if k in rs)}/{len(mod)} rescued")

    rels = [float(r["rel_dist"]) for r in out if r["rel_dist"] != ""]
    if rels:
        print("")
        print(f"relative distance, potentials samples: min {min(rels):.3f} "
              f"median {statistics.median(rels):.3f} max {max(rels):.3f}")
        print(f"  (template-free baseline, same 32: {BASELINE_REL})")
    if fail18:
        print("")
        print("18-check failures by check:")
        for c, v in fail18.most_common():
            print(f"  {c}: {v}")
    print("")
    print(f"per-sample table: {path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
