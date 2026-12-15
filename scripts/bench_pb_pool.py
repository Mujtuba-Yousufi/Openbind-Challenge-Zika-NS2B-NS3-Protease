"""PoseBusters + site distance over every sample of the held-out bench pool.

Why: the shipped submission moved 118 of 400 poses off the confidence argmax,
**89 of them "pb22-preferring"** -- to satisfy PoseBusters' 22-check bracket.
PLAN.md 7z established that the challenge backend does NOT run that bracket's
stereochemistry checks (AF3 carries 36 tetrahedral_chirality failures and is
scored 400/400). So 89 poses were traded away from the highest-confidence
sample for a gate that is not scored, and the trade has never been evaluated
against BiSyRMSD -- the only gate that binds.

This measures the same quantities the production rule used, on the held-out
bench150 pool where real BiSyRMSD exists, so every rival selection rule can be
replayed and scored. Everything here is computable on a BLINDED compound:
PoseBusters needs no reference (the pb22 identity reference is an ETKDG
embedding of the given SMILES, exactly as in pb_pool.py), and d_cat needs no
superposition.

Emits one row per (compound, sample).

Usage:
  python scripts/bench_pb_pool.py [--limit N]
"""
from __future__ import annotations

import argparse
import collections
import csv
import json
import pathlib
import sys
import tempfile

from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from offsite_repair_scope import d_cat  # noqa: E402
from score_submission import (  # noqa: E402
    IDENTITY_CHECKS,
    PB_EXCLUDE_SUBSTR,
    ligand_mol,
    split_complex,
)

RDLogger.DisableLog("rdApp.*")

PROJECT = pathlib.Path(__file__).resolve().parent.parent
BENCH = PROJECT / "data/cofold_prod/bench150.csv"
OUT = PROJECT / "data/cofold_prod/bench_pb_pool.csv"
ROOT = pathlib.Path("<WINHOME>/boltz_bench")
ARM, SUFFIXES = "A", ("", "2")      # Boltz-2: the submission engine
N_SAMPLES = 5


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--limit", type=int, default=0)
    # defaults reproduce the arm A pass that wrote bench_pb_pool.csv; the
    # pocket arm (PLAN.md 8c) lives in one directory, so --suffixes ""
    ap.add_argument("--arm", default=ARM)
    ap.add_argument("--suffixes", default=",".join(SUFFIXES))
    ap.add_argument("--out", default=OUT.name)
    args = ap.parse_args()
    arm = args.arm
    suffixes = tuple(args.suffixes.split(","))
    out_path = OUT.parent / args.out

    from posebusters import PoseBusters

    bench = {f"{r['entry']}_{r['lig_code']}": r["smiles"]
             for r in csv.DictReader(open(BENCH, encoding="utf-8"))}

    # resolve every (name -> prediction dir) across the two arm dirs
    qdirs: list[pathlib.Path] = []
    for sfx in suffixes:
        pred = ROOT / f"arm{arm}{sfx}/out/boltz_results_inputs/predictions"
        if not pred.is_dir():
            print(f"ABORT: no predictions at {pred}", file=sys.stderr)
            return 1
        qdirs += [d for d in sorted(pred.iterdir())
                  if d.is_dir() and d.name in bench]
    names = [d.name for d in qdirs]
    if len(names) != len(set(names)):
        dup = sorted({n for n in names if names.count(n) > 1})
        print(f"ABORT: query in two arm dirs: {dup}", file=sys.stderr)
        return 1
    if args.limit:
        qdirs = qdirs[: args.limit]

    buster = PoseBusters(config="dock", max_workers=0)
    buster_id = PoseBusters(config="redock", max_workers=0)

    out, fail18 = [], collections.Counter()
    print(f"{len(qdirs)} compounds x up to {N_SAMPLES} samples", flush=True)

    with tempfile.TemporaryDirectory() as td:
        tmp = pathlib.Path(td)
        for i, d in enumerate(qdirs, 1):
            name = d.name
            smi = bench[name]
            # pb22's identity reference: ETKDG from the SMILES, as in
            # pb_pool.py -- the only reference available on a blinded compound
            ref_mol = Chem.AddHs(Chem.MolFromSmiles(smi))
            have_ref = AllChem.EmbedMolecule(ref_mol, randomSeed=0xC0FFEE) == 0
            if have_ref:
                ref_mol = Chem.RemoveAllHs(ref_mol)

            for pdb in sorted(d.glob(f"{name}_model_*.pdb")):
                k = int(pdb.stem.split("_model_")[1])
                cj = d / f"confidence_{name}_model_{k}.json"
                conf = json.loads(cj.read_text()) if cj.exists() else {}
                rec = {
                    "name": name, "sample": k,
                    "confidence": ("" if "confidence_score" not in conf
                                   else round(conf["confidence_score"], 4)),
                    "ligand_iptm": ("" if "ligand_iptm" not in conf
                                    else round(conf["ligand_iptm"], 4)),
                    "pb18": 0, "pb22": 0, "d_cat": "", "note": "",
                }
                try:
                    dc = d_cat(pdb)
                    rec["d_cat"] = "" if dc is None else round(float(dc), 2)
                except Exception as e:                      # noqa: BLE001
                    rec["note"] = f"d_cat: {e}"
                try:
                    prot_p, lig_p = split_complex(pdb, tmp)
                    mol, err = ligand_mol(lig_p, smi)
                    if mol is None:
                        rec["note"] = err or "ligand build failed"
                        out.append(rec)
                        continue
                    row = buster.bust([mol], None, str(prot_p)).iloc[0].to_dict()
                    base = [c for c in row
                            if c not in IDENTITY_CHECKS
                            and PB_EXCLUDE_SUBSTR not in c.lower()]
                    ok18 = all(bool(row[c]) for c in base)
                    rec["pb18"] = int(ok18)
                    if not ok18:
                        bad = [c for c in base if not bool(row[c])]
                        for c in bad:
                            fail18[c] += 1
                        rec["note"] = "PB18: " + ",".join(bad)
                    if have_ref:
                        idrow = buster_id.bust(
                            [mol], ref_mol, str(prot_p)).iloc[0].to_dict()
                        allc = [c for c in idrow
                                if PB_EXCLUDE_SUBSTR not in c.lower()]
                        rec["pb22"] = int(all(bool(idrow[c]) for c in allc))
                except Exception as e:                      # noqa: BLE001
                    rec["note"] = f"{type(e).__name__}: {e}"
                out.append(rec)
            if i % 25 == 0:
                print(f"  {i}/{len(qdirs)} compounds", flush=True)

    with open(out_path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0].keys()))
        w.writeheader()
        w.writerows(out)
    print(f"\nwrote {out_path}: {len(out)} sample rows")

    # ---- sanity only: pb22 must be a strict SUBSET of pb18 ----
    viol = [r for r in out if r["pb22"] and not r["pb18"]]
    print(f"pb22-without-pb18 rows (must be 0): {len(viol)}")
    n18 = sum(r["pb18"] for r in out)
    n22 = sum(r["pb22"] for r in out)
    print(f"pb18 {n18}/{len(out)} samples   pb22 {n22}/{len(out)} samples")
    print(f"pb18 failure reasons: {dict(fail18.most_common(6))}")
    nd = sum(1 for r in out if r["d_cat"] == "")
    print(f"d_cat unavailable on {nd} samples")
    print("\nNo selection rule is scored here. See bench_select_rules.py.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
