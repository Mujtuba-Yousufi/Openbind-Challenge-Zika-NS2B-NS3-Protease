"""Build a self-score test set: crystal complexes used as both prediction and
reference, with the ligand SMILES taken from the PDB chemical component.

A perfect-pose submission. Anything short of ~100 % on the BiSyRMSD and
LDDT-PLI gates is a harness defect, not a method result.
"""
from __future__ import annotations

import argparse
import csv
import json
import pathlib
import subprocess
import sys

PROJECT = pathlib.Path(__file__).resolve().parent.parent


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--codes", nargs="+", required=True)
    ap.add_argument("--templates", required=True)
    ap.add_argument("--struct-dir", required=True)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--protein-chains", choices=["auto", "ns3"], default="auto")
    args = ap.parse_args()

    data = json.load(open(args.templates, encoding="utf-8"))
    entry2lig: dict[str, str] = {}
    for entry, _date, code in data["pairs"]:
        entry2lig.setdefault(entry, code)
    smi_by_lig = data["smiles"]

    out = pathlib.Path(args.out_dir).resolve()
    (out / "complexes").mkdir(parents=True, exist_ok=True)
    py = str(PROJECT / ".venv" / "Scripts" / "python.exe")
    conv = str(PROJECT / "scripts" / "make_submission_pdb.py")

    rows = []
    for code in args.codes:
        cif = pathlib.Path(args.struct_dir).resolve() / f"{code}.cif"
        if not cif.exists():
            print(f"  !! {code}: no cif at {cif}")
            continue
        lig = entry2lig.get(code)
        smi = smi_by_lig.get(lig) if lig else None
        if not smi:
            print(f"  !! {code}: no SMILES for ligand {lig}")
            continue
        dest = out / "complexes" / f"{code}.pdb"
        r = subprocess.run(
            [py, "-I", conv, "--cif", str(cif), "--out", str(dest),
             "--lig", lig, "--protein-chains", args.protein_chains],
            text=True, capture_output=True)
        if r.returncode != 0:
            print(f"  !! {code}: {r.stderr.strip()[-160:]}")
            continue
        print("  " + r.stdout.strip())
        rows.append({"Molecule_Name": code, "SMILES": smi})

    csv_path = out / "selftest_smiles.csv"
    with open(csv_path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=["Molecule_Name", "SMILES"])
        w.writeheader()
        w.writerows(rows)
    print(f"\n{len(rows)} complexes -> {out / 'complexes'}")
    print(f"SMILES -> {csv_path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
