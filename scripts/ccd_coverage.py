"""Do the 400 blinded compounds have CCD codes Boltz-2 would recognise?

Context: Huddleston & Walters (2026-11-18) show Boltz-2 gains ~22 pp from CCD
input, that the gain is memorisation of deposited ATOM NAMES (not the stored
conformer), and that it **vanishes or reverses after the training cutoff**
(PXR 24 -> 20 %, random PDB 50 -> 46 %). The challenge references are withheld
unreleased structures, so they are post-cutoff by construction and the expected
effect is zero to negative.

Before accepting that argument, establish whether the question is even live:
how many of the 400 blinded SMILES exist as a component in Boltz's own local
CCD cache (`~/.boltz/mols`, one pickled RDKit mol per code)?

Matching is by **InChIKey**, with the connectivity-only layer reported
separately, because a CCD match that differs in stereochemistry or protonation
is not the same molecule and would hand the model the wrong ligand.

⛔ Use Windows-style paths here. A Git Bash `/c/...` path silently fails every
`os.path.exists`, which already produced one false "0 of 150" result.

Usage:
  python scripts/ccd_coverage.py
"""
from __future__ import annotations

import collections
import csv
import pathlib
import pickle
import sys

from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")

PROJECT = pathlib.Path(__file__).resolve().parent.parent
MOLS = pathlib.Path("<WINHOME>/.boltz/mols")
BLIND = PROJECT / "data/test_blinded.csv"
OUT = PROJECT / "data/cofold_prod/ccd_coverage.csv"


def inchikey(mol):
    try:
        m = Chem.Mol(mol)
        m = Chem.RemoveAllHs(m)
        Chem.SanitizeMol(m)
        return Chem.MolToInchiKey(m)
    except Exception:  # noqa: BLE001
        return None


def main() -> int:
    if not MOLS.is_dir():
        print(f"ABORT: {MOLS} is not a directory", file=sys.stderr)
        return 1
    files = sorted(MOLS.glob("*.pkl"))
    print(f"CCD cache components: {len(files)}", flush=True)

    full = collections.defaultdict(list)
    skel = collections.defaultdict(list)
    bad = 0
    for i, p in enumerate(files, 1):
        try:
            with open(p, "rb") as fh:
                mol = pickle.load(fh)
        except Exception:  # noqa: BLE001
            bad += 1
            continue
        k = inchikey(mol)
        if k is None:
            bad += 1
            continue
        full[k].append(p.stem)
        skel[k.split("-")[0]].append(p.stem)
        if i % 5000 == 0:
            print(f"  indexed {i}/{len(files)}", flush=True)
    print(f"indexed {sum(len(v) for v in full.values())} components, "
          f"{bad} unreadable")

    blind = list(csv.DictReader(open(BLIND, encoding="utf-8")))
    rows = []
    counts = collections.Counter()
    for b in blind:
        m = Chem.MolFromSmiles(b["SMILES"])
        if m is None:
            counts["unparseable blinded SMILES"] += 1
            continue
        k = Chem.MolToInchiKey(Chem.RemoveAllHs(m))
        exact = full.get(k, [])
        conn = [c for c in skel.get(k.split("-")[0], []) if c not in exact]
        if exact:
            counts["exact CCD match"] += 1
        elif conn:
            counts["connectivity-only match"] += 1
        else:
            counts["no CCD component"] += 1
        rows.append({
            "name": b["Molecule_Name"],
            "inchikey": k,
            "exact_ccd": " ".join(sorted(exact)),
            "connectivity_ccd": " ".join(sorted(conn)[:6]),
        })

    with open(OUT, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    print()
    print(f"of the {len(blind)} blinded compounds:")
    for k, v in counts.most_common():
        print(f"  {v:4d}  {k}")
    hits = [r for r in rows if r["exact_ccd"]]
    for r in hits[:20]:
        print(f"    {r['name']} -> {r['exact_ccd']}")
    print()
    print(f"table: {OUT}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
