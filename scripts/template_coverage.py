"""Quantify how much of the 400-compound blind set is covered by public
co-crystallised ZIKV NS2B-NS3 ligands.

For each challenge compound, finds the public PDB co-crystal ligand with the
largest maximum common substructure (MCS) and reports:
  - mcs_frac : MCS heavy atoms / challenge-compound heavy atoms
  - tanimoto : ECFP4 Tanimoto to that same best template
This is the headline feasibility number for a template-transplant strategy.

Inputs are passed as paths; nothing is imported from the data directory.
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
from collections import Counter

from rdkit import Chem, RDLogger
from rdkit.Chem import rdFMCS, rdFingerprintGenerator
from rdkit.Chem import DataStructs

RDLogger.DisableLog("rdApp.*")


def load_challenge(path: str) -> list[tuple[str, Chem.Mol]]:
    out = []
    with open(path, newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            m = Chem.MolFromSmiles(row["SMILES"])
            if m is not None:
                out.append((row["Molecule_Name"], m))
    return out


def load_templates(path: str) -> tuple[list[tuple[str, Chem.Mol]], dict]:
    data = json.load(open(path, encoding="utf-8"))
    lig2entries: dict[str, list[tuple[str, str]]] = {}
    for entry, date, code in data["pairs"]:
        lig2entries.setdefault(code, []).append((entry, date))
    mols = []
    for code, smi in data["smiles"].items():
        if not smi:
            continue
        m = Chem.MolFromSmiles(smi)
        if m is not None and m.GetNumHeavyAtoms() >= 8:
            mols.append((code, m))
    return mols, lig2entries


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--challenge", required=True)
    ap.add_argument("--templates", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    ch = load_challenge(args.challenge)
    tp, lig2entries = load_templates(args.templates)
    print(f"challenge compounds parsed : {len(ch)}")
    print(f"template ligands parsed    : {len(tp)}")

    gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
    ch_fp = [gen.GetFingerprint(m) for _, m in ch]
    tp_fp = [gen.GetFingerprint(m) for _, m in tp]

    rows = []
    for i, (name, cm) in enumerate(ch):
        sims = DataStructs.BulkTanimotoSimilarity(ch_fp[i], tp_fp)
        # MCS is expensive: only run it on the 12 most similar templates
        order = sorted(range(len(tp)), key=lambda j: -sims[j])[:12]
        best = (0, 0.0, None)  # (mcs_atoms, tanimoto, template_code)
        for j in order:
            res = rdFMCS.FindMCS(
                [cm, tp[j][1]],
                ringMatchesRingOnly=True,
                completeRingsOnly=True,
                matchValences=False,
                bondCompare=rdFMCS.BondCompare.CompareOrderExact,
                atomCompare=rdFMCS.AtomCompare.CompareElements,
                timeout=5,
            )
            n = res.numAtoms if res and not res.canceled else 0
            if n > best[0]:
                best = (n, sims[j], tp[j][0])
        ha = cm.GetNumHeavyAtoms()
        rows.append(
            {
                "Molecule_Name": name,
                "heavy_atoms": ha,
                "best_template_lig": best[2],
                "mcs_atoms": best[0],
                "mcs_frac": round(best[0] / ha, 3) if ha else 0.0,
                "tanimoto": round(best[1], 3),
                "template_entries": ";".join(
                    e for e, _ in lig2entries.get(best[2], [])
                ),
            }
        )
        if (i + 1) % 50 == 0:
            print(f"  ...{i + 1}/{len(ch)}", file=sys.stderr)

    with open(args.out, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    fr = sorted(r["mcs_frac"] for r in rows)
    tn = sorted(r["tanimoto"] for r in rows)

    def pct(v, q):
        return v[int(q * (len(v) - 1))]

    print()
    print("=== MCS coverage of challenge compound by its best public template ===")
    print(
        "mcs_frac   p10 %.2f  p25 %.2f  median %.2f  p75 %.2f  p90 %.2f"
        % (pct(fr, .10), pct(fr, .25), pct(fr, .50), pct(fr, .75), pct(fr, .90))
    )
    print(
        "tanimoto   p10 %.2f  p25 %.2f  median %.2f  p75 %.2f  p90 %.2f"
        % (pct(tn, .10), pct(tn, .25), pct(tn, .50), pct(tn, .75), pct(tn, .90))
    )
    print()
    for thr in (0.5, 0.6, 0.7, 0.8, 0.9, 1.0):
        n = sum(1 for r in rows if r["mcs_frac"] >= thr)
        print(f"  mcs_frac >= {thr:.1f} : {n:3d}/400  ({100 * n / 400:.1f}%)")
    print()
    for thr in (0.4, 0.5, 0.6, 0.7, 0.8):
        n = sum(1 for r in rows if r["tanimoto"] >= thr)
        print(f"  tanimoto >= {thr:.1f} : {n:3d}/400  ({100 * n / 400:.1f}%)")
    print()
    top = Counter(r["best_template_lig"] for r in rows).most_common(12)
    print("most-used template ligands:")
    for code, n in top:
        ents = lig2entries.get(code, [])
        print(f"  {code}  n={n:3d}  entries={','.join(e for e, _ in ents)[:60]}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
