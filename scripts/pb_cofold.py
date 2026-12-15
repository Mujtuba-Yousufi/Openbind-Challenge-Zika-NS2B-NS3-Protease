"""PoseBusters on the cofold submission -- the one scored gate that needs no reference.

BiSyRMSD and lDDT-PLI both need the answer, so on blinded compounds they are
unmeasurable. PoseBusters is not: it checks the pose against physics and
against the input SMILES. So this gives a real, if partial, reading of one of
the three gates on the actual submission.

Mirrors `score_submission.py`, with one forced substitution: there is no 3D
reference ligand. PoseBusters' `redock` config rejects a flat
`MolFromSmiles` outright -- "Crystal ligand needs at least one conformer" --
so the reference here is an **ETKDG conformer embedded from the SMILES**.
Embedding honours the SMILES' declared stereochemistry, so it is a legitimate
reference for the 4 identity checks (formula, bonds, double-bond stereo,
tetrahedral chirality), which are graph comparisons. It is NOT a legitimate
reference for geometry, so PoseBusters' own RMSD column is excluded from the
verdict, exactly as the scorer excludes it.

The two verdicts come from two separate busts, deliberately:

* `dock` with no reference gives the **18-check** verdict. Nothing about the
  synthetic reference can touch it.
* `redock` against the embedded conformer supplies only the 4 identity
  columns. If that bust fails for a compound, the identity add-on is recorded
  as unavailable and the 18-check verdict still stands.

Reported as a bracket (18-check and 22-check), never as a point estimate: the
configuration the challenge backend gates on is not public, and the two differ
by 6-9 pp on the published baselines.

Usage:
  python scripts/pb_cofold.py [--limit N]
"""
from __future__ import annotations

import argparse
import collections
import csv
import pathlib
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
SUB = PROJECT / "data/cofold_prod/submission"
BLIND = PROJECT / "data/test_blinded.csv"
OUT = PROJECT / "data/cofold_prod"


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--limit", type=int, default=0)
    args = ap.parse_args()

    from posebusters import PoseBusters

    rows = list(csv.DictReader(open(BLIND, encoding="utf-8")))
    smiles = {r["Molecule_Name"]: r["SMILES"] for r in rows}
    names = sorted(p.stem for p in SUB.glob("*.pdb"))
    if args.limit:
        names = names[: args.limit]
    print(f"{len(names)} complexes")

    buster = PoseBusters(config="dock", max_workers=0)
    buster_id = PoseBusters(config="redock", max_workers=0)
    out = []
    fail18 = collections.Counter()
    fail22 = collections.Counter()
    errs = []
    cols: list[str] = []

    with tempfile.TemporaryDirectory() as td:
        tmp = pathlib.Path(td)
        for i, name in enumerate(names, 1):
            pdb = SUB / f"{name}.pdb"
            smi = smiles[name]
            rec = {"name": name, "pb18": 0, "pb22": 0, "id_ok": 0, "note": ""}
            try:
                prot_p, lig_p = split_complex(pdb, tmp)
                mol, err = ligand_mol(lig_p, smi)
                if mol is None:
                    rec["note"] = err or "ligand build failed"
                    errs.append((name, rec["note"]))
                    out.append(rec)
                    continue
                # --- 18-check verdict: no reference involved at all ---
                df = buster.bust([mol], None, str(prot_p))
                row = df.iloc[0].to_dict()
                if not cols:
                    cols = list(row)
                base = [
                    k for k in row
                    if k not in IDENTITY_CHECKS
                    and PB_EXCLUDE_SUBSTR not in k.lower()
                ]
                ok18 = all(bool(row[k]) for k in base)
                rec["pb18"] = int(ok18)
                if not ok18:
                    bad = [k for k in base if not bool(row[k])]
                    for k in bad:
                        fail18[k] += 1
                    rec["note"] = "PB18: " + ",".join(bad)

                # --- identity add-on, against an ETKDG conformer of the SMILES ---
                ref_mol = Chem.AddHs(Chem.MolFromSmiles(smi))
                if AllChem.EmbedMolecule(ref_mol, randomSeed=0xC0FFEE) != 0:
                    rec["id_ok"] = 0
                    rec["note"] = (rec["note"] + "; " if rec["note"] else "") \
                        + "identity unavailable: embedding failed"
                    rec["pb22"] = 0
                else:
                    ref_mol = Chem.RemoveAllHs(ref_mol)
                    idrow = buster_id.bust(
                        [mol], ref_mol, str(prot_p)
                    ).iloc[0].to_dict()
                    present = [k for k in IDENTITY_CHECKS if k in idrow]
                    if len(present) != len(IDENTITY_CHECKS):
                        rec["id_ok"] = 0
                        missing = set(IDENTITY_CHECKS) - set(present)
                        rec["note"] = (rec["note"] + "; " if rec["note"] else "") \
                            + f"identity checks absent: {sorted(missing)}"
                        rec["pb22"] = 0
                    else:
                        rec["id_ok"] = 1
                        idbad = [k for k in present if not bool(idrow[k])]
                        rec["pb22"] = int(ok18 and not idbad)
                        for k in idbad:
                            fail22[k] += 1
                        if ok18 and idbad:
                            rec["note"] = "PB22: " + ",".join(idbad)
            except Exception as e:  # noqa: BLE001
                rec["note"] = f"{type(e).__name__}: {e}"
                errs.append((name, rec["note"]))
            out.append(rec)
            if i % 50 == 0:
                p18 = 100 * sum(r["pb18"] for r in out) / len(out)
                print(f"  {i}/{len(names)}  pb18 running {p18:.1f} %")

    path = OUT / "cofold_prod_posebusters.csv"
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(
            fh, fieldnames=["name", "pb18", "pb22", "id_ok", "note"]
        )
        w.writeheader()
        w.writerows(out)

    n = len(out)
    n18 = sum(r["pb18"] for r in out)
    n22 = sum(r["pb22"] for r in out)
    print(f"\ncolumns returned: {len(cols)}")
    print(f"\nPoseBusters on the submitted pose (model_0), n = {n}")
    nid = sum(r["id_ok"] for r in out)
    print(f"  18-check pass : {n18}/{n} = {100 * n18 / n:.1f} %")
    print(f"  22-check pass : {n22}/{n} = {100 * n22 / n:.1f} %"
          f"   (identity checks available for {nid}/{n})")
    if fail18:
        print("\n  18-check failures by check:")
        for k, v in fail18.most_common():
            print(f"    {k}: {v}")
    if fail22:
        print("\n  identity-check failures (22-check only):")
        for k, v in fail22.most_common():
            print(f"    {k}: {v}")
    if errs:
        print(f"\n  {len(errs)} errors, e.g.:")
        for name, why in errs[:5]:
            print(f"    {name}: {why}")
    print(f"\nper-compound: {path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
