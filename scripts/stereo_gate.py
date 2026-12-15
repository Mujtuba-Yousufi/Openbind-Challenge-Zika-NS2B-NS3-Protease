"""Run the project's exact pb18/pb22 gate over an arbitrary directory of complexes.

Mirrors `pb_pool.py`'s column logic exactly -- base checks are every column
that is NOT an identity check and does NOT match PB_EXCLUDE_SUBSTR. It does
NOT use PoseBusters' full_report, which reports 30 columns rather than 22 and
has previously inverted a clean result into a reported null.
"""
from __future__ import annotations

import argparse
import collections
import csv
import io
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
BLIND = PROJECT / "data/test_blinded.csv"


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    from posebusters import PoseBusters

    smiles = {r["Molecule_Name"]: r["SMILES"]
              for r in csv.DictReader(io.open(BLIND, encoding="utf-8"))}
    d = pathlib.Path(args.dir)
    names = sorted(p.stem for p in d.glob("*.pdb"))
    assert names, "no .pdb files in %s" % d
    print("%d complexes in %s" % (len(names), d))

    buster = PoseBusters(config="dock", max_workers=0)
    buster_id = PoseBusters(config="redock", max_workers=0)
    out, fails = [], collections.Counter()

    with tempfile.TemporaryDirectory() as td:
        tmp = pathlib.Path(td)
        for name in names:
            smi = smiles[name]
            ref = Chem.AddHs(Chem.MolFromSmiles(smi))
            have_ref = AllChem.EmbedMolecule(ref, randomSeed=0xC0FFEE) == 0
            if have_ref:
                ref = Chem.RemoveAllHs(ref)
            rec = {"name": name, "pb18": 0, "pb22": 0, "note": ""}
            try:
                prot_p, lig_p = split_complex(d / (name + ".pdb"), tmp)
                mol, err = ligand_mol(lig_p, smi)
                if mol is None:
                    rec["note"] = err or "ligand build failed"
                    out.append(rec)
                    print("%-22s %s" % (name, rec["note"]))
                    continue
                row = buster.bust([mol], None, str(prot_p)).iloc[0].to_dict()
                base = [c for c in row if c not in IDENTITY_CHECKS
                        and PB_EXCLUDE_SUBSTR not in c.lower()]
                bad = [c for c in base if not bool(row[c])]
                rec["pb18"] = int(not bad)
                if bad:
                    rec["note"] = "PB18: " + ",".join(bad)
                    for c in bad:
                        fails[c] += 1
                if have_ref:
                    idrow = buster_id.bust([mol], ref, str(prot_p)).iloc[0].to_dict()
                    present = [c for c in IDENTITY_CHECKS if c in idrow]
                    idbad = [c for c in present if not bool(idrow[c])]
                    rec["pb22"] = int(not bad and len(present) == len(IDENTITY_CHECKS)
                                      and not idbad)
                    for c in idbad:
                        fails[c] += 1
                    if not bad and idbad:
                        rec["note"] = "PB22: " + ",".join(idbad)
            except Exception as e:  # noqa: BLE001
                rec["note"] = "%s: %s" % (type(e).__name__, e)
            print("%-22s pb18=%d pb22=%d  %s"
                  % (name, rec["pb18"], rec["pb22"], rec["note"]))
            out.append(rec)

    with io.open(args.out, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=["name", "pb18", "pb22", "note"])
        w.writeheader()
        w.writerows(out)
    n22 = sum(r["pb22"] for r in out)
    n18 = sum(r["pb18"] for r in out)
    print()
    print("pb18 %d/%d   pb22 %d/%d" % (n18, len(out), n22, len(out)))
    if fails:
        print("failed checks: %s" % fails.most_common())
    print("-> %s" % args.out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
