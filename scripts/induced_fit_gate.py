"""Stage 2 of PREREG_induced_fit_periphery.md: the pb22 gate.

⭐ The filed Stage 2 gate is **PoseBusters**, not the vdW proxy that
`induced_fit_rebuild.py` uses to rank conformers. The proxy reproduced the §8ag
pb22 split exactly on the 14 known poses, but it is still a stand-in, and
applying a stricter stand-in than the rule on paper is the same error as
applying a looser one. So every Stage 1 survivor is offered to PoseBusters even
where the proxy still sees a residual overlap.

⛔ The receptor is byte-identical to the base pose, so the protein is reused
straight from `crystal_work/pdb/<name>.pdb` and only the ligand changes. That
is what makes this arm free of `lDDT-LP` risk.

Check logic is `pb_cofold.py`'s, imported from `score_submission.py`, so pb18 /
pb22 mean here exactly what they mean in the production gate
([[posebusters-full-report-verdict-trap]]: 30 columns, not 22; never read
PoseBusters' own `full_report` verdict).

Usage:
  .venv/Scripts/python.exe scripts/induced_fit_gate.py
"""
from __future__ import annotations

import collections
import csv
import io
import pathlib
import sys
import tempfile

from posebusters import PoseBusters
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from score_submission import (  # noqa: E402
    IDENTITY_CHECKS,
    PB_EXCLUDE_SUBSTR,
    split_complex,
)

RDLogger.DisableLog("rdApp.*")
PROJECT = pathlib.Path(__file__).resolve().parent.parent
CP = PROJECT / "data/cofold_prod"
POSES = CP / "crystal_work/pdb"
NEW = CP / "induced_fit"
CAND = ["blind_challenge_095", "blind_challenge_096",
        "blind_challenge_322", "blind_challenge_352"]


def main() -> int:
    smiles = {r["Molecule_Name"]: r["SMILES"] for r in csv.DictReader(
        io.open(PROJECT / "data/test_blinded.csv", encoding="utf-8"))}
    buster = PoseBusters(config="dock", max_workers=0)
    buster_id = PoseBusters(config="redock", max_workers=0)

    print("Stage 2 pb22 gate -- receptor unchanged, ligand re-searched with "
          "the crystal core pinned.\n")
    rows, fails = [], collections.Counter()
    with tempfile.TemporaryDirectory() as td:
        tmp = pathlib.Path(td)
        for name in CAND:
            pose = POSES / ("%s.pdb" % name)
            sdf = NEW / ("%s.sdf" % name)
            rec = {"name": name, "pb18": 0, "pb22": 0, "note": ""}
            if not pose.is_file() or not sdf.is_file():
                rec["note"] = "missing input"
                rows.append(rec)
                continue
            try:
                prot_p, _lig_p = split_complex(pose, tmp)
                mol = Chem.MolFromMolFile(str(sdf), removeHs=True,
                                          sanitize=True)
                if mol is None:
                    rec["note"] = "sdf unreadable"
                    rows.append(rec)
                    continue
                row = buster.bust([mol], None, str(prot_p)).iloc[0].to_dict()
                base = [k for k in row if k not in IDENTITY_CHECKS
                        and PB_EXCLUDE_SUBSTR not in k.lower()]
                ok18 = all(bool(row[k]) for k in base)
                rec["pb18"] = int(ok18)
                bad = [k for k in base if not bool(row[k])]
                for k in bad:
                    fails[k] += 1
                if bad:
                    rec["note"] = "PB18: " + ",".join(bad)

                ref = Chem.AddHs(Chem.MolFromSmiles(smiles[name]))
                if AllChem.EmbedMolecule(ref, randomSeed=0xC0FFEE) != 0:
                    rec["note"] += "; identity embedding failed"
                else:
                    ref = Chem.RemoveAllHs(ref)
                    idrow = buster_id.bust([mol], ref,
                                           str(prot_p)).iloc[0].to_dict()
                    present = [k for k in IDENTITY_CHECKS if k in idrow]
                    if len(present) != len(IDENTITY_CHECKS):
                        rec["note"] += "; identity checks absent"
                    else:
                        idbad = [k for k in present if not bool(idrow[k])]
                        rec["pb22"] = int(ok18 and not idbad)
                        for k in idbad:
                            fails[k] += 1
                        if ok18 and idbad:
                            rec["note"] = "PB22: " + ",".join(idbad)
            except Exception as e:  # noqa: BLE001
                rec["note"] = "%s: %s" % (type(e).__name__, e)
            rows.append(rec)

    print("%-22s %-6s %-6s %s" % ("compound", "pb18", "pb22", "note"))
    for r in rows:
        print("%-22s %-6d %-6d %s" % (r["name"], r["pb18"], r["pb22"],
                                      r["note"][:70]))
    k = sum(r["pb22"] for r in rows)
    print()
    if fails:
        print("failing checks across the arm:")
        for ck, n in fails.most_common():
            print("  %-40s %d" % (ck, n))
    print()
    print("admissible after re-search: %d of %d" % (k, len(CAND)))
    with io.open(CP / "induced_fit_gate.csv", "w", encoding="utf-8",
                 newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["name", "pb18", "pb22", "note"])
        w.writeheader()
        w.writerows(rows)
    print("-> %s" % (CP / "induced_fit_gate.csv"))
    print()
    if k < 2:
        print("⛔ PREREG STOP: fewer than 2 admissible, so there is no archive")
        print("   worth a slot. The arm is CLOSED -- record it and stop.")
        return 1
    print("✅ %d admissible; proceed to packaging on submission_corr9." % k)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
