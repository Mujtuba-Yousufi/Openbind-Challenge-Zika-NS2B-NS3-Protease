"""Is PoseBusters' tetrahedral_chirality verdict right? Check it with RDKit CIP.

Before optimising against a gate, confirm the gate measures what it claims.
40 submitted poses fail `tetrahedral_chirality`, and that number is about to
drive pose swaps -- so it is worth an independent instrument.

PoseBusters compares the pose against a reference molecule. For blinded
compounds there is no crystal ligand, so the reference is an ETKDG embedding
of the blinded SMILES (`pb_cofold.py`). If that embedding ever failed to
honour the SMILES' assigned stereochemistry, the check would be measuring the
embedder, not the pose.

This bypasses the reference entirely:

  * read the pose, assign bond orders from the SMILES, then
    `AssignStereochemistryFrom3D` -- CIP codes derived from the COORDINATES;
  * parse the SMILES and assign stereochemistry -- CIP codes from the string;
  * map reference atoms onto pose atoms by substructure match and compare the
    CIP code at every stereocentre.

Symmetry matters: a molecule can match its own graph several ways, and only
some mappings are stereochemically consistent. So ALL matches are tried and
the compound counts as correct if ANY mapping agrees -- the same semantics a
reference-based check should have.

Agreement with PoseBusters is the result. Disagreement means one of the two is
wrong and no swapping should happen until it is resolved.

Usage:
  python scripts/chirality_validate.py
"""
from __future__ import annotations

import csv
import pathlib
import sys
import tempfile

from rdkit import Chem, RDLogger

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from score_submission import ligand_mol, split_complex  # noqa: E402

RDLogger.DisableLog("rdApp.*")

PROJECT = pathlib.Path(__file__).resolve().parent.parent
OUT = PROJECT / "data/cofold_prod"
SUB = OUT / "submission"
BLIND = PROJECT / "data/test_blinded.csv"


def cip_map(mol):
    """{atom_idx: CIP label} using the NEW CIP labeller, not `_CIPCode`.

    ⛔ `AssignStereochemistry` + the `_CIPCode` property is the legacy
    labeller and it SILENTLY MISSES centres. On blind_challenge_110 it labels
    1 of 3 centres: `FindMolChiralCenters(useLegacyImplementation=False)`
    returns (6,'S'), (8,'r'), (21,'S') while `_CIPCode` exists only on 21.
    Comparing only the labelled atom declared that pose correct when its
    configuration at atom 6 is inverted -- PoseBusters caught it and the first
    version of this script did not.

    Labels are R/S (true centres), r/s (pseudo-asymmetric) or '?' when the
    structure does not define one.
    """
    return dict(
        Chem.FindMolChiralCenters(
            mol, includeUnassigned=True, useLegacyImplementation=False
        )
    )


def chirality_ok(pose_pdb: pathlib.Path, smi: str, tmp: pathlib.Path):
    """(ok, n_centres, detail). ok is None when it cannot be decided."""
    _, lig = split_complex(pose_pdb, tmp)
    pose, err = ligand_mol(lig, smi)
    if pose is None:
        return None, 0, f"ligand build failed: {err}"
    pose = Chem.Mol(pose)
    try:
        Chem.AssignStereochemistryFrom3D(pose)
    except Exception as e:  # noqa: BLE001
        return None, 0, f"AssignStereochemistryFrom3D: {e}"

    ref = Chem.MolFromSmiles(smi)
    if ref is None:
        return None, 0, "unparseable SMILES"
    ref = Chem.RemoveAllHs(ref)
    # only centres the SMILES actually specifies are testable
    ref_cip = {
        i: c for i, c in cip_map(ref).items() if c != "?"
    }
    if not ref_cip:
        return None, 0, "no assigned tetrahedral centre"

    pose_cip = cip_map(pose)
    matches = pose.GetSubstructMatches(
        ref, uniquify=False, useChirality=False, maxMatches=2000
    )
    if not matches:
        return None, len(ref_cip), "no substructure match"

    best, best_detail = -1, ""
    for m in matches:
        agree = sum(
            1 for i, code in ref_cip.items()
            if pose_cip.get(m[i]) == code
        )
        if agree > best:
            undef = [
                i for i in ref_cip if pose_cip.get(m[i]) == "?"
            ]
            inv = [
                i for i in ref_cip
                if pose_cip.get(m[i]) not in ("?", ref_cip[i])
            ]
            best = agree
            best_detail = (
                f"agrees {agree}/{len(ref_cip)}; "
                f"inverted {len(inv)}, undefined-in-pose {len(undef)}"
            )
        if agree == len(ref_cip):
            return True, len(ref_cip), "all centres agree"
    return False, len(ref_cip), best_detail


def main() -> int:
    smiles = {
        r["Molecule_Name"]: r["SMILES"]
        for r in csv.DictReader(open(BLIND, encoding="utf-8"))
    }
    pb = {
        r["name"]: r
        for r in csv.DictReader(
            open(OUT / "cofold_prod_posebusters.csv", encoding="utf-8")
        )
    }

    rows = []
    with tempfile.TemporaryDirectory() as td:
        tmp = pathlib.Path(td)
        for i, name in enumerate(sorted(smiles), 1):
            ok, ncen, detail = chirality_ok(SUB / f"{name}.pdb",
                                            smiles[name], tmp)
            if ncen == 0:
                continue
            note = pb[name].get("note", "")
            pb_fail = "tetrahedral_chirality" in note
            rows.append({
                "name": name,
                "n_centres": ncen,
                "cip_ok": "" if ok is None else int(ok),
                "pb_chirality_fail": int(pb_fail),
                "pb18": pb[name]["pb18"],
                "pb22": pb[name]["pb22"],
                "detail": detail,
            })
            if i % 100 == 0:
                print(f"  {i}/{len(smiles)}", flush=True)

    path = OUT / "chirality_validate.csv"
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    n = len(rows)
    undec = [r for r in rows if r["cip_ok"] == ""]
    dec = [r for r in rows if r["cip_ok"] != ""]
    print("")
    print(f"compounds with an assigned tetrahedral centre: {n}")
    print(f"  undecidable by CIP: {len(undec)}")
    cip_bad = sum(1 for r in dec if not int(r["cip_ok"]))
    pb_bad = sum(1 for r in dec if int(r["pb_chirality_fail"]))
    print(f"  CIP says wrong        : {cip_bad}/{len(dec)}")
    print(f"  PoseBusters says wrong: {pb_bad}/{len(dec)}")

    agree = sum(
        1 for r in dec
        if (not int(r["cip_ok"])) == bool(int(r["pb_chirality_fail"]))
    )
    print("")
    print(f"AGREEMENT: {agree}/{len(dec)} "
          f"({100 * agree / len(dec):.1f}%)")
    disagree = [
        r for r in dec
        if (not int(r["cip_ok"])) != bool(int(r["pb_chirality_fail"]))
    ]
    if disagree:
        print(f"  disagreements ({len(disagree)}):")
        for r in disagree[:15]:
            print(f"    {r['name']}: CIP ok={r['cip_ok']} "
                  f"PB fail={r['pb_chirality_fail']} "
                  f"centres={r['n_centres']}  {r['detail']}")
        print("  -> one instrument is wrong; do not swap on chirality yet")
    else:
        print("  the two instruments agree completely; the 40 failures are "
              "real stereochemistry errors in the poses, not an artefact of "
              "the ETKDG reference")
    print("")
    print(f"table: {path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
