"""Turn each aligned template ligand into a chemically correct 3D molecule.

The complexes carry LIG as bare heavy atoms with no CONECT records, which is
all the submission format wants but useless as a transplant source: an MCS
needs bond orders, rings and stereo. Those come from the deposited chemical
component SMILES, mapped onto the crystal coordinates with
AssignBondOrdersFromTemplate.

Three traps this guards against:

  1. A PDB-derived mol has no hydrogens here (gemmi stripped them upstream),
     but RDKit's own removeHs on a PDB read does NOT strip them -- the atom
     count is therefore asserted, not assumed.
  2. AssignBondOrdersFromTemplate matches the template as a SUBSTRUCTURE, so a
     partially modelled ligand (common: a disordered tail left out of the
     density) can match a fragment and come back looking fine. Heavy-atom
     counts are compared both ways and a shortfall is reported, not absorbed.
  3. Stereo is absent from coordinates until perceived. It is assigned from
     the 3D structure AFTER bond orders land, so the written molecule carries
     the crystal's own stereochemistry rather than the SMILES string's.
"""
from __future__ import annotations

import argparse
import collections
import csv
import json
import pathlib

from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem

RDLogger.DisableLog("rdApp.*")

LIG_CHAIN = "C"


def lig_block(pdb: pathlib.Path) -> tuple[str, int]:
    """PDB lines for the LIG residue only, plus their count."""
    keep = []
    for ln in pdb.read_text(encoding="utf-8", errors="replace").splitlines():
        if ln.startswith(("ATOM", "HETATM")) and ln[17:20].strip() == "LIG":
            keep.append(ln)
    return "\n".join(keep) + "\nEND\n", len(keep)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--aligned-dir", required=True)
    ap.add_argument("--library", required=True)
    ap.add_argument("--templates", required=True)
    ap.add_argument("--out-dir", required=True)
    args = ap.parse_args()

    lib = json.load(open(args.library, encoding="utf-8"))
    tdata = json.load(open(args.templates, encoding="utf-8"))
    smiles = tdata["smiles"]
    out = pathlib.Path(args.out_dir).resolve()
    out.mkdir(parents=True, exist_ok=True)

    adir = pathlib.Path(args.aligned_dir).resolve()
    rows, fails = [], collections.Counter()
    writer = Chem.SDWriter(str(out / "template_ligands.sdf"))

    for entry, meta in sorted(lib["entries"].items()):
        code = meta.get("lig_code", "")
        smi = smiles.get(code, "")
        pdb = adir / f"{entry}.pdb"
        rec = {"entry": entry, "lig_code": code, "site": meta["site"],
               "n_heavy_pdb": "", "n_heavy_smiles": "", "status": "",
               "smiles_out": ""}

        if not pdb.exists():
            rec["status"] = "no_aligned_pdb"
            fails["no_aligned_pdb"] += 1
            rows.append(rec)
            continue
        if not smi:
            rec["status"] = "no_component_smiles"
            fails["no_component_smiles"] += 1
            rows.append(rec)
            continue

        block, nline = lig_block(pdb)
        pm = Chem.MolFromPDBBlock(block, removeHs=False, sanitize=False)
        if pm is None:
            rec["status"] = "pdb_parse_failed"
            fails["pdb_parse_failed"] += 1
            rows.append(rec)
            continue

        # trap 1: the block must already be heavy-atom only
        nh = sum(1 for a in pm.GetAtoms() if a.GetAtomicNum() == 1)
        if nh:
            rec["status"] = f"unexpected_{nh}_hydrogens"
            fails["unexpected_hydrogens"] += 1
            rows.append(rec)
            continue

        ref = Chem.MolFromSmiles(smi)
        if ref is None:
            rec["status"] = "component_smiles_unparsable"
            fails["component_smiles_unparsable"] += 1
            rows.append(rec)
            continue
        # RemoveHs KEEPS stereo-defining explicit hydrogens, so a component
        # SMILES that pins a double bond with [H] (e.g. a guanidine imine)
        # stays one atom larger than its own heavy-atom count. That extra atom
        # is invisible to GetNumHeavyAtoms and fatal to the substructure match
        # AssignBondOrdersFromTemplate runs -- it cost 25 of 193 templates.
        # Stereo is re-perceived from 3D below, so dropping it here is free.
        ref = Chem.RemoveAllHs(ref)
        rec["n_heavy_pdb"] = pm.GetNumAtoms()
        rec["n_heavy_smiles"] = ref.GetNumAtoms()

        # trap 2: a substructure match on a partial ligand looks like success
        if pm.GetNumAtoms() != ref.GetNumAtoms():
            rec["status"] = "atom_count_mismatch"
            fails["atom_count_mismatch"] += 1
            rows.append(rec)
            continue

        try:
            mol = AllChem.AssignBondOrdersFromTemplate(ref, pm)
        except Exception as exc:  # noqa: BLE001
            rec["status"] = f"bond_order_failed:{type(exc).__name__}"
            fails["bond_order_failed"] += 1
            rows.append(rec)
            continue

        try:
            Chem.SanitizeMol(mol)
        except Exception as exc:  # noqa: BLE001
            rec["status"] = f"sanitize_failed:{type(exc).__name__}"
            fails["sanitize_failed"] += 1
            rows.append(rec)
            continue

        # trap 3: stereo from the crystal, not from the SMILES string
        Chem.AssignStereochemistryFrom3D(mol)
        mol.SetProp("_Name", f"{entry}_{code}")
        mol.SetProp("entry", entry)
        mol.SetProp("lig_code", code)
        mol.SetProp("site", str(meta["site"]))
        mol.SetProp("component_smiles", smi)
        rec["smiles_out"] = Chem.MolToSmiles(mol)
        rec["status"] = "ok"
        rows.append(rec)
        writer.write(mol)
        Chem.MolToMolFile(mol, str(out / f"{entry}.sdf"))

    writer.close()

    ok = [r for r in rows if r["status"] == "ok"]
    print(f"templates in library: {len(rows)}")
    print(f"usable 3D ligands:    {len(ok)}")
    if fails:
        print("failures:")
        for k, v in fails.most_common():
            print(f"  {k}: {v}")
        bad = [r for r in rows if r["status"] != "ok"]
        for r in bad[:12]:
            print(f"    {r['entry']} ({r['lig_code']}): {r['status']} "
                  f"pdb={r['n_heavy_pdb']} smiles={r['n_heavy_smiles']}")

    by_site = collections.Counter(r["site"] for r in ok)
    print()
    print("usable ligands by site: " +
          ", ".join(f"site {s}: {n}" for s, n in sorted(by_site.items())))

    # how much chemical diversity does the active-site set actually hold?
    main = [r for r in ok if r["site"] == 0]
    uniq = {r["smiles_out"] for r in main}
    print(f"active-site (site 0) usable templates: {len(main)}, "
          f"{len(uniq)} distinct molecules")

    with open(out / "extraction.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print(f"wrote {out / 'template_ligands.sdf'} and extraction.csv")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
