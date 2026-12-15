"""Write rebuilt ligand coordinates back into their source complex PDB.

Only the LIG coordinate columns change: the protein, the atom names, the atom
order and every other field are copied through byte-for-byte, so the file keeps
the exact convention the board has already accepted three times.

Every mapping is re-derived here and ASSERTED rather than trusted from the
rebuild step: element symbols must agree atom by atom, counts must agree, and
the written file is re-read and its CIP codes recomputed from disk. A compound
that fails any of those is dropped, not shipped.
"""
from __future__ import annotations

import argparse
import csv
import io
import json
import pathlib
import sys

from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem

RDLogger.DisableLog("rdApp.*")

PROJECT = pathlib.Path(__file__).resolve().parent.parent
BLIND = PROJECT / "data/test_blinded.csv"


def lig_line_indices(path: pathlib.Path):
    """Line numbers of the LIG atom records, in file order."""
    lines = io.open(path, encoding="utf-8").read().splitlines(True)
    idx = []
    for i, ln in enumerate(lines):
        if ln.startswith(("ATOM  ", "HETATM")) and ln[17:20].strip() == "LIG":
            idx.append(i)
    return lines, idx


def element_of(line: str) -> str:
    e = line[76:78].strip()
    return (e or line[12:16].strip()[:1]).upper()


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--rebuilt", required=True)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--report", required=True)
    args = ap.parse_args()

    smiles = {r["Molecule_Name"]: r["SMILES"]
              for r in csv.DictReader(io.open(BLIND, encoding="utf-8"))}
    res = json.load(io.open(args.rebuilt, encoding="utf-8"))
    dst = pathlib.Path(args.out_dir)
    dst.mkdir(parents=True, exist_ok=True)

    rows, kept, dropped = [], 0, 0
    print("%-22s %8s %8s %6s %s" % ("compound", "n_lig", "rmsd", "CIP", "note"))
    for r in res:
        name = r["name"]
        src = pathlib.Path(r["source"])
        mol = Chem.MolFromMolBlock(r["sdf"], removeHs=False)
        mol = Chem.RemoveAllHs(mol)
        lines, lidx = lig_line_indices(src)
        match = r["match"]

        note = ""
        if len(lidx) != mol.GetNumAtoms():
            note = "ATOM COUNT %d pdb vs %d rebuilt" % (len(lidx), mol.GetNumAtoms())
        elif len(match) != mol.GetNumAtoms():
            note = "match length %d vs %d" % (len(match), mol.GetNumAtoms())
        if note:
            print("%-22s %8d %8s %6s %s" % (name, len(lidx), "-", "-", note))
            dropped += 1
            continue

        # rebuilt atom ti  ->  ligand-submol atom match[ti]  ->  LIG line lidx[...]
        conf = mol.GetConformer()
        ok = True
        for ti in range(mol.GetNumAtoms()):
            tgt = lidx[match[ti]]
            if element_of(lines[tgt]) != mol.GetAtomWithIdx(ti).GetSymbol().upper():
                ok = False
                note = ("ELEMENT MISMATCH at rebuilt %d -> line %d (%s vs %s)"
                        % (ti, tgt, element_of(lines[tgt]),
                           mol.GetAtomWithIdx(ti).GetSymbol()))
                break
        if not ok:
            print("%-22s %8d %8s %6s %s" % (name, len(lidx), "-", "-", note))
            dropped += 1
            continue

        for ti in range(mol.GetNumAtoms()):
            p = conf.GetAtomPosition(ti)
            tgt = lidx[match[ti]]
            ln = lines[tgt]
            lines[tgt] = "%s%8.3f%8.3f%8.3f%s" % (ln[:30], p.x, p.y, p.z, ln[54:])

        out = dst / (name + ".pdb")
        io.open(out, "w", encoding="utf-8", newline="").write("".join(lines))

        # re-read from disk and recompute stereochemistry; trust nothing
        t = Chem.MolFromSmiles(smiles[name])
        Chem.AssignStereochemistry(t, cleanIt=True, force=True)
        ref = dict(Chem.FindMolChiralCenters(
            t, force=True, includeUnassigned=True, useLegacyImplementation=False))
        back = read_lig(out, t)
        if back is None:
            print("%-22s %8d %8s %6s %s" % (name, len(lidx), "-", "FAIL",
                                            "written file will not parse"))
            out.unlink()
            dropped += 1
            continue
        got = dict(Chem.FindMolChiralCenters(
            back, force=True, includeUnassigned=True,
            useLegacyImplementation=False))
        if got != ref:
            print("%-22s %8d %8.3f %6s %s"
                  % (name, len(lidx), r["rmsd"], "WRONG",
                     "stereo lost on write -- dropped"))
            out.unlink()
            dropped += 1
            continue

        print("%-22s %8d %8.3f %6s %s" % (name, len(lidx), r["rmsd"], "OK",
                                          r["method"]))
        kept += 1
        rows.append({"name": name, "rmsd": round(r["rmsd"], 3),
                     "method": r["method"], "source": str(src), "pdb": str(out)})

    with io.open(args.report, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=["name", "rmsd", "method", "source", "pdb"])
        w.writeheader()
        w.writerows(rows)
    print()
    print("written and re-verified from disk: %d   dropped: %d" % (kept, dropped))
    print("-> %s" % args.report)
    return 0


def read_lig(pdb, template):
    cplx = Chem.MolFromPDBFile(str(pdb), removeHs=False, sanitize=False)
    if cplx is None:
        return None
    lig, amap = Chem.RWMol(), {}
    src = cplx.GetConformer()
    for a in cplx.GetAtoms():
        if a.GetPDBResidueInfo().GetResidueName().strip() == "LIG":
            amap[a.GetIdx()] = lig.AddAtom(Chem.Atom(a.GetAtomicNum()))
    for b in cplx.GetBonds():
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        if i in amap and j in amap:
            lig.AddBond(amap[i], amap[j], b.GetBondType())
    conf = Chem.Conformer(lig.GetNumAtoms())
    for o, nw in amap.items():
        conf.SetAtomPosition(nw, src.GetAtomPosition(o))
    m = lig.GetMol()
    m.AddConformer(conf, assignId=True)
    try:
        Chem.SanitizeMol(m)
        m = AllChem.AssignBondOrdersFromTemplate(template, m)
    except Exception:
        return None
    m = Chem.RemoveAllHs(m)
    Chem.AssignStereochemistryFrom3D(m)
    return m


if __name__ == "__main__":
    raise SystemExit(main())
