#!/usr/bin/env python
"""Extend the aligned crystal library with entries that were never attempted.

WHY (docs/PIPELINE.md sec 9)
---------------------------
`crystal_core_check.py` is the only local instrument that can say anything
about a shipped pose without a reference, and it was blind on **61 of 400**
compounds. Not because those compounds are hard: their nearest-analogue
Tanimoto is HIGHER than the covered set's (0.574 vs 0.517). They were blind
because 11 template keys are missing from the library, `9RM6_A1JHN` alone
blocking 36 compounds.

⭐ And the gap is an omission, not a judgement: `library.json["rejected"]` is
**empty**, so the builder never saw these entries. It only ever globbed the 193
cifs that happened to be downloaded, out of 252 in the candidate list. 9RM6 is
a perfectly ordinary two-chain holo structure (NS2B 40 aa + NS3 154 aa +
A1JHN).

WHAT THIS DOES, AND WHAT IT REFUSES TO DO
-----------------------------------------
It ADDS files. It never rewrites an existing one.

⛔ The reference frame must not move. Every prior `d_core` number in the
project was measured in the frame of `6KK4`, so this script aligns each new
entry onto **`data/library/aligned/6KK4.pdb`** -- the reference AS ALREADY
ALIGNED -- rather than recomputing a frame from a changed member set. The frame
is inherited, so the existing 193 are untouched by construction and every
number measured before today stays comparable.

⛔ It reuses `build_template_library.py`'s own helpers (`read_complex`,
`pair_residues`, `iterative_superpose`, `write_transformed`) instead of
reimplementing them. `pair_residues` pairs by residue number and then VERIFIES
against residue identity -- that check is what caught 7HP3's uniform +6 offset,
which no shared-numbering test can detect. Retyping it would be how that trap
fires again.

Gates, per entry, all applied before anything is written:
  1. both chains identified by SEQUENCE against the challenge construct, never
     by chain letter -- letters are per-deposition.
  2. the named ligand present, and its heavy-atom count matching the SMILES.
  3. >= 60 paired CAs at identity >= 0.90.
  4. trimmed fit RMSD <= 1.0 A, the same gate the original 193 passed.

Usage:
  python scripts/extend_template_library.py --raw data/library/fetch_raw --dry-run
  python scripts/extend_template_library.py --raw data/library/fetch_raw --commit
"""

from __future__ import annotations

import argparse
import csv
import io
import json
import pathlib
import sys

import gemmi
import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from build_template_library import (  # noqa: E402
    LIG, NS2B, NS3, iterative_superpose, pair_residues, read_complex,
    write_transformed)
from of3_build_inputs import CHAIN_A, CHAIN_B  # noqa: E402  the construct itself

from rdkit import Chem, RDLogger  # noqa: E402
from rdkit.Chem import AllChem  # noqa: E402

RDLogger.DisableLog("rdApp.*")

PROJECT = pathlib.Path(__file__).resolve().parent.parent
LIBRARY = PROJECT / "data/library"
ALIGNED = LIBRARY / "aligned"
REF_PDB = ALIGNED / "6KK4.pdb"          # the frame, already in the frame
SDF_IN = LIBRARY / "ligands/template_ligands.sdf"

MIN_PAIRS_OK = 60
MIN_IDENT_OK = 0.90
MAX_FIT_RMSD = 1.0                      # the gate the original 193 passed

STD = set("ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER "
          "THR TRP TYR VAL MSE".split())
# crystallisation junk that is never the ligand of interest
JUNK = {"HOH", "DMS", "SO4", "GOL", "EDO", "PEG", "PG4", "ACT", "CL", "NA",
        "MG", "ZN", "CA", "K", "IOD", "BR", "TRS", "MES", "EPE", "FMT", "NO3",
        "PO4", "ACY", "MPD", "1PE", "P6G", "SIN", "CIT", "UNX"}


def one_letter_seq(chain) -> str:
    return gemmi.one_letter_code([r.name for r in chain if r.name in STD])


def identity(a: str, b: str) -> float:
    """Fraction identity of the best global alignment of two sequences."""
    if not a or not b:
        return 0.0
    res = gemmi.align_string_sequences(list(a), list(b), [])
    ga, gb = res.add_gaps(a, 1), res.add_gaps(b, 2)
    n = sum(1 for x, y in zip(ga, gb) if x != "-" and y != "-")
    same = sum(1 for x, y in zip(ga, gb) if x != "-" and y != "-" and x == y)
    return same / n if n else 0.0


def build_complex_pdb(cif: pathlib.Path, lig_code: str,
                      dst: pathlib.Path) -> tuple[bool, str]:
    """Write an A/B/C complex PDB from a raw deposition.

    Chains are chosen by SEQUENCE identity to the challenge construct, never by
    letter: chain letters are per-deposition and a wrong letter is a silent
    drop. The ligand residue is renamed LIG, which is the name every downstream
    consumer selects on.
    """
    st = gemmi.read_structure(str(cif))
    st.setup_entities()
    st.remove_alternative_conformations()
    st.remove_hydrogens()
    if not len(st):
        return False, "no model"
    model = st[0]

    best_a = best_b = None
    for ch in model:
        seq = one_letter_seq(ch)
        if len(seq) < 20:
            continue
        ia, ib = identity(CHAIN_A, seq), identity(CHAIN_B, seq)
        # assign to whichever query chain it matches better
        if ia > ib and ia >= 0.80:
            if best_a is None or len(seq) > len(one_letter_seq(best_a)):
                best_a = ch
        elif ib >= 0.80:
            if best_b is None or len(seq) > len(one_letter_seq(best_b)):
                best_b = ch
    if best_b is None:
        return False, "no NS3-like chain at identity >= 0.80"

    lig_res = None
    for ch in model:
        for r in ch:
            if r.name == lig_code:
                lig_res = r
                break
        if lig_res is not None:
            break
    if lig_res is None:
        present = sorted({r.name for ch in model for r in ch
                          if r.name not in STD and r.name not in JUNK})
        return False, "ligand %s absent (het present: %s)" % (
            lig_code, ",".join(present[:6]) or "none")

    out = gemmi.Structure()
    out.spacegroup_hm = "P 1"
    m = gemmi.Model("1")
    for src, name in ((best_a, NS2B), (best_b, NS3)):
        if src is None:
            continue
        nc = gemmi.Chain(name)
        for r in src:
            if r.name in STD:
                nc.add_residue(r)
        m.add_chain(nc)
    lc = gemmi.Chain(LIG)
    lr = gemmi.Residue()
    lr.name = "LIG"
    lr.seqid = gemmi.SeqId(1, " ")
    for a in lig_res:
        if a.element != gemmi.Element("H"):
            lr.add_atom(a)
    lc.add_residue(lr)
    m.add_chain(lc)
    out.add_model(m)
    out.setup_entities()
    out.write_pdb(str(dst))
    return True, "ok"


def ligand_mol(pdb: pathlib.Path, smiles: str, entry: str, lig_code: str):
    """The aligned ligand with bond orders from the reference SMILES."""
    st = gemmi.read_structure(str(pdb))
    st.setup_entities()
    sel = gemmi.Structure()
    mm = gemmi.Model("1")
    for ch in st[0]:
        if ch.name == LIG:
            mm.add_chain(ch)
    sel.add_model(mm)
    sel.setup_entities()
    block = sel.make_pdb_string()

    raw = Chem.MolFromPDBBlock(block, removeHs=True, sanitize=False)
    if raw is None:
        return None, "ligand pdb block unparseable"
    ref = Chem.MolFromSmiles(smiles)
    if ref is None:
        return None, "reference SMILES unparseable"
    ref = Chem.RemoveAllHs(ref)
    if raw.GetNumAtoms() != ref.GetNumAtoms():
        return None, "heavy-atom count %d != SMILES %d" % (
            raw.GetNumAtoms(), ref.GetNumAtoms())
    try:
        mol = AllChem.AssignBondOrdersFromTemplate(ref, raw)
    except Exception as exc:                                   # noqa: BLE001
        return None, "AssignBondOrdersFromTemplate failed: %s" % exc
    try:
        Chem.SanitizeMol(mol)
    except Exception as exc:                                   # noqa: BLE001
        return None, "sanitize failed: %s" % exc
    mol.SetProp("entry", entry)
    mol.SetProp("lig_code", lig_code)
    mol.SetProp("_Name", "%s_%s" % (entry, lig_code))
    return mol, "ok"


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--raw", required=True,
                    help="directory of raw .cif depositions (untrusted input)")
    ap.add_argument("--only", nargs="*",
                    help="restrict to these entry ids")
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--dry-run", action="store_true")
    g.add_argument("--commit", action="store_true")
    a = ap.parse_args()

    raw = pathlib.Path(a.raw).resolve()
    work = PROJECT / "data/library/extend_work"
    work.mkdir(parents=True, exist_ok=True)

    tdata = json.load(io.open(PROJECT / "data/templates.json", encoding="utf-8"))
    code_by_entry = {e: c for e, _d, c in tdata["pairs"]}
    smiles = tdata["smiles"]

    have = {p.stem for p in ALIGNED.glob("*.pdb")}
    cands = sorted(p for p in raw.glob("*.cif") if p.stem not in have)
    if a.only:
        cands = [p for p in cands if p.stem in set(a.only)]
    print("reference frame : %s (inherited, NOT recomputed)" % REF_PDB.name)
    print("already aligned : %d entries" % len(have))
    print("candidates      : %d\n" % len(cands))

    _st, refca, _lig = read_complex(REF_PDB)
    ref_ns3 = refca[NS3]

    rows, added = [], []
    for cif in cands:
        entry = cif.stem
        lig_code = code_by_entry.get(entry)
        row = {"entry": entry, "lig_code": lig_code or "", "status": "",
               "n_pairs": "", "identity": "", "method": "", "fit_rmsd": "",
               "fit_core": "", "ns2b": "", "ns3": "", "note": ""}
        if lig_code is None:
            row["status"] = "no_lig_code"
            rows.append(row)
            continue

        cx = work / ("%s_complex.pdb" % entry)
        ok, why = build_complex_pdb(cif, lig_code, cx)
        if not ok:
            row["status"] = "complex_failed"
            row["note"] = why
            rows.append(row)
            continue

        _s2, ca, lig = read_complex(cx)
        if NS3 not in ca or not len(lig):
            row["status"] = "missing_ns3_or_lig"
            rows.append(row)
            continue
        row["ns2b"] = len(ca.get(NS2B, []))
        row["ns3"] = len(ca[NS3])

        ri, mi, meth, ident, _nm = pair_residues(ref_ns3, ca[NS3])
        row["method"], row["identity"] = meth, "%.3f" % ident
        row["n_pairs"] = len(ri)
        if len(ri) < MIN_PAIRS_OK or ident < MIN_IDENT_OK:
            row["status"] = "pairing_rejected"
            rows.append(row)
            continue

        P = np.array([ref_ns3[i][3] for i in ri])
        Q = np.array([ca[NS3][i][3] for i in mi])
        # [STOP] FIVE return values: (R, t, rmsd_all, rmsd_core, n_kept).
        # Gate on rmsd_all, which is the quantity the original 193 passed at
        # <= 1.0 A (their untrimmed max was 0.82 A); rmsd_core is recorded
        # because it is what crystal_core_check.py reports.
        R, t, rmsd_all, rmsd_core, nkept = iterative_superpose(Q, P)
        row["fit_rmsd"] = "%.3f" % rmsd_all
        row["fit_core"] = "%.3f" % rmsd_core
        row["note"] = "kept %d/%d CA" % (nkept, len(ri))
        if rmsd_all > MAX_FIT_RMSD:
            row["status"] = "fit_rejected"
            rows.append(row)
            continue

        dst = ALIGNED / ("%s.pdb" % entry)
        if dst.exists():
            row["status"] = "refused_would_overwrite"
            rows.append(row)
            continue

        sm = smiles.get("%s_%s" % (entry, lig_code)) or smiles.get(lig_code)
        if not sm:
            row["status"] = "no_smiles"
            rows.append(row)
            continue

        staged = work / ("%s.pdb" % entry)
        write_transformed(cx, staged, R, t)
        mol, why = ligand_mol(staged, sm, entry, lig_code)
        if mol is None:
            row["status"] = "ligand_failed"
            row["note"] = why
            rows.append(row)
            continue

        row["status"] = "ready"
        rows.append(row)
        added.append((entry, lig_code, staged, mol))

    # ---- report -------------------------------------------------------
    import collections
    by = collections.Counter(r["status"] for r in rows)
    print("%-24s %s" % ("STATUS", "n"))
    for k, v in by.most_common():
        print("  %-22s %d" % (k, v))
    bad = [r for r in rows if r["status"] not in ("ready",)]
    if bad:
        print("\nnot added:")
        for r in bad:
            print("  %-6s %-8s %-22s %s" % (r["entry"], r["lig_code"],
                                            r["status"], r["note"][:70]))
    if added:
        fits = sorted(float(r["fit_rmsd"]) for r in rows
                      if r["status"] == "ready")
        print("\nready: %d   fit RMSD min %.3f median %.3f max %.3f A"
              % (len(added), fits[0], fits[len(fits) // 2], fits[-1]))

    out_csv = LIBRARY / "extend_report.csv"
    with io.open(out_csv, "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print("\nreport -> %s" % out_csv)

    if a.dry_run:
        print("\nDRY RUN -- nothing written to the library.")
        return 0

    # ---- commit: add only, never replace ------------------------------
    import shutil
    sdf_new = LIBRARY / "ligands/template_ligands_extended.sdf"
    n_old = 0
    w = Chem.SDWriter(str(sdf_new))
    for m in Chem.SDMolSupplier(str(SDF_IN), removeHs=True, sanitize=True):
        if m is not None:
            w.write(m)
            n_old += 1
    for entry, lig_code, staged, mol in added:
        dst = ALIGNED / ("%s.pdb" % entry)
        assert not dst.exists(), dst          # add only
        shutil.copyfile(staged, dst)
        w.write(mol)
    w.close()
    print("\nCOMMITTED")
    print("  aligned/ : +%d pdb (now %d)"
          % (len(added), len(list(ALIGNED.glob('*.pdb')))))
    print("  sdf      : %d existing + %d new -> %s"
          % (n_old, len(added), sdf_new.name))

    # ---- keep the INDEXES in step, in the same breath ------------------
    # [STOP] Findings 241-242. This script used to stop here, leaving
    # library.csv (and library.json) describing 193 entries while aligned/
    # held 197. library.csv is where the `site` column lives and 11 scripts
    # read it, so a gate written as
    #     entry in {r["entry"] for r in library.csv if r["site"] == "0"}
    # read "absent" as "not the main site" SILENTLY and dropped all four new
    # entries -- which were the best template for 39 of the 400 compounds.
    # Two indexes for one object set WILL drift; the only safe moment to
    # write the second is the moment the first is written.
    #
    # The SMILES are handed over explicitly because the new ligands are in
    # the extended SDF beside the live one, not in it yet (see the [STOP]
    # below), so scanning the live SDF here would file blank SMILES.
    from library_csv_sync import sync
    print()
    smi = {"%s_%s" % (e, c): Chem.MolToSmiles(m) for e, c, _st, m in added}
    synced = sync(write=True, smiles=smi)
    assert sorted(synced) == sorted(e for e, _c, _s, _m in added), (
        "sync() labelled %s but this run added %s"
        % (sorted(synced), sorted(e for e, _c, _s, _m in added)))
    print("\n[STOP] The new SDF is written BESIDE the old one, not over it.")
    print("       Point crystal_core_check.py at it only after the")
    print("       unchanged-entries check passes.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
