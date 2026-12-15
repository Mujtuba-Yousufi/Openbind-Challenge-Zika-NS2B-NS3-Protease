"""Corroborate the Stage 1 result with an instrument that shares no code with
OpenStructure.

⭐ Why this exists. Stage 1 says Protenix reaches oracle 7/15 where of3-ob
reaches 1/15, discordance 6-0, exact McNemar p = 0.0312 — and 6-0 is the
*minimum* split that clears p < 0.05 at n = 15, i.e. the result sits exactly on
the edge the pre-registration drew. A claim that tight should not rest on one
scorer, especially one whose permissive path recovered 55 of 75 rows. So the
same poses are re-read here through:

  * protein superposition by SEQUENCE alignment, never by residue number —
    crystal numbering differs from the predicted construct's (7HP3 is +6), and
    a number-paired superposition fails silently
    ([[residue-number-pairing-blind-to-offset]]). The fit RMSD is reported and
    gated, so a bad correspondence cannot pass as a good pose;
  * RDKit `CalcRMS`, which is symmetry-corrected and does NOT re-align, so the
    number measures the pose in the reference frame rather than the best
    possible rigid fit;
  * bond orders assigned from the query SMILES after `RemoveAllHs`
    ([[removehs-keeps-stereo-hydrogens]]).

⚠️ This is NOT a reproduction of BiSyRMSD. BiSyRMSD superposes on binding-site
residues; this superposes on all shared CA, so the two numbers differ by
construction. It is a second opinion on the same question: are those poses
actually near the crystal ligand, or is the scorer flattering them?

Usage:
  python scripts/px_verify_independent.py
"""
from __future__ import annotations

import csv
import difflib
import pathlib
import sys

import gemmi
import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, rdMolAlign

RDLogger.DisableLog("rdApp.*")
PROJECT = pathlib.Path(__file__).resolve().parent.parent
OUT = PROJECT / "data/cofold_prod"
ALIGNED = PROJECT / "data/library/aligned"
BENCH = OUT / "bench150.csv"
FIT_GATE = 2.0          # A; backbone fit of the same protein must beat this


def chains(pdb: pathlib.Path):
    """-> {chain: (one-letter seq, [CA xyz per residue])}, plus HETATM groups."""
    st = gemmi.read_structure(str(pdb))
    st.remove_waters()
    st.remove_hydrogens()
    prot, het = {}, []
    for ch in st[0]:
        seq, cas, ok = [], [], True
        for r in ch:
            code = gemmi.find_tabulated_residue(r.name)
            if code is not None and code.is_amino_acid():
                ca = next((a for a in r if a.name == "CA"), None)
                if ca is None:
                    continue
                seq.append(gemmi.find_tabulated_residue(r.name).one_letter_code
                           .upper())
                cas.append([ca.pos.x, ca.pos.y, ca.pos.z])
            else:
                ok = False
                het.append((ch.name, r))
        if seq:
            prot[ch.name] = ("".join(seq), np.asarray(cas, dtype=float))
        del ok
    return prot, het


def kabsch(P, Q):
    pc, qc = P.mean(0), Q.mean(0)
    H = (P - pc).T @ (Q - qc)
    U, _, Vt = np.linalg.svd(H)
    D = np.diag([1.0, 1.0, np.sign(np.linalg.det(Vt.T @ U.T))])
    R = Vt.T @ D @ U.T
    return R, qc - R @ pc


def correspond(model_prot, ref_prot):
    """CA pairs from SEQUENCE alignment over all chains. Numbering is ignored."""
    P, Q = [], []
    for mc, (mseq, mca) in sorted(model_prot.items()):
        best = None
        for rc, (rseq, rca) in sorted(ref_prot.items()):
            sm = difflib.SequenceMatcher(None, mseq, rseq, autojunk=False)
            blocks = [b for b in sm.get_matching_blocks() if b.size >= 5]
            tot = sum(b.size for b in blocks)
            if best is None or tot > best[0]:
                best = (tot, rc, blocks, mca, rca)
        if best is None or best[0] < 20:
            continue
        _tot, _rc, blocks, mca, rca = best
        for b in blocks:
            for k in range(b.size):
                P.append(mca[b.a + k])
                Q.append(rca[b.b + k])
    return np.asarray(P, dtype=float), np.asarray(Q, dtype=float)


def lig_mol(res, smiles: str):
    """RDKit mol for one HETATM residue, bond orders from the query SMILES."""
    lines = []
    for i, a in enumerate(res, 1):
        lines.append(
            "HETATM%5d %-4s %3s A%4d    %8.3f%8.3f%8.3f  1.00  0.00          %2s"
            % (i, a.name[:4], "LIG", 1, a.pos.x, a.pos.y, a.pos.z,
               a.element.name.upper()))
    blk = "\n".join(lines) + "\nEND\n"
    raw = Chem.MolFromPDBBlock(blk, removeHs=True, sanitize=False)
    if raw is None:
        return None
    tmpl = Chem.MolFromSmiles(smiles)
    if tmpl is None:
        return None
    tmpl = Chem.RemoveAllHs(tmpl)
    try:
        m = AllChem.AssignBondOrdersFromTemplate(tmpl, raw)
    except Exception:                                          # noqa: BLE001
        try:
            Chem.SanitizeMol(raw)
        except Exception:                                      # noqa: BLE001
            return None
        return raw
    return m


def rmsd_one(model_pdb: pathlib.Path, ref_pdb: pathlib.Path, smiles: str):
    mp, mh = chains(model_pdb)
    rp, rh = chains(ref_pdb)
    P, Q = correspond(mp, rp)
    if len(P) < 50:
        return None, None, "only %d CA pairs" % len(P)
    R, t = kabsch(P, Q)
    fit = float(np.sqrt((((R @ P.T).T + t - Q) ** 2).sum(1).mean()))
    if fit > FIT_GATE:
        return None, fit, "fit RMSD %.2f A exceeds gate" % fit

    mlig = [r for _c, r in mh if r.name == "LIG"]
    if len(mlig) != 1:
        return None, fit, "model has %d LIG" % len(mlig)
    # the crystal ligand: the biggest non-solvent HETATM group
    cand = [r for _c, r in rh if r.name not in ("HOH", "DOD") and len(r) >= 6]
    if not cand:
        return None, fit, "no crystal ligand in reference"
    rlig = max(cand, key=len)

    mm = lig_mol(mlig[0], smiles)
    rm = lig_mol(rlig, smiles)
    if mm is None or rm is None:
        return None, fit, "ligand mol build failed"
    if mm.GetNumAtoms() != rm.GetNumAtoms():
        return None, fit, ("atom counts differ, model %d vs crystal %d"
                           % (mm.GetNumAtoms(), rm.GetNumAtoms()))

    conf = mm.GetConformer()
    for i in range(mm.GetNumAtoms()):
        p = conf.GetAtomPosition(i)
        v = R @ np.array([p.x, p.y, p.z]) + t
        conf.SetAtomPosition(i, Chem.rdGeometry.Point3D(*map(float, v)))
    try:
        # CalcRMS is symmetry-corrected and does NOT superpose
        return float(rdMolAlign.CalcRMS(mm, rm)), fit, None
    except Exception as e:                                     # noqa: BLE001
        return None, fit, "CalcRMS failed: %s" % e


def main() -> int:
    bench = {r["entry"] + "_" + r["lig_code"]: r
             for r in csv.DictReader(open(BENCH, encoding="utf-8"))}
    px = {r["name"]: r for r in []}
    del px

    # the six compounds Stage 1 says Protenix wins and of3-ob loses
    wins = ["7IAS_A1CD0", "7IAU_A1CDZ", "7IAW_WQY", "7IAX_A1CDX",
            "7IAZ_A1CDV", "7IB1_A1CDT"]
    pools = {
        "Protenix": pathlib.Path("<WINHOME>/px_prod/pdb15"),
    }
    for cand in (pathlib.Path("<WINHOME>/boltz_bench/armC/ho_paired_out"),
                 pathlib.Path("<WINHOME>/boltz_bench/armC_ho")):
        if cand.is_dir():
            pools["of3-ob"] = cand
            break

    print("independent instrument: sequence-aligned CA superposition "
          "(fit gate %.1f A) + RDKit CalcRMS (symmetry-corrected, no "
          "re-alignment)" % FIT_GATE)
    print("object: the %d compounds Stage 1 scores as Protenix-only wins\n"
          % len(wins))
    print("%-14s %-10s %8s %8s %8s  %s"
          % ("compound", "engine", "best", "median", "fit", "note"))
    print("-" * 70)

    summary = {}
    for name in wins:
        if name not in bench:
            print("  %s not in bench150" % name)
            continue
        ref = ALIGNED / (bench[name]["entry"] + ".pdb")
        smi = bench[name]["smiles"]
        if not ref.exists():
            print("  %s: no reference %s" % (name, ref.name))
            continue
        for eng, root in pools.items():
            pdbs = sorted(root.rglob(name + "*_model.pdb")) \
                or sorted(root.rglob(name + "*.pdb"))
            if not pdbs:
                print("%-14s %-10s %8s %8s %8s  %s"
                      % (name, eng, "-", "-", "-", "no poses under " + root.name))
                continue
            vals, fits, notes = [], [], []
            for p in pdbs:
                v, fit, err = rmsd_one(p, ref, smi)
                if v is not None:
                    vals.append(v)
                if fit is not None:
                    fits.append(fit)
                if err:
                    notes.append(err)
            if not vals:
                print("%-14s %-10s %8s %8s %8s  %s"
                      % (name, eng, "-", "-",
                         ("%.2f" % min(fits)) if fits else "-",
                         (notes[0] if notes else "no values")[:28]))
                continue
            vals.sort()
            summary.setdefault(eng, []).append(vals[0])
            print("%-14s %-10s %8.2f %8.2f %8.2f  %s"
                  % (name, eng, vals[0], vals[len(vals) // 2],
                     min(fits) if fits else float("nan"),
                     "n=%d" % len(vals)))

    print("\nbest-of-N, this instrument:")
    for eng, v in summary.items():
        v = sorted(v)
        under = sum(1 for x in v if x < 1.5)
        print("  %-10s n=%d  median %.2f A  under 1.5 A: %d/%d"
              % (eng, len(v), v[len(v) // 2], under, len(v)))
    if len(summary) < 2:
        print("\n  WARNING only one engine's poses were found, so this is a "
              "sanity check on Protenix, not a comparison.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
