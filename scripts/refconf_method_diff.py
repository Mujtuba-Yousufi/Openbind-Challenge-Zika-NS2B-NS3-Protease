"""Does Protenix's reference conformer differ from the one its own docs specify?

⭐⭐ **The mismatch this tests, read out of the engine.**
`protenix/data/core/ccd.py:230-232` states the convention verbatim:

    "Reference features. Features derived from a residue, nucleotide or
     ligand's reference conformer. Given an input CCD code or SMILES string,
     the conformer is typically generated with RDKit v.2023_03_3 using
     ETKDGv3. On error, we fall back to using the CCD ideal coordinates."

But the inference path, `protenix/data/inference/json_parser.py`, calls

    AllChem.EmbedMolecule(mol)                  # no EmbedParameters at all
    AllChem.EmbedMolecule(mol, useRandomCoords=True)   # fallback on failure

i.e. RDKit's *defaults*, not ETKDGv3, and a **random-coordinates** fallback
rather than CCD ideal coordinates. So a SMILES ligand may be described to the
model by a conformer built differently from the spec.

⛔⛔ **This is NOT the stereo question, which is closed.** Finding 198 proved the
hand is correct in 0/84 mismatches. This asks about the conformer's *geometry*:
the model consumes `ref_pos`, and what it can actually read from it is
rotation-invariant — intramolecular distances and the chirality signs derived
from them. So the geometry is the object, not the global pose.

⭐⭐⭐ **THE CONTROL IS THE WHOLE EXPERIMENT.** `EmbedMolecule` is called with no
`randomSeed`, so it is **non-deterministic**: two bare calls already disagree.
Without a null, any bare-vs-v3 difference would look like a finding when it is
just the same stochastic embedder sampled twice. So this measures

    NULL   bare embed  vs  a second, independent bare embed
    TEST   bare embed  vs  ETKDGv3

and the arm is **closed for free** if TEST is no larger than NULL. Same move as
[[direction-test-passed-by-trivial-ablation]] and the flat-null reading in
[[fnac-must-be-read-against-the-flat-null]].

⚠️ Direction matters here, and it is the opposite of the closed pre-processing
arm. Protonation and tautomer "fixes" were rejected for moving us *away* from
the training distribution ([[match-training-distribution-not-chemistry]]);
ETKDGv3 moves us *toward* the documented one.

Metrics, heavy atoms only (hydrogens are added for embedding then stripped):
  * symmetry-aware best-fit RMSD (`GetBestRMS`) -- conformational difference
  * mean and max |delta| over the intramolecular distance matrix -- what the
    model can actually read, with no alignment needed
  * embed failure rate per method -- a `useRandomCoords` fallback is garbage
    input, so a method that fails less is better regardless of the diff
  * strain above the conformer's own local minimum (MMFF, else UFF)

Usage:
  .venv/Scripts/python.exe scripts/refconf_method_diff.py
"""
from __future__ import annotations

import argparse
import csv
import io
import pathlib
import statistics

import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, rdMolAlign
from rdkit.Chem import rdMolDescriptors as rdMD

RDLogger.DisableLog("rdApp.*")
PROJECT = pathlib.Path(__file__).resolve().parent.parent


def centres(mol) -> dict:
    return dict(Chem.FindMolChiralCenters(
        mol, force=True, includeUnassigned=True, useLegacyImplementation=False))


def embed_bare(smiles: str):
    """Exactly what json_parser.py does, including the fallback."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None, "unparseable"
    mol = Chem.AddHs(mol)
    if AllChem.EmbedMolecule(mol) != 0:
        if AllChem.EmbedMolecule(mol, useRandomCoords=True) != 0:
            return None, "embed_failed"
        return mol, "random_coords_fallback"
    return mol, "ok"


def embed_v3(smiles: str, seed: int):
    """What ccd.py's docstring specifies."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None, "unparseable"
    mol = Chem.AddHs(mol)
    ps = AllChem.ETKDGv3()
    ps.randomSeed = seed
    # ⛔ bound the search: an unbounded embed can spin for over an hour on one
    # compound ([[coordmap-embed-spins-unbounded]]).
    ps.maxIterations = 200
    if AllChem.EmbedMolecule(mol, ps) != 0:
        ps.useRandomCoords = True
        if AllChem.EmbedMolecule(mol, ps) != 0:
            return None, "embed_failed"
        return mol, "random_coords_fallback"
    return mol, "ok"


def heavy(mol):
    m = Chem.RemoveAllHs(Chem.Mol(mol))
    Chem.AssignStereochemistryFrom3D(m)
    return m


def dmat(mol) -> np.ndarray:
    P = mol.GetConformer().GetPositions()
    d = P[:, None, :] - P[None, :, :]
    return np.sqrt((d * d).sum(axis=-1))


def strain(mol):
    """Energy above this conformer's own local minimum, kcal/mol."""
    try:
        m = Chem.Mol(mol)
        if AllChem.MMFFHasAllMoleculeParams(m):
            mp = AllChem.MMFFGetMoleculeProperties(m)
            ff = AllChem.MMFFGetMoleculeForceField(m, mp)
        else:
            ff = AllChem.UFFGetMoleculeForceField(m)
        if ff is None:
            return None
        e0 = ff.CalcEnergy()
        ff.Minimize(maxIts=2000)
        return float(e0 - ff.CalcEnergy())
    except Exception:
        return None


def compare(a, b):
    """(rmsd, mean |dd|, max |dd|) between two conformers of one molecule."""
    ha, hb = heavy(a), heavy(b)
    if ha.GetNumAtoms() != hb.GetNumAtoms():
        return None
    try:
        r = rdMolAlign.GetBestRMS(Chem.Mol(ha), Chem.Mol(hb))
    except Exception:
        r = None
    A, B = dmat(ha), dmat(hb)
    iu = np.triu_indices(A.shape[0], k=1)
    dd = np.abs(A[iu] - B[iu])
    return r, float(dd.mean()), float(dd.max())


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--out", default="data/cofold_prod/refconf_method_diff.csv")
    a = ap.parse_args()

    rows_in = list(csv.DictReader(
        io.open(PROJECT / "data/test_blinded.csv", encoding="utf-8")))
    if a.limit:
        rows_in = rows_in[:a.limit]

    rows = []
    fail = {"bare": 0, "v3": 0}
    fallback = {"bare": 0, "v3": 0}
    for i, r in enumerate(rows_in, 1):
        name, smi = r["Molecule_Name"], r["SMILES"]
        row = {"name": name}
        b1, s1 = embed_bare(smi)
        b2, s2 = embed_bare(smi)          # independent draw -> the NULL
        v3, s3 = embed_v3(smi, seed=0xF00D)
        for tag, st in (("bare", s1), ("bare", s2), ("v3", s3)):
            if st == "embed_failed":
                fail[tag] += 1
            elif st == "random_coords_fallback":
                fallback[tag] += 1
        row.update(status_bare=s1, status_bare2=s2, status_v3=s3)
        if b1 is None or b2 is None or v3 is None:
            rows.append(row)
            continue

        nul = compare(b1, b2)
        tst = compare(b1, v3)
        if nul is None or tst is None:
            rows.append(row)
            continue
        row.update(null_rmsd=round(nul[0], 3) if nul[0] is not None else None,
                   null_dd_mean=round(nul[1], 4), null_dd_max=round(nul[2], 3),
                   test_rmsd=round(tst[0], 3) if tst[0] is not None else None,
                   test_dd_mean=round(tst[1], 4), test_dd_max=round(tst[2], 3))
        sb, sv = strain(b1), strain(v3)
        row.update(strain_bare=None if sb is None else round(sb, 2),
                   strain_v3=None if sv is None else round(sv, 2))
        # chirality control: both must reproduce the SMILES
        want = {k: v for k, v in centres(Chem.MolFromSmiles(smi)).items()
                if v != "?"}
        if want:
            gb, gv = centres(heavy(b1)), centres(heavy(v3))
            row["stereo_bad_bare"] = sum(
                1 for k, v in want.items() if gb.get(k, "?") != v)
            row["stereo_bad_v3"] = sum(
                1 for k, v in want.items() if gv.get(k, "?") != v)
        row["n_rot"] = rdMD.CalcNumRotatableBonds(Chem.MolFromSmiles(smi))
        rows.append(row)
        if i % 100 == 0:
            print("  %d/%d" % (i, len(rows_in)))

    keys = ["name", "n_rot", "status_bare", "status_bare2", "status_v3",
            "null_rmsd", "test_rmsd", "null_dd_mean", "test_dd_mean",
            "null_dd_max", "test_dd_max", "strain_bare", "strain_v3",
            "stereo_bad_bare", "stereo_bad_v3"]
    with io.open(PROJECT / a.out, "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=keys, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)

    ok = [r for r in rows if r.get("test_dd_mean") is not None]
    print()
    print("compounds compared: %d of %d" % (len(ok), len(rows)))
    print("embed failures  bare %d | v3 %d" % (fail["bare"], fail["v3"]))
    print("random-coords fallbacks  bare %d | v3 %d"
          % (fallback["bare"], fallback["v3"]))
    if not ok:
        print("nothing comparable")
        return 1

    def med(k):
        return statistics.median([r[k] for r in ok if r.get(k) is not None])

    print()
    print("                       NULL (bare vs bare)   TEST (bare vs ETKDGv3)")
    print("  median best-fit RMSD      %8.3f A            %8.3f A"
          % (med("null_rmsd"), med("test_rmsd")))
    print("  median mean |d-dist|      %8.4f A            %8.4f A"
          % (med("null_dd_mean"), med("test_dd_mean")))
    print("  median max  |d-dist|      %8.3f A            %8.3f A"
          % (med("null_dd_max"), med("test_dd_max")))
    print()
    # per-compound paired read: is TEST bigger than its own NULL?
    pair = [(r["test_dd_mean"], r["null_dd_mean"]) for r in ok]
    big = sum(1 for t, n in pair if t > n)
    ratio = statistics.median([t / n for t, n in pair if n > 0])
    print("  TEST exceeds its own NULL on %d of %d compounds (%.1f %%)"
          % (big, len(pair), 100 * big / len(pair)))
    print("  median TEST/NULL ratio on mean |d-dist|: %.3f" % ratio)
    print()
    sb = [r["strain_bare"] for r in ok if r.get("strain_bare") is not None]
    sv = [r["strain_v3"] for r in ok if r.get("strain_v3") is not None]
    if sb and sv:
        print("  median strain above local min   bare %.2f | v3 %.2f kcal/mol"
              % (statistics.median(sb), statistics.median(sv)))
    tb = sum(r.get("stereo_bad_bare") or 0 for r in ok)
    tv = sum(r.get("stereo_bad_v3") or 0 for r in ok)
    print("  stereo centres wrong (control)  bare %d | v3 %d" % (tb, tv))
    print()
    print("INTERPRETATION")
    if ratio <= 1.10 and big < 0.60 * len(pair):
        print("  ETKDGv3 differs from the bare embed by no more than the bare")
        print("  embed differs from ITSELF. The documented mismatch is real in")
        print("  the code but carries no geometric content -> CLOSED for free,")
        print("  no GPU. (Check the fallback counts above separately: those are")
        print("  a defect even when the diff is null.)")
    else:
        print("  ETKDGv3 differs SYSTEMATICALLY from the bare embed, beyond")
        print("  resampling noise (ratio %.2f). The model is being described a" % ratio)
        print("  different molecule geometry than the docs specify, and that is")
        print("  testable on GPU via the FILE_ ligand input.")
    print("-> %s" % (PROJECT / a.out))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
