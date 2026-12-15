"""Step 2 of the pre-processing arm: is the SMILES we are given the bound form?

`data/cofold_prod/PLAN_preprocessing_arm.md` §5 step 2. Pure CPU. Answers one
question per compound: **does the given SMILES differ from the form the ligand
most likely adopts in the pocket at pH 7?** If almost none differ, hypothesis H2
(tautomer / protonation) is dead and no GPU is spent on it.

Two independent reads, because they fail differently:

  TAUTOMER   RDKit's `TautomerEnumerator` canonical form vs the given SMILES.
             ⛔ The canonical tautomer is a SCORING convention, not a
             prediction of the bound state -- a difference here means "an
             alternative exists and RDKit prefers it", never "ours is wrong".
  IONISATION Substructure counts for groups whose charge state at pH 7 is not
             in doubt: a neutral carboxylic acid is >99 % deprotonated at pH 7
             (pKa ~4-5), an aliphatic amine >99 % protonated (pKa ~9-10).
             ⛔ This is a rule count, NOT a pKa calculation. We have no pKa
             predictor installed and must not pretend otherwise.

⭐ Why ionisation could matter more than the conformer: changing a protonation
state changes formal charges, bond orders and the heavy-atom count the engine
sees, so it alters the featurisation far more than swapping a conformer does.
⚠️ But the challenge scores HEAVY ATOMS only and the reference output is heavy
atoms, so a hydrogen-only change is invisible to the metric -- it can only act
by changing how the engine places the heavy atoms.

Usage:
  .venv/Scripts/python.exe scripts/input_form_scan.py
"""
from __future__ import annotations

import collections
import csv
import io
import pathlib

from rdkit import Chem, RDLogger
from rdkit.Chem import rdMolDescriptors
from rdkit.Chem.MolStandardize import rdMolStandardize

RDLogger.DisableLog("rdApp.*")
PROJECT = pathlib.Path(__file__).resolve().parent.parent

# Groups whose pH-7 state is not in doubt. SMARTS are deliberately narrow.
PATTERNS = {
    # neutral COOH -> COO- at pH 7
    "carboxylic_acid_neutral": "[CX3](=O)[OX2H1]",
    # aliphatic amine (exclude amide/aniline/guanidine N) -> protonated
    "aliphatic_amine_neutral": "[NX3;H2,H1,H0;!$(N[#6]=[O,N,S]);"
                               "!$(N[a]);!$(N=*);!$(N#*);!$([N+])]",
    # already-ionised groups, for contrast
    "carboxylate_anion": "[CX3](=O)[OX1-]",
    "ammonium_cation": "[NX4+]",
    # tetrazole / acyl sulfonamide: acidic, often drawn neutral
    "tetrazole_neutral": "c1nnn[nH]1",
    "sulfonamide_NH": "[SX4](=O)(=O)[NX3H1,NX3H2]",
}


def main() -> int:
    smiles = {r["Molecule_Name"]: r["SMILES"] for r in csv.DictReader(
        io.open(PROJECT / "data/test_blinded.csv", encoding="utf-8"))}
    patt = {k: Chem.MolFromSmarts(v) for k, v in PATTERNS.items()}
    for k, v in patt.items():
        assert v is not None, "bad SMARTS for %s" % k

    enum = rdMolStandardize.TautomerEnumerator()
    tally = collections.Counter()
    charges = collections.Counter()
    rows = []
    taut_diff, ion_diff = [], []

    for name, smi in sorted(smiles.items()):
        m = Chem.MolFromSmiles(smi)
        if m is None:
            tally["unparseable"] += 1
            continue
        can = Chem.MolToSmiles(m)
        fc = Chem.GetFormalCharge(m)
        charges[fc] += 1

        # --- tautomer -----------------------------------------------------
        try:
            t = enum.Canonicalize(m)
            tsmi = Chem.MolToSmiles(t)
            n_taut = len(enum.Enumerate(m))
        except Exception:  # noqa: BLE001
            tsmi, n_taut = can, 1
        differs = (tsmi != can)
        if differs:
            tally["tautomer_differs"] += 1
            taut_diff.append((name, can, tsmi, n_taut))
        if n_taut > 1:
            tally["has_multiple_tautomers"] += 1

        # --- ionisation ---------------------------------------------------
        hits = {k: len(m.GetSubstructMatches(p)) for k, p in patt.items()}
        would_change = (hits["carboxylic_acid_neutral"]
                        + hits["aliphatic_amine_neutral"]
                        + hits["tetrazole_neutral"])
        for k, v in hits.items():
            if v:
                tally["grp_" + k] += 1
        if would_change:
            tally["ionisation_differs"] += 1
            ion_diff.append((name, hits["carboxylic_acid_neutral"],
                             hits["aliphatic_amine_neutral"],
                             hits["tetrazole_neutral"], fc))

        rows.append(dict(name=name, smiles=smi, formal_charge=fc,
                         n_tautomers=n_taut, tautomer_differs=int(differs),
                         canonical_tautomer=tsmi,
                         heavy_atoms=m.GetNumHeavyAtoms(),
                         rotatable=rdMolDescriptors.CalcNumRotatableBonds(m),
                         **hits))

    out = PROJECT / "data/cofold_prod/input_form_scan.csv"
    with io.open(out, "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    n = len(rows)
    print("compounds scanned: %d" % n)
    print()
    print("TAUTOMER (RDKit canonical vs given)")
    print("  more than one tautomer exists : %d (%.1f %%)"
          % (tally["has_multiple_tautomers"],
             100 * tally["has_multiple_tautomers"] / n))
    print("  RDKit prefers a DIFFERENT one : %d (%.1f %%)"
          % (tally["tautomer_differs"],
             100 * tally["tautomer_differs"] / n))
    for name, a, b, k in taut_diff[:8]:
        print("     %-22s (%d tautomers)" % (name, k))
        print("        given     %s" % a)
        print("        canonical %s" % b)
    print()
    print("IONISATION at pH 7 (rule count, NOT a pKa calculation)")
    print("  compounds drawn in a form that would change : %d (%.1f %%)"
          % (tally["ionisation_differs"],
             100 * tally["ionisation_differs"] / n))
    for k in sorted(PATTERNS):
        print("    %-26s present in %3d compounds" % (k, tally["grp_" + k]))
    print()
    print("  formal charge as given: %s"
          % dict(sorted(charges.items())))
    print()
    print("verdict inputs -> H2 is worth testing only if either count is a "
          "material fraction of 400")
    print("-> %s" % out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
