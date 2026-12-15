"""Step 4: does Protenix's own reference conformer carry the WRONG handedness?

⭐⭐⭐ The mechanism this tests, found by reading the engine (step 3):

  * `protenix/data/inference/json_parser.py` builds a SMILES ligand with
        mol = Chem.MolFromSmiles(smiles)
        mol = Chem.AddHs(mol)
        AllChem.EmbedMolecule(mol)            # bare: NO ETKDG parameters
        ...                                   # fallback: useRandomCoords=True
  * `protenix/data/core/geometry_featurizer.py` then says, verbatim:
        "Extract chiral-center dihedral signs from the REFERENCE CONFORMER.
         For each tetrahedral chiral center, we take combinations of 3
         neighbors and compute the dihedral angle sign w.r.t. the center atom."
    with `assert mol.GetNumConformers() > 0, "mol does not have ref pos"`.

So the engine does **not** read chirality from the SMILES. It reads it from the
one conformer RDKit embedded. If that conformer has a centre inverted, the model
is *told* the wrong hand and will faithfully reproduce it — which is exactly the
signature we measured: a **fixed, deterministic** wrong handedness per compound
that sampling cannot fix ([[openbind-stereochemistry-is-deterministic]]).

This script reproduces Protenix's embedding call EXACTLY and asks: how often does
the resulting 3D geometry disagree with the stereochemistry in the SMILES?

⛔ A disagreement here is a defect in OUR INPUT, not in the model, and it is
fixable for zero GPU by supplying a stereo-verified conformer through the
`FILE_` input the engine already accepts.

⛔ Read stereo off the 3D coordinates with `AssignStereochemistryFrom3D`, and
compare CIP codes from `FindMolChiralCenters(useLegacyImplementation=False)` --
the legacy implementation labels 1 centre in 3 ([[rdkit-legacy-cipcode-misses-centres]]).
⛔ And strip hydrogens with `RemoveAllHs`, never `RemoveHs`, which keeps
stereo-bearing H ([[removehs-keeps-stereo-hydrogens]]).

Usage:
  .venv/Scripts/python.exe scripts/refconf_stereo_probe.py
  .venv/Scripts/python.exe scripts/refconf_stereo_probe.py --repeats 3
"""
from __future__ import annotations

import argparse
import collections
import csv
import io
import pathlib

from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem

RDLogger.DisableLog("rdApp.*")
PROJECT = pathlib.Path(__file__).resolve().parent.parent


def centres(mol) -> dict:
    """CIP code per atom index, modern implementation only."""
    return dict(Chem.FindMolChiralCenters(
        mol, force=True, includeUnassigned=True,
        useLegacyImplementation=False))


def protenix_embed(smiles: str, seed: int = -1):
    """Reproduce json_parser.py's ligand embedding call exactly."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None, "unparseable"
    mol = Chem.AddHs(mol)
    ps = AllChem.ETKDGv3()          # only used for the seeded variant below
    if seed >= 0:
        ps.randomSeed = seed
        ret = AllChem.EmbedMolecule(mol, ps)
    else:
        ret = AllChem.EmbedMolecule(mol)        # <- what Protenix actually does
    if ret != 0:
        ret = AllChem.EmbedMolecule(mol, useRandomCoords=True)
        if ret != 0:
            return None, "embed_failed"
    return mol, "ok"


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--repeats", type=int, default=1,
                    help="repeat the bare embedding to see if it is stable")
    a = ap.parse_args()

    smiles = {r["Molecule_Name"]: r["SMILES"] for r in csv.DictReader(
        io.open(PROJECT / "data/test_blinded.csv", encoding="utf-8"))}

    tally = collections.Counter()
    rows, bad = [], []
    for name, smi in sorted(smiles.items()):
        ref = Chem.MolFromSmiles(smi)
        want = {i: c for i, c in centres(ref).items() if c != "?"}
        if not want:
            tally["no_stereocentre"] += 1
            continue
        tally["has_stereocentre"] += 1

        per_rep = []
        for rep in range(a.repeats):
            mol, status = protenix_embed(smi)
            if mol is None:
                tally["embed_" + status] += 1
                per_rep.append(None)
                continue
            # read the stereochemistry back out of the 3D coordinates
            flat = Chem.RemoveAllHs(mol)
            Chem.AssignStereochemistryFrom3D(flat)
            got = centres(flat)
            mism = sum(1 for i, c in want.items()
                       if got.get(i, "?") != c)
            per_rep.append(mism)

        ok = [x for x in per_rep if x is not None]
        if not ok:
            continue
        worst = max(ok)
        unstable = len(set(ok)) > 1
        if worst:
            tally["WRONG_HAND_IN_REF_CONF"] += 1
            bad.append((name, worst, len(want), per_rep))
        if unstable:
            tally["unstable_across_repeats"] += 1
        rows.append(dict(name=name, n_centres=len(want),
                         n_mismatched=worst, per_repeat=str(per_rep),
                         smiles=smi))

    out = PROJECT / "data/cofold_prod/refconf_stereo_probe.csv"
    if rows:
        with io.open(out, "w", encoding="utf-8", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)

    n = tally["has_stereocentre"]
    print("compounds with >=1 DEFINED stereocentre: %d" % n)
    print("embedding reproduced Protenix's exact call "
          "(MolFromSmiles -> AddHs -> EmbedMolecule, no ETKDG params)")
    print("repeats per compound: %d" % a.repeats)
    print()
    print("  reference conformer disagrees with the SMILES : %d of %d (%.1f %%)"
          % (tally["WRONG_HAND_IN_REF_CONF"], n,
             100 * tally["WRONG_HAND_IN_REF_CONF"] / max(n, 1)))
    print("  unstable across repeats                       : %d"
          % tally["unstable_across_repeats"])
    for k in sorted(tally):
        if k.startswith("embed_") and k != "embed_ok":
            print("  %-46s: %d" % (k, tally[k]))
    print()
    if bad:
        print("compounds whose reference conformer carries a wrong centre:")
        for name, w, tot, per in bad[:25]:
            print("   %-22s %d of %d centres wrong   per-repeat %s"
                  % (name, w, tot, per))
    print()
    print("INTERPRETATION")
    if tally["WRONG_HAND_IN_REF_CONF"] == 0:
        print("  The embedding honours the SMILES. So the reference conformer")
        print("  is NOT the source of the handedness error -- H1's stereo")
        print("  mechanism is REFUTED and only pose/variance effects remain.")
    else:
        print("  The reference conformer is wrong for %d compounds, and"
              % tally["WRONG_HAND_IN_REF_CONF"])
        print("  Protenix derives chirality FROM that conformer, so the model")
        print("  is told the wrong hand before diffusion starts. Fixable for")
        print("  zero GPU via the FILE_ ligand input.")
    print("-> %s" % out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
