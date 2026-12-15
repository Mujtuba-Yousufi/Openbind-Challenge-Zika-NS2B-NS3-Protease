"""Measure HOW BADLY the pb18-stuck compounds clash, over all their samples.

Every one of the 32 x 5 = 160 samples fails exactly one PoseBusters check,
`minimum_distance_to_protein`. That check is a ratio test: it fails when the
closest ligand-protein heavy-atom distance drops below 0.75 x the sum of the
two vdW radii. The ratio therefore says how far from passing a pose is, and
that is what decides whether a potentials rerun has any chance -- a pose at
0.74 needs a nudge, one at 0.45 needs a different pose.

Writes data/cofold_prod/stuck32_severity.csv. Read BEFORE the rerun so the
prediction in PREDICTION_potentials.md is grounded in the real gap.
"""
from __future__ import annotations

import csv
import pathlib
import sys
import tempfile

from posebusters import PoseBusters

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from score_submission import ligand_mol, split_complex  # noqa: E402

PROJECT = pathlib.Path(__file__).resolve().parent.parent
PRED = pathlib.Path("<WINHOME>/boltz_prod/out/boltz_results_inputs/predictions")
OUT = PROJECT / "data/cofold_prod"

NUM_COLS = (
    "minimum_distance_to_protein",
    "smallest_distance_protein",
    "most_extreme_distance_protein",
    "most_extreme_sum_radii_protein",
    "most_extreme_relative_distance_protein",
    "shortest_noncovalent_relative_distance",
)


def main() -> int:
    names = OUT.joinpath("stuck32.txt").read_text(encoding="utf-8").split()
    smiles = {
        r["Molecule_Name"]: r["SMILES"]
        for r in csv.DictReader(
            open(PROJECT / "data/test_blinded.csv", encoding="utf-8")
        )
    }
    buster = PoseBusters(config="dock", max_workers=0)
    tmp = pathlib.Path(tempfile.mkdtemp(prefix="pbsev_"))
    rows = []
    for i, name in enumerate(names, 1):
        for k in range(5):
            pdb = PRED / name / f"{name}_model_{k}.pdb"
            prot, lig = split_complex(pdb, tmp)
            mol, err = ligand_mol(lig, smiles[name])
            if err:
                rows.append({"name": name, "sample": k, "error": err})
                continue
            df = buster.bust([mol], None, str(prot), full_report=True)
            r = df.iloc[0].to_dict()
            rec = {"name": name, "sample": k, "error": ""}
            for c in NUM_COLS:
                v = r.get(c)
                rec[c] = "" if v is None else v
            rows.append(rec)
        print(f"  {i}/{len(names)} {name}", flush=True)

    cols = ["name", "sample", "error"] + list(NUM_COLS)
    path = OUT / "stuck32_severity.csv"
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    print(f"wrote {path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
