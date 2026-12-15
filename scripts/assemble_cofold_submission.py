"""Assemble and validate the 400-complex cofold submission.

Selection rule, fixed before looking at anything (PLAN.md 7k): take
`<name>_model_0.pdb`, which is Boltz's own confidence rank 0. No extra
machinery. The script also CHECKS that model_0 really is the argmax of
`confidence_score` over the 5 samples, because "Boltz's own ranking" is only an
honest description of the submission if that holds.

What is measurable on blinded data, with no reference structure:

* **the upload validator** -- LIG connectivity must match the SMILES via
  AssignBondOrdersFromTemplate, the same call the official validator makes.
  A failure here is a rejected upload, not a low score.
* **submission shape** -- chains A/B/C, exactly one LIG residue, no waters.
* **the NS2B distance** for the NaN-band screen (PLAN.md 7d Finding 5): the
  band is driven by the REFERENCE ligand's distance to NS2B, so our own pose
  cannot fix it. This is recorded as a diagnostic, not a filter.

PoseBusters is run separately (`pb_cofold.py`): it is the one scored gate of
the three that needs no reference.

Usage:
  python scripts/assemble_cofold_submission.py
"""
from __future__ import annotations

import csv
import json
import pathlib
import shutil
import sys
import tempfile

import gemmi
import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from score_submission import ligand_mol, split_complex  # noqa: E402

PROJECT = pathlib.Path(__file__).resolve().parent.parent
PRED = pathlib.Path(
    "<WINHOME>/boltz_prod/out/boltz_results_inputs/predictions"
)
OUTDIR = PROJECT / "data/cofold_prod"
SUB = OUTDIR / "submission"
BLIND = PROJECT / "data/test_blinded.csv"

N_SAMPLES = 5


def min_dist_and_contacts(pdb: pathlib.Path):
    """(min heavy-atom LIG-to-NS2B distance, LIG atoms within 4.5 A of NS2B)."""
    st = gemmi.read_structure(str(pdb))
    st.remove_waters()
    st.remove_hydrogens()
    lig, ns2b = [], []
    for chain in st[0]:
        for res in chain:
            for atom in res:
                p = [atom.pos.x, atom.pos.y, atom.pos.z]
                if res.name == "LIG":
                    lig.append(p)
                elif chain.name == "A":
                    ns2b.append(p)
    if not lig or not ns2b:
        return None, None, len(lig)
    L = np.asarray(lig)
    N = np.asarray(ns2b)
    d = np.linalg.norm(L[:, None, :] - N[None, :, :], axis=-1)
    return float(d.min()), int((d.min(axis=1) < 4.5).sum()), len(lig)


def main() -> int:
    # Guard: this script writes model_0 for every compound. Once
    # `rebuild_submission_pbfilter.py` has replaced 97 of those with
    # PoseBusters-passing samples, re-running this would silently REVERT the
    # submission from 92.0 % pb18 back to 67.8 % with no error. Refuse unless
    # the rebuild's selection table is gone or --force is passed.
    sel = OUTDIR / "selected_poses.csv"
    if sel.exists() and "--force" not in sys.argv:
        print(
            f"REFUSING: {sel.name} exists, so the submission has already been\n"
            "rebuilt with PoseBusters-filtered pose selection. Writing model_0\n"
            "over it would revert pb18 from 92.0 % to 67.8 % silently.\n"
            "Pass --force if you really mean to rebuild the rank-0 baseline.",
            file=sys.stderr,
        )
        return 2

    SUB.mkdir(parents=True, exist_ok=True)
    rows = list(csv.DictReader(open(BLIND, encoding="utf-8")))
    smiles = {r["Molecule_Name"]: r["SMILES"] for r in rows}

    out = []
    problems = []
    rank0_not_argmax = []
    tmp = pathlib.Path(tempfile.mkdtemp(prefix="cofoldval_"))

    for i, name in enumerate(sorted(smiles), 1):
        d = PRED / name
        models = [d / f"{name}_model_{k}.pdb" for k in range(N_SAMPLES)]
        missing = [p.name for p in models if not p.exists()]
        if missing:
            problems.append((name, f"missing models: {missing}"))
            continue

        conf = []
        for k in range(N_SAMPLES):
            j = json.loads(
                (d / f"confidence_{name}_model_{k}.json").read_text()
            )
            conf.append(j)
        scores = [c["confidence_score"] for c in conf]
        if int(np.argmax(scores)) != 0:
            rank0_not_argmax.append(
                (name, 0, round(scores[0], 4),
                 int(np.argmax(scores)), round(max(scores), 4))
            )

        src = models[0]
        dst = SUB / f"{name}.pdb"
        shutil.copyfile(src, dst)

        # --- submission shape ---
        st = gemmi.read_structure(str(dst))
        st.remove_waters()
        chains = sorted(c.name for c in st[0])
        n_lig = sum(
            1 for c in st[0] for r in c if r.name == "LIG"
        )
        n_models = len(st)
        shape_ok = (chains == ["A", "B", "C"] and n_lig == 1 and n_models == 1)
        if not shape_ok:
            problems.append(
                (name, f"shape: chains={chains} n_LIG={n_lig} models={n_models}")
            )

        # --- upload validator: LIG connectivity vs SMILES ---
        _, lig_pdb = split_complex(dst, tmp)
        mol, err = ligand_mol(lig_pdb, smiles[name])
        if err:
            problems.append((name, f"validator: {err}"))

        dmin, ncon, nheavy = min_dist_and_contacts(dst)

        out.append({
            "name": name,
            "confidence": round(scores[0], 4),
            "conf_max_of_5": round(max(scores), 4),
            "ligand_iptm": round(conf[0]["ligand_iptm"], 4),
            "complex_plddt": round(conf[0]["complex_plddt"], 4),
            "n_heavy": nheavy,
            "validator_ok": int(err is None),
            "d_ns2b": None if dmin is None else round(dmin, 3),
            "n_ns2b_contacts_4.5A": ncon,
        })
        if i % 100 == 0:
            print(f"  {i}/400")

    shutil.rmtree(tmp, ignore_errors=True)

    csv_path = OUTDIR / "cofold_prod_per_compound.csv"
    with open(csv_path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0].keys()))
        w.writeheader()
        w.writerows(out)

    n = len(out)
    print(f"\nsubmission files   : {len(list(SUB.glob('*.pdb')))}")
    print(f"compounds assembled: {n}")
    print(f"per-compound table : {csv_path}")

    vok = sum(r["validator_ok"] for r in out)
    print(f"\nupload validator   : {vok}/{n} LIG connectivity matches SMILES")

    conf = np.array([r["confidence"] for r in out])
    lipt = np.array([r["ligand_iptm"] for r in out])
    print(f"confidence_score   : median {np.median(conf):.3f}  "
          f"min {conf.min():.3f}  max {conf.max():.3f}")
    print(f"ligand_iptm        : median {np.median(lipt):.3f}  "
          f"min {lipt.min():.3f}  max {lipt.max():.3f}")

    dd = np.array([r["d_ns2b"] for r in out if r["d_ns2b"] is not None])
    band = ((dd >= 4.0) & (dd <= 10.0)).sum()
    print(f"\nNS2B distance (our poses, DIAGNOSTIC only):")
    print(f"  median {np.median(dd):.2f} A   < 4 A: {(dd < 4.0).sum()}   "
          f"4-10 A: {band}   > 10 A: {(dd > 10.0).sum()}")

    print(f"\nmodel_0 is argmax confidence: {n - len(rank0_not_argmax)}/{n}")
    if rank0_not_argmax:
        print("  exceptions (name, rank0, score, argmax, score):")
        for row in rank0_not_argmax[:10]:
            print(f"    {row}")

    if problems:
        print(f"\nPROBLEMS ({len(problems)}):")
        for name, why in problems[:20]:
            print(f"  {name}: {why}")
        return 1
    print("\nno shape or validator problems")
    return 0


if __name__ == "__main__":
    sys.exit(main())
