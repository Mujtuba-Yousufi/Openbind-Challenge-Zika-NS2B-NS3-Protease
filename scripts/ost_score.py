"""Run the challenge's official OpenStructure scoring. Executes inside WSL.

`score_single_structure` below is the challenge's own implementation, copied
verbatim from
  OpenADMET/OpenBind-Challenge-1-Tutorial : evaluation/evaluate_predictions.py
with only the loguru calls swapped for stderr prints (loguru is not in the ost
env). The scoring logic itself is unchanged, deliberately — this file is our
reference oracle and must not drift from theirs.

Usage (inside the `ost` micromamba env):
  python ost_score.py --jobs jobs.json --out scores.json

jobs.json: [{"id": "...", "model": "/path/model.pdb", "ref": "/path/ref.pdb"}, ...]
"""
from __future__ import annotations

import argparse
import json
import sys

STRUCTURE_METRICS = ["LDDT-PLI", "BiSyRMSD", "LDDT-LP"]
_NAN_STRUCTURE_METRICS = {m: float("nan") for m in STRUCTURE_METRICS}


def _log(*a):
    print(*a, file=sys.stderr)


def score_single_structure(model_path: str, ref_path: str) -> dict[str, float]:
    """Score one predicted protein-ligand complex PDB against the reference."""
    try:
        from ost.mol.alg.ligand_scoring import (  # type: ignore[import]
            LDDTPLIScorer,
            SCRMSDScorer,
        )
        from ost.mol.alg.scoring_base import PDBPrep  # type: ignore[import]

        model = PDBPrep(model_path, fault_tolerant=True)
        ref = PDBPrep(ref_path, fault_tolerant=True)

        model_lig = model.Select("rname=LIG")
        ref_lig = ref.Select("rname=LIG")

        _log(f"Scoring {model_path} against reference {ref_path}")

        scrmsd_sc = SCRMSDScorer(
            model=model,
            target=ref,
            model_ligands=[model_lig],
            target_ligands=[ref_lig],
        )
        lddt_pli_sc = LDDTPLIScorer(
            model=model,
            target=ref,
            model_ligands=[model_lig],
            target_ligands=[ref_lig],
        )

        results = []
        for i, j in scrmsd_sc.assignment:
            scrmsd_aux = scrmsd_sc.aux_matrix[i, j]
            pli_aux = lddt_pli_sc.aux_matrix[i, j]
            scrmsd_map = scrmsd_aux["chain_mapping"]
            pli_map = pli_aux["chain_mapping"]
            inverted = {v: k for k, v in scrmsd_map.items()}
            if scrmsd_map != pli_map and inverted != pli_map:
                raise ValueError(
                    f"Chain mapping mismatch: {scrmsd_map} vs {pli_map}"
                )
            results.append(
                {
                    "LDDT-PLI": lddt_pli_sc.score_matrix[i, j],
                    "BiSyRMSD": scrmsd_sc.score_matrix[i, j],
                    "LDDT-LP": scrmsd_aux["lddt_lp"],
                }
            )

        if not results:
            _log(f"No ligand assignment between {model_path} and {ref_path} -> NaN")
            return dict(_NAN_STRUCTURE_METRICS)

        results.sort(key=lambda r: (-r["LDDT-PLI"], r["BiSyRMSD"]))
        return results[0]

    except Exception as e:  # noqa: BLE001 - mirrors the official behaviour
        _log(f"OST scoring failed for {model_path} vs {ref_path}: {e!r}")
        return dict(_NAN_STRUCTURE_METRICS)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    jobs = json.load(open(args.jobs, encoding="utf-8"))
    out = []
    for job in jobs:
        scores = score_single_structure(job["model"], job["ref"])
        out.append({"id": job["id"], **{k: float(v) for k, v in scores.items()}})
        _log(f"  -> {job['id']}: {out[-1]}")

    with open(args.out, "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2)
    print(f"wrote {args.out} ({len(out)} rows)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
