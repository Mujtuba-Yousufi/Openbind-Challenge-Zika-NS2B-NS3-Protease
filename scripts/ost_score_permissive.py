"""OST scoring that records a chain-mapping mismatch instead of discarding it.

## Why this file exists, and why `ost_score.py` is NOT being patched

`scripts/ost_score.py` is a verbatim copy of the tutorial's
`evaluation/evaluate_predictions.py` and is kept that way deliberately: it is
the oracle, and it must not drift. This file is a second, clearly-labelled
reading of the same OST output.

The tutorial's `score_single_structure` runs two independent scorers and then
raises if they picked different chain mappings:

    inverted = {v: k for k, v in scrmsd_map.items()}
    if scrmsd_map != pli_map and inverted != pli_map:
        raise ValueError(f"Chain mapping mismatch: {scrmsd_map} vs {pli_map}")

The outer `except` turns that into NaN for all three metrics. Checked against
upstream `main` on 2026-11-27: the code is unchanged, so this is not local drift.

**It fires constantly on this target.** `SCRMSDScorer` defines its binding site
around the target ligand and, for a ligand that sits away from the NS2B
cofactor, maps only `{'B': 'B'}`; `LDDTPLIScorer` maps `{'A': 'A', 'B': 'B'}`.
The escape hatch only covers *inverted* mappings (symmetric homo-oligomers), not
a mapping that is a strict **subset** of the other, which is what a
two-chain hetero-complex with a peripheral ligand produces. Both scores were
computed successfully; the wrapper throws them away.

On a 40-structure held-out benchmark this discarded **18 of 40 (45 %)**
structures, every one of them a case where the reference ligand sits 4-10 A from
NS2B. That is the real content of the recorded "NaN distance band" finding: not
a property of the challenge, but of this wrapper.

⚠️ The challenge **backend is known to differ from the tutorial already** — it
reports PoseBusters counts the tutorial's `evaluation/` module never computes —
and the AF3 baseline scored 325/400 = 81.2 % on full 3-chain submissions, which
is impossible if 45 % of structures were being voided. So the backend evidently
does not discard these. This reading is therefore the one to believe for
planning; the strict reading is kept beside it so the difference is always
visible.

Output adds `chain_map_mismatch` (1 when the two scorers disagreed) and
`strict_nan` (1 when the tutorial's code would have returned NaN), so every
table can be read both ways.

Usage (inside the `ost` micromamba env):
  python ost_score_permissive.py --jobs jobs.json --out scores.json
"""
from __future__ import annotations

import argparse
import json
import sys

STRUCTURE_METRICS = ["LDDT-PLI", "BiSyRMSD", "LDDT-LP"]
_NAN = {m: float("nan") for m in STRUCTURE_METRICS}


def _log(*a):
    print(*a, file=sys.stderr)


def score_one(model_path: str, ref_path: str) -> dict:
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

        scrmsd_sc = SCRMSDScorer(model=model, target=ref,
                                 model_ligands=[model_lig],
                                 target_ligands=[ref_lig])
        lddt_pli_sc = LDDTPLIScorer(model=model, target=ref,
                                    model_ligands=[model_lig],
                                    target_ligands=[ref_lig])

        results = []
        for i, j in scrmsd_sc.assignment:
            scrmsd_aux = scrmsd_sc.aux_matrix[i, j]
            pli_aux = lddt_pli_sc.aux_matrix[i, j]
            smap = scrmsd_aux["chain_mapping"]
            pmap = pli_aux["chain_mapping"]
            inverted = {v: k for k, v in smap.items()}
            mismatch = smap != pmap and inverted != pmap
            results.append({
                # cast: OST returns numpy float32, which json refuses
                "LDDT-PLI": float(lddt_pli_sc.score_matrix[i, j]),
                "BiSyRMSD": float(scrmsd_sc.score_matrix[i, j]),
                "LDDT-LP": float(scrmsd_aux["lddt_lp"]),
                "chain_map_mismatch": int(mismatch),
                "scrmsd_map": str(smap),
                "pli_map": str(pmap),
            })
        if not results:
            _log(f"no ligand assignment: {model_path} -> NaN (genuine)")
            return {**_NAN, "chain_map_mismatch": 0, "strict_nan": 1,
                    "reason": "no ligand assignment"}
        results.sort(key=lambda r: (-r["LDDT-PLI"], r["BiSyRMSD"]))
        best = results[0]
        best["strict_nan"] = best["chain_map_mismatch"]
        best["reason"] = ("chain mapping mismatch, scores kept"
                          if best["chain_map_mismatch"] else "")
        return best
    except Exception as e:  # noqa: BLE001
        _log(f"genuine scoring failure for {model_path}: {e!r}")
        return {**_NAN, "chain_map_mismatch": 0, "strict_nan": 1,
                "reason": f"{type(e).__name__}: {e}"}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    jobs = json.load(open(args.jobs, encoding="utf-8"))
    out = []
    for k, job in enumerate(jobs, 1):
        r = score_one(job["model"], job["ref"])
        r["id"] = job["id"]
        out.append(r)
        if k % 10 == 0:
            _log(f"  {k}/{len(jobs)}")
    with open(args.out, "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2)
    mm = sum(r["chain_map_mismatch"] for r in out)
    hard = sum(1 for r in out if r["strict_nan"] and not r["chain_map_mismatch"])
    _log(f"wrote {args.out}: {len(out)} rows, "
         f"{mm} recovered from a chain-mapping mismatch, "
         f"{hard} genuinely unscoreable")
    return 0


if __name__ == "__main__":
    sys.exit(main())
