"""Build Protenix input JSON for the ZIKV NS2B-NS3 construct plus one ligand.

Pre-registered in data/cofold_prod/PREREG_second_engine.md.

⭐ The construct and the MSAs are imported from `of3_build_inputs`, not retyped:
the two engines must differ ONLY in the engine. Reusing the same a3m files that
the of3-ob production run consumed is what makes a later comparison a comparison
([[comparison-needs-one-instrument]]).

⛔ Protenix's schema is NOT OpenFold3's. Top level is a JSON *list* of jobs,
each `{"name": ..., "sequences": [{"proteinChain": {...}}, ..., {"ligand": {...}}]}`,
and precomputed alignments arrive as `pairedMsaPath` / `unpairedMsaPath` holding
absolute paths to a3m files (read directly in
`protenix/data/msa/msa_featurizer.py::make_msa_feature`).

Usage:
  python scripts/px_build_inputs.py --heldout        # the 15, stage 1
  python scripts/px_build_inputs.py --one 7IAQ_A1CD2 # 1-query smoke test
  python scripts/px_build_inputs.py --blinded        # the 400, stage 2
"""
from __future__ import annotations

import argparse
import csv
import json
import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from of3_build_inputs import (  # noqa: E402
    BENCH, BLINDED, CHAIN_A, CHAIN_B, OB_CUTOFF,
)

PROJECT = pathlib.Path(__file__).resolve().parent.parent
OUT = PROJECT / "data/px"
# the a3m pair the of3-ob production run actually consumed, on the WSL side
MSA_ROOT = "<WSLHOME>/of3_work/msa"


def _job(name: str, smiles: str) -> dict:
    def prot(cid: str, seq: str) -> dict:
        return {"proteinChain": {
            "sequence": seq,
            "count": 1,
            "unpairedMsaPath": f"{MSA_ROOT}/{cid}/colabfold_main.a3m",
            "pairedMsaPath": f"{MSA_ROOT}/{cid}/colabfold_paired.a3m",
        }}

    return {
        "name": name,
        "sequences": [
            prot("A", CHAIN_A),
            prot("B", CHAIN_B),
            {"ligand": {"ligand": smiles, "count": 1}},
        ],
    }


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--one", default=None, help="single-query smoke input")
    ap.add_argument("--heldout", action="store_true",
                    help="only bench150 entries deposited after of3-ob's "
                         "cutoff, i.e. held out from BOTH engines")
    ap.add_argument("--blinded", action="store_true",
                    help="the 400 challenge compounds")
    ap.add_argument("--chunk-size", type=int, default=100)
    a = ap.parse_args()

    if len(CHAIN_A) != 46 or len(CHAIN_B) != 168:
        raise SystemExit(f"ABORT: construct is {len(CHAIN_A)}+{len(CHAIN_B)}, "
                         f"not the official 46+168")
    OUT.mkdir(parents=True, exist_ok=True)

    if a.blinded:
        rows = list(csv.DictReader(open(BLINDED, encoding="utf-8")))
        if len(rows) != 400:
            raise SystemExit(f"ABORT: {BLINDED} has {len(rows)} rows, not 400")
        jobs = {r["Molecule_Name"]: _job(r["Molecule_Name"], r["SMILES"])
                for r in rows}
        tag = "blinded"
    else:
        rows = list(csv.DictReader(open(BENCH, encoding="utf-8")))
        if a.heldout:
            rows = [r for r in rows if r["deposit_date"] > OB_CUTOFF]
            tag = "heldout"
        else:
            tag = "bench"
        jobs = {f"{r['entry']}_{r['lig_code']}":
                _job(f"{r['entry']}_{r['lig_code']}", r["smiles"])
                for r in rows}

    if a.one:
        if a.one not in jobs:
            raise SystemExit(f"ABORT: {a.one} not among {len(jobs)} queries")
        jobs = {a.one: jobs[a.one]}
        tag = f"one_{a.one}"

    names = sorted(jobs)
    size = a.chunk_size or len(names)
    written = []
    for ci in range(0, len(names), size):
        part = [jobs[n] for n in names[ci:ci + size]]
        suffix = f"{ci // size:02d}" if len(names) > size else ""
        p = OUT / f"px_{tag}{suffix}.json"
        p.write_text(json.dumps(part, indent=1), encoding="utf-8")
        # ⛔ round-trip, because a SMILES that fails to survive serialisation is
        # the failure mode that silently dropped a query before
        back = json.loads(p.read_text(encoding="utf-8"))
        if len(back) != len(part):
            raise SystemExit(f"ABORT: {p} round-tripped {len(back)} of "
                             f"{len(part)} jobs")
        for orig, rt in zip(part, back):
            o_s = orig["sequences"][2]["ligand"]["ligand"]
            r_s = rt["sequences"][2]["ligand"]["ligand"]
            if o_s != r_s:
                raise SystemExit(f"ABORT: SMILES changed on round-trip for "
                                 f"{orig['name']}: {o_s!r} -> {r_s!r}")
        written.append((p, len(part)))

    for p, n in written:
        print(f"wrote {p}  ({n} jobs)")
    print(f"total {sum(n for _, n in written)} jobs, "
          f"construct {len(CHAIN_A)}+{len(CHAIN_B)}, "
          f"MSA root {MSA_ROOT}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
