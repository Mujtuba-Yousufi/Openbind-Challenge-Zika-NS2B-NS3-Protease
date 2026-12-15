"""PoseBusters every one of the 5 diffusion samples, not just rank 0.

Why this is legitimate and not post-hoc machinery: PLAN.md 6 records the
baselines' own selection rule as "PoseBusters-filter, confidence-rank". Taking
`model_0` implemented only the second half of it. This measures the first half.

Why it cannot cost anything: PoseBusters is a hard gate. A pose that fails it
scores zero whatever its RMSD, so replacing a PB-failing pose with a
PB-passing one from the same pool is non-negative for the three-gate
conjunction. It needs no reference structure, so it is measurable on blinded
compounds.

Emits one row per (compound, sample).

Usage:
  python scripts/pb_pool.py [--limit N]
"""
from __future__ import annotations

import argparse
import collections
import csv
import json
import pathlib
import sys
import tempfile

from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from score_submission import (  # noqa: E402
    IDENTITY_CHECKS,
    PB_EXCLUDE_SUBSTR,
    ligand_mol,
    split_complex,
)

RDLogger.DisableLog("rdApp.*")

PROJECT = pathlib.Path(__file__).resolve().parent.parent
PRED = pathlib.Path(
    "<WINHOME>/boltz_prod/out/boltz_results_inputs/predictions"
)
BLIND = PROJECT / "data/test_blinded.csv"
OUT = PROJECT / "data/cofold_prod"
N_SAMPLES = 5


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--limit", type=int, default=0)
    args = ap.parse_args()

    from posebusters import PoseBusters

    rows = list(csv.DictReader(open(BLIND, encoding="utf-8")))
    smiles = {r["Molecule_Name"]: r["SMILES"] for r in rows}
    names = sorted(smiles)
    if args.limit:
        names = names[: args.limit]

    buster = PoseBusters(config="dock", max_workers=0)
    buster_id = PoseBusters(config="redock", max_workers=0)

    out = []
    fail18 = collections.Counter()
    fail22 = collections.Counter()
    print(f"{len(names)} compounds x {N_SAMPLES} samples")

    with tempfile.TemporaryDirectory() as td:
        tmp = pathlib.Path(td)
        for i, name in enumerate(names, 1):
            smi = smiles[name]
            ref_mol = Chem.AddHs(Chem.MolFromSmiles(smi))
            have_ref = AllChem.EmbedMolecule(ref_mol, randomSeed=0xC0FFEE) == 0
            if have_ref:
                ref_mol = Chem.RemoveAllHs(ref_mol)

            for k in range(N_SAMPLES):
                pdb = PRED / name / f"{name}_model_{k}.pdb"
                cj = PRED / name / f"confidence_{name}_model_{k}.json"
                conf = json.loads(cj.read_text())
                rec = {
                    "name": name,
                    "sample": k,
                    "confidence": round(conf["confidence_score"], 4),
                    "ligand_iptm": round(conf["ligand_iptm"], 4),
                    "pb18": 0,
                    "pb22": 0,
                    "note": "",
                }
                try:
                    prot_p, lig_p = split_complex(pdb, tmp)
                    mol, err = ligand_mol(lig_p, smi)
                    if mol is None:
                        rec["note"] = err or "ligand build failed"
                        out.append(rec)
                        continue
                    row = buster.bust([mol], None, str(prot_p)).iloc[0].to_dict()
                    base = [
                        c for c in row
                        if c not in IDENTITY_CHECKS
                        and PB_EXCLUDE_SUBSTR not in c.lower()
                    ]
                    ok18 = all(bool(row[c]) for c in base)
                    rec["pb18"] = int(ok18)
                    if not ok18:
                        bad = [c for c in base if not bool(row[c])]
                        for c in bad:
                            fail18[c] += 1
                        rec["note"] = "PB18: " + ",".join(bad)
                    if have_ref:
                        idrow = buster_id.bust(
                            [mol], ref_mol, str(prot_p)
                        ).iloc[0].to_dict()
                        present = [c for c in IDENTITY_CHECKS if c in idrow]
                        idbad = [c for c in present if not bool(idrow[c])]
                        rec["pb22"] = int(
                            ok18
                            and len(present) == len(IDENTITY_CHECKS)
                            and not idbad
                        )
                        for c in idbad:
                            fail22[c] += 1
                        if ok18 and idbad:
                            rec["note"] = "PB22: " + ",".join(idbad)
                except Exception as e:  # noqa: BLE001
                    rec["note"] = f"{type(e).__name__}: {e}"
                out.append(rec)
            if i % 50 == 0:
                print(f"  {i}/{len(names)} compounds", flush=True)

    path = OUT / "cofold_pool_posebusters.csv"
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0].keys()))
        w.writeheader()
        w.writerows(out)

    by = collections.defaultdict(list)
    for r in out:
        by[r["name"]].append(r)

    n = len(by)
    rank0_18 = sum(1 for v in by.values() if v[0]["pb18"])
    rank0_22 = sum(1 for v in by.values() if v[0]["pb22"])
    any18 = sum(1 for v in by.values() if any(r["pb18"] for r in v))
    any22 = sum(1 for v in by.values() if any(r["pb22"] for r in v))

    def pick(v, key):
        ok = [r for r in v if r[key]]
        return max(ok, key=lambda r: r["confidence"]) if ok else v[0]

    sel18 = sum(1 for v in by.values() if pick(v, "pb18")["pb18"])
    sel22 = sum(1 for v in by.values() if pick(v, "pb22")["pb22"])

    print(f"\nPer-compound PoseBusters over the {N_SAMPLES}-sample pool, n = {n}")
    print(f"{'rule':44s} {'18-check':>10s} {'22-check':>10s}")
    print(f"{'rank 0 only (what was submitted)':44s} "
          f"{100*rank0_18/n:9.1f}% {100*rank0_22/n:9.1f}%")
    print(f"{'PB-filter then confidence-rank':44s} "
          f"{100*sel18/n:9.1f}% {100*sel22/n:9.1f}%")
    print(f"{'oracle: ANY sample passes (ceiling)':44s} "
          f"{100*any18/n:9.1f}% {100*any22/n:9.1f}%")
    print(f"\ngain from using the pool : "
          f"+{100*(sel18-rank0_18)/n:.1f} pp (18)  "
          f"+{100*(sel22-rank0_22)/n:.1f} pp (22)")
    print(f"headroom left unclaimed  : "
          f"{100*(any18-sel18)/n:.1f} pp (18)  "
          f"{100*(any22-sel22)/n:.1f} pp (22)")

    npass = collections.Counter(
        sum(r["pb18"] for r in v) for v in by.values()
    )
    print("\nhow many of the 5 samples pass the 18-check:")
    for k in sorted(npass):
        print(f"  {k}/5 : {npass[k]:4d} compounds")

    if fail18:
        print("\n18-check failures by check (all 2000 samples):")
        for c, v in fail18.most_common():
            print(f"  {c}: {v}")
    if fail22:
        print("\nidentity-check failures (all 2000 samples):")
        for c, v in fail22.most_common():
            print(f"  {c}: {v}")
    print(f"\nper-sample table: {path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
