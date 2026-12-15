"""Per-sample tetrahedral chirality over the 5-sample pool.

Tests the decision rule in `data/cofold_prod/PREDICTION_chirality.md`: is
Boltz-2's stereocentre error per-sample noise (so pool selection fixes it) or a
systematic property of the compound (so it cannot)?

Restricted to the compounds that have a stereocentre at all -- 84 of 400. The
denominator matters: 42/400 would read as 10.5 % and hide that it is 50 % of
the cases where chirality is even defined.

Uses PoseBusters' own `tetrahedral_chirality` column, not a hand-rolled CIP
comparison, so the measurement is the gate rather than a proxy for it.

Usage:
  python scripts/chirality_pool.py
"""
from __future__ import annotations

import collections
import csv
import pathlib
import sys
import tempfile

from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from score_submission import ligand_mol, split_complex  # noqa: E402

RDLogger.DisableLog("rdApp.*")

PROJECT = pathlib.Path(__file__).resolve().parent.parent
PRED = pathlib.Path(
    "<WINHOME>/boltz_prod/out/boltz_results_inputs/predictions"
)
BLIND = PROJECT / "data/test_blinded.csv"
OUT = PROJECT / "data/cofold_prod"
N_SAMPLES = 5


def main() -> int:
    from posebusters import PoseBusters

    smiles = {
        r["Molecule_Name"]: r["SMILES"]
        for r in csv.DictReader(open(BLIND, encoding="utf-8"))
    }
    stereo = {}
    for n, s in smiles.items():
        c = Chem.FindMolChiralCenters(
            Chem.MolFromSmiles(s),
            includeUnassigned=True,
            useLegacyImplementation=False,
        )
        if c:
            stereo[n] = len(c)
    print(f"{len(stereo)} of {len(smiles)} compounds have >= 1 stereocentre")

    buster = PoseBusters(config="redock", max_workers=0)
    rows = []
    tmp = pathlib.Path(tempfile.mkdtemp(prefix="chir_"))

    for i, (name, ncent) in enumerate(sorted(stereo.items()), 1):
        smi = smiles[name]
        ref = Chem.AddHs(Chem.MolFromSmiles(smi))
        if AllChem.EmbedMolecule(ref, randomSeed=0xC0FFEE) != 0:
            print(f"  {name}: embedding failed, skipped")
            continue
        ref = Chem.RemoveAllHs(ref)
        for k in range(N_SAMPLES):
            pdb = PRED / name / f"{name}_model_{k}.pdb"
            rec = {"name": name, "n_centres": ncent, "sample": k, "chirality_ok": ""}
            try:
                prot_p, lig_p = split_complex(pdb, tmp)
                mol, err = ligand_mol(lig_p, smi)
                if mol is None:
                    rec["chirality_ok"] = f"err:{err}"
                else:
                    d = buster.bust([mol], ref, str(prot_p)).iloc[0].to_dict()
                    rec["chirality_ok"] = int(bool(d["tetrahedral_chirality"]))
            except Exception as e:  # noqa: BLE001
                rec["chirality_ok"] = f"err:{type(e).__name__}"
            rows.append(rec)
        if i % 20 == 0:
            print(f"  {i}/{len(stereo)}", flush=True)

    path = OUT / "chirality_pool.csv"
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    by = collections.defaultdict(list)
    for r in rows:
        by[r["name"]].append(r)

    def ok(r):
        return r["chirality_ok"] == 1

    n = len(by)
    rank0 = sum(1 for v in by.values() if ok(v[0]))
    anyok = sum(1 for v in by.values() if any(ok(r) for r in v))
    none_ok = n - anyok
    dist = collections.Counter(sum(1 for r in v if ok(r)) for v in by.values())

    print(f"\nn = {n} stereocentre-bearing compounds, {N_SAMPLES} samples each")
    print(f"rank 0 correct chirality      : {rank0}/{n} = {100*rank0/n:.1f} %")
    print(f">= 1 of 5 correct             : {anyok}/{n} = {100*anyok/n:.1f} %")
    print(f"NO sample correct  (n_none)   : {none_ok}/{n}")
    print("\nhow many of the 5 samples have correct chirality:")
    for k in sorted(dist):
        print(f"  {k}/5 : {dist[k]:3d} compounds")

    print("\n--- decision rule from PREDICTION_chirality.md ---")
    print("  n_none <= 10  -> H-noise (pool selection recovers it)")
    print("  n_none >= 30  -> H-systematic (sampling cannot fix it)")
    print("  11-29         -> mixed, report as mixed")
    if none_ok <= 10:
        verdict = "H-NOISE"
    elif none_ok >= 30:
        verdict = "H-SYSTEMATIC"
    else:
        verdict = "MIXED"
    print(f"\n  n_none = {none_ok}  ->  {verdict}")
    print(f"\nH-noise predicted n_none ~ 2-3 (0.5^5 of one-centre compounds);")
    print(f"H-systematic predicted n_none ~ 42.")
    print(f"\nper-sample table: {path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
