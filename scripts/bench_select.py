"""Define the held-out accuracy benchmark: 150 post-cutoff public holo entries.

Pre-registered in `data/cofold_prod/PREDICTION_templates.md`. This script only
*selects and records*; it builds no inputs and runs nothing.

Eligibility (all three required):
  * `deposit_date >= 2023-06-01` -- Boltz-2 `boltz2_conf.ckpt` structural
    training cutoff, so the entry cannot have been memorised;
  * `site == 0` -- ligand in the active site, the only site the challenge scores;
  * the entry's CIF is on disk, so it can serve as a reference AND as a template
    for the other queries.

The Stage-1 pilot is 40 entries drawn by **stratified sampling on heavy-atom
count** (the set spans 8-51 heavy atoms), so the pilot is not accidentally all
fragments. Seeded, so it is reproducible and cannot be re-drawn after seeing a
result.

Leave-one-out is recorded per query as the set of entries that must NOT be
offered as templates: the query's own entry, plus every entry sharing its
ligand code. Analogues are deliberately KEPT -- the blinded task has analogues
available and the exact compound withheld, and excluding analogues would make
the benchmark harder than the challenge and bias against the templates arm.

Usage:
  python scripts/bench_select.py
"""
from __future__ import annotations

import csv
import collections
import pathlib
import random
import sys

PROJECT = pathlib.Path(__file__).resolve().parent.parent
LIB = PROJECT / "data/library/library.csv"
OUT = PROJECT / "data/cofold_prod"
POOLS = [PROJECT / "data/structures_pool", PROJECT / "data/structures"]

CUTOFF = "2023-06-01"   # Boltz-2 boltz2_conf.ckpt structural training cutoff
N_PILOT = 40
SEED = 20261127         # fixed before any result is seen


def cif_path(entry: str) -> pathlib.Path | None:
    for d in POOLS:
        p = d / f"{entry}.cif"
        if p.exists():
            return p
    return None


def main() -> int:
    lib = list(csv.DictReader(open(LIB, encoding="utf-8")))
    print(f"library rows: {len(lib)}")

    elig, dropped = [], collections.Counter()
    for r in lib:
        if r["deposit_date"] < CUTOFF:
            dropped["before the Boltz-2 cutoff"] += 1
            continue
        if r["site"] != "0":
            dropped["ligand not in the active site"] += 1
            continue
        p = cif_path(r["entry"])
        if p is None:
            dropped["CIF not on disk"] += 1
            continue
        r = dict(r)
        r["cif"] = str(p)
        elig.append(r)

    for k, v in dropped.most_common():
        print(f"  dropped {v:4d}  {k}")
    print(f"eligible: {len(elig)}")

    # one query per (entry, ligand): the library is already one row per pair
    seen = set()
    uniq = []
    for r in elig:
        k = (r["entry"], r["lig_code"])
        if k in seen:
            continue
        seen.add(k)
        uniq.append(r)
    if len(uniq) != len(elig):
        print(f"  collapsed duplicate (entry, ligand) rows: "
              f"{len(elig)} -> {len(uniq)}")

    # leave-one-out exclusion list per query
    by_code = collections.defaultdict(set)
    for r in uniq:
        by_code[r["lig_code"]].add(r["entry"])
    for r in uniq:
        excl = {r["entry"]} | by_code[r["lig_code"]]
        r["loo_exclude"] = " ".join(sorted(excl))

    # stratified pilot draw on heavy-atom count, 4 strata by quartile
    hv = sorted(int(r["n_heavy"]) for r in uniq)
    q = [hv[len(hv) * i // 4] for i in (1, 2, 3)]
    def stratum(r):
        n = int(r["n_heavy"])
        return 0 if n < q[0] else 1 if n < q[1] else 2 if n < q[2] else 3
    strata = collections.defaultdict(list)
    for r in uniq:
        strata[stratum(r)].append(r)

    rng = random.Random(SEED)
    pilot = []
    per = N_PILOT // 4
    for s in sorted(strata):
        pool = sorted(strata[s], key=lambda r: (r["entry"], r["lig_code"]))
        rng.shuffle(pool)
        take = pool[:per]
        pilot.extend(take)
        print(f"  stratum {s} (heavy atoms "
              f"{min(int(r['n_heavy']) for r in strata[s])}-"
              f"{max(int(r['n_heavy']) for r in strata[s])}): "
              f"{len(strata[s])} eligible, {len(take)} drawn")
    pilot_keys = {(r["entry"], r["lig_code"]) for r in pilot}
    if len(pilot) != N_PILOT:
        print(f"ABORT: pilot is {len(pilot)}, expected {N_PILOT}",
              file=sys.stderr)
        return 1

    for r in uniq:
        r["stage"] = "pilot" if (r["entry"], r["lig_code"]) in pilot_keys else "stage2"

    cols = ["entry", "lig_code", "deposit_date", "n_heavy", "nan", "smiles",
            "fit_rmsd_core", "ns2b_contacts", "stage", "loo_exclude", "cif"]
    path = OUT / "bench150.csv"
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore")
        w.writeheader()
        w.writerows(sorted(uniq, key=lambda r: (r["entry"], r["lig_code"])))

    print()
    print(f"benchmark: {len(uniq)} queries, {sum(1 for r in uniq if r['stage']=='pilot')} in the pilot")
    print(f"NaN-flagged (recorded, not excluded): "
          f"{sum(1 for r in uniq if r['nan']=='True')}")
    print(f"queries whose leave-one-out set is larger than themselves: "
          f"{sum(1 for r in uniq if len(r['loo_exclude'].split()) > 1)}")
    print(f"templates available per query (eligible pool minus its own): "
          f"{len(uniq)-1} max")
    print(f"table: {path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
