"""Every sample of the 10 stuck off-site queries, with d_cat -- pb18 IGNORED.

`offsite_repair_scope.py` asked the same question but required a candidate to
pass pb18, because at that time PoseBusters was believed to gate the challenge.
PLAN.md 7z / 8a established that it does not: BiSyRMSD < 1.5 A is the only gate
that binds, and the interim leaderboard shows PB at 98-100 % for everyone, so
pb18 is reported and does not discriminate. That changes the trade: an off-site
pose is a CERTAIN BiSyRMSD failure, while an in-site pose that fails pb18 on a
soft clash is a live chance. So re-ask without the pb18 filter.

READ-ONLY. Writes one table and touches nothing in the submission.

Usage:
  python scripts/offsite_pool_full.py
"""
from __future__ import annotations

import csv
import json
import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from offsite_repair_scope import d_cat  # noqa: E402

PROJECT = pathlib.Path(__file__).resolve().parent.parent
D = PROJECT / "data/cofold_prod"
RUNS = {
    "template-free": pathlib.Path(
        "<WINHOME>/boltz_prod/out/boltz_results_inputs/predictions"),
    "potentials": pathlib.Path(
        "<WINHOME>/boltz_pot/out/boltz_results_inputs/predictions"),
}
POOLS = {
    "template-free": "cofold_pool_posebusters.csv",
    "potentials": "potentials_pool_posebusters.csv",
}
D_CAT_OFF = 12.0
OUT = D / "offsite_pool_full.csv"


def main() -> int:
    audit = {r["name"]: r for r in
             csv.DictReader(open(D / "site_audit_all400.csv",
                                 encoding="utf-8"))}
    offsite = sorted(n for n, r in audit.items()
                     if float(r["d_cat"]) > D_CAT_OFF)
    print(f"off-site queries in the SHIPPED submission: {len(offsite)}")
    print(f"  {offsite}\n")

    pb = {}
    for run, fname in POOLS.items():
        for r in csv.DictReader(open(D / fname, encoding="utf-8")):
            pb[(run, r["name"], int(r["sample"]))] = r

    rows = []
    for name in offsite:
        print(f"{name}  (shipped {audit[name]['d_cat']} A from "
              f"{audit[name]['source']})")
        for run, root in RUNS.items():
            qd = root / name
            if not qd.is_dir():
                continue
            for pdb in sorted(qd.glob(f"{name}_model_*.pdb")):
                k = int(pdb.stem.split("_model_")[1])
                p = pb.get((run, name, k), {})
                cj = qd / f"confidence_{name}_model_{k}.json"
                conf = (json.loads(cj.read_text()).get("confidence_score")
                        if cj.exists() else None)
                dc = d_cat(pdb)
                rows.append({
                    "name": name, "run": run, "sample": k,
                    "confidence": "" if conf is None else round(conf, 4),
                    "pb18": p.get("pb18", ""), "pb22": p.get("pb22", ""),
                    "d_cat": "" if dc is None else round(dc, 2),
                    "in_site": "" if dc is None else int(dc <= D_CAT_OFF),
                    "note": p.get("note", ""),
                })
                r = rows[-1]
                flag = "IN-SITE" if r["in_site"] == 1 else ""
                print(f"    {run:14} s{k}  conf {r['confidence']!s:>6}  "
                      f"pb18 {r['pb18']:>1}  pb22 {r['pb22']:>1}  "
                      f"d_cat {r['d_cat']!s:>6}  {flag}")
        ins = [r for r in rows if r["name"] == name and r["in_site"] == 1]
        print(f"    -> {len(ins)} in-site sample(s) of "
              f"{sum(1 for r in rows if r['name'] == name)}\n")

    with open(OUT, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    print(f"wrote {OUT}: {len(rows)} sample rows")
    fix = sorted({r["name"] for r in rows if r["in_site"] == 1})
    print(f"\nqueries with ANY in-site sample: {len(fix)}/{len(offsite)}")
    print(f"  {fix}")
    stuck = [n for n in offsite if n not in fix]
    print(f"queries with NO in-site sample anywhere: {len(stuck)}")
    for n in stuck:
        ds = [r["d_cat"] for r in rows if r["name"] == n and r["d_cat"] != ""]
        print(f"  {n}: closest sample is {min(ds)} A from the serine")
    return 0


if __name__ == "__main__":
    sys.exit(main())
