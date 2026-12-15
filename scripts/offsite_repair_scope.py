"""How many of the off-site pb18 passers could be fixed from the pools? READ-ONLY.

`site_audit_all400.py` found 17 submitted poses that pass PoseBusters and sit
more than 12 A from the catalytic serine -- they clear the only measurable
gate and cannot satisfy BiSyRMSD. This asks whether a replacement already
exists on disk, and writes nothing.

The swap condition is strict, because unlike the clash repair this one is NOT
automatically non-negative: the pose being replaced ALREADY passes pb18. So a
candidate must

  * pass pb18 itself (otherwise we trade a certain gate pass for a maybe), and
  * sit within D_CAT_OK of the catalytic Ser OG.

Only then is the swap non-negative on the measurable gate and strictly better
on plausibility. Candidates are drawn from both runs' pools.

Usage:
  python scripts/offsite_repair_scope.py
"""
from __future__ import annotations

import collections
import csv
import pathlib
import sys

import gemmi
import numpy as np

PROJECT = pathlib.Path(__file__).resolve().parent.parent
RUNS = {
    "template-free": pathlib.Path(
        "<WINHOME>/boltz_prod/out/boltz_results_inputs/predictions"
    ),
    "potentials": pathlib.Path(
        "<WINHOME>/boltz_pot/out/boltz_results_inputs/predictions"
    ),
    # the pocket-conditioned repair run for the 10 off-site queries (PLAN.md
    # 8b); a third source, so provenance checks keep working after the swap
    "pocket": pathlib.Path(
        "<WINHOME>/boltz_pocket/out/boltz_results_inputs/predictions"
    ),
}
POOLS = {
    "template-free": "cofold_pool_posebusters.csv",
    "potentials": "potentials_pool_posebusters.csv",
}
OUT = PROJECT / "data/cofold_prod"

CAT_MOTIF, CAT_OFF = "GTSGSP", 2
D_CAT_OK = 12.0
D_CAT_OFF = 12.0


def d_cat(pdb: pathlib.Path):
    st = gemmi.read_structure(str(pdb))
    st.remove_waters()
    st.remove_hydrogens()
    lig, bres = [], []
    for chain in st[0]:
        for res in chain:
            if res.name == "LIG":
                for a in res:
                    lig.append([a.pos.x, a.pos.y, a.pos.z])
            elif chain.name == "B":
                bres.append(res)
    seq = gemmi.one_letter_code([r.name for r in bres])
    if CAT_MOTIF not in seq or not lig:
        return None
    res = bres[seq.index(CAT_MOTIF) + CAT_OFF]
    if res.name != "SER":
        return None
    og = next((a for a in res if a.name == "OG"), None)
    if og is None:
        return None
    c = np.asarray(lig).mean(0)
    return float(np.linalg.norm(c - np.array([og.pos.x, og.pos.y, og.pos.z])))


def main() -> int:
    audit = {
        r["name"]: r
        for r in csv.DictReader(open(OUT / "site_audit_all400.csv",
                                     encoding="utf-8"))
    }
    offsite = sorted(
        n for n, r in audit.items()
        if int(r["pb18"]) and float(r["d_cat"]) > D_CAT_OFF
    )
    print(f"off-site pb18 passers: {len(offsite)}")

    pools: dict[str, dict[str, list[dict]]] = {}
    for run, fname in POOLS.items():
        by: dict[str, list[dict]] = collections.defaultdict(list)
        for r in csv.DictReader(open(OUT / fname, encoding="utf-8")):
            by[r["name"]].append(r)
        pools[run] = by

    rows = []
    fixable = []
    for name in offsite:
        cands = []
        for run, by in pools.items():
            for r in by.get(name, []):
                if not int(r["pb18"]):
                    continue
                p = RUNS[run] / name / f"{name}_model_{r['sample']}.pdb"
                if not p.exists():
                    continue
                d = d_cat(p)
                if d is None:
                    continue
                cands.append({
                    "run": run,
                    "sample": int(r["sample"]),
                    "confidence": float(r["confidence"]),
                    "pb22": int(r["pb22"]),
                    "d_cat": round(d, 2),
                })
        insite = [c for c in cands if c["d_cat"] <= D_CAT_OK]
        best = (max(insite, key=lambda c: c["confidence"])
                if insite else None)
        if best:
            fixable.append(name)
        rows.append({
            "name": name,
            "shipped_d_cat": audit[name]["d_cat"],
            "shipped_source": audit[name]["source"],
            "n_pb18_candidates": len(cands),
            "n_in_site": len(insite),
            "best_run": best["run"] if best else "",
            "best_sample": best["sample"] if best else "",
            "best_d_cat": best["d_cat"] if best else "",
            "best_conf": best["confidence"] if best else "",
            "best_pb22": best["pb22"] if best else "",
            "min_d_cat_any_pb18": (
                round(min(c["d_cat"] for c in cands), 2) if cands else ""
            ),
        })
        print(f"  {name}: shipped {audit[name]['d_cat']:>6s} A, "
              f"{len(cands)} pb18 candidates, {len(insite)} in-site"
              + (f" -> {best['run']} sample {best['sample']} at "
                 f"{best['d_cat']} A" if best else " -> NONE"))

    path = OUT / "offsite_repair_scope.csv"
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    n_all = len(audit)
    print("")
    print(f"fixable from poses already on disk: {len(fixable)}/{len(offsite)}")
    print(f"  that is {100 * len(fixable) / n_all:.1f} pp of the 400, at zero "
          f"GPU cost, and non-negative on pb18 by construction")
    stuck = [r["name"] for r in rows if not r["best_run"]]
    print(f"  no in-site pb18 pose anywhere: {len(stuck)} {stuck[:8]}")
    if stuck:
        ds = [r["min_d_cat_any_pb18"] for r in rows if not r["best_run"]
              and r["min_d_cat_any_pb18"] != ""]
        if ds:
            print(f"    their closest pb18 pose is still "
                  f"{min(ds)}-{max(ds)} A from the serine")
    print("")
    print(f"table: {path}  (nothing was written to the submission)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
