"""Swap the off-site gate-passing poses for in-site ones. Recomputes, no trust.

Target: the poses that pass PoseBusters-18 but sit more than D_CAT_OFF from
the catalytic serine (Finding 39) -- they clear the only measurable gate and
cannot satisfy BiSyRMSD < 1.5 A.

This repair is **not** automatically non-negative, unlike the clash repair:
the pose being replaced already passes pb18. So the swap condition is strict
and is re-derived here from the pools rather than read from
`offsite_repair_scope.csv`:

  * the candidate must itself pass pb18 -- otherwise a certain gate pass is
    traded for a maybe;
  * the candidate must sit within D_CAT_OK of the catalytic Ser OG;
  * the pose being replaced must itself be beyond D_CAT_OFF, so no in-site
    pose is ever touched.

Among qualifying candidates, highest `confidence_score` wins, preferring one
that also passes pb22. d_cat is recomputed from the structures.

Audits, every one a hard failure:
  * the pose replaced was off-site and the pose written is in-site
  * the pose written passes pb18
  * exactly the intended files changed on disk; all others byte-identical
  * the submission-wide pb18 count does not fall

Usage:
  python scripts/apply_offsite_swaps.py [--write]
"""
from __future__ import annotations

import argparse
import collections
import csv
import hashlib
import pathlib
import shutil
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from offsite_repair_scope import D_CAT_OFF, D_CAT_OK, POOLS, RUNS, d_cat  # noqa: E402

PROJECT = pathlib.Path(__file__).resolve().parent.parent
OUT = PROJECT / "data/cofold_prod"
SUB = OUT / "submission"
SELECTED = OUT / "selected_poses.csv"
AUDIT = OUT / "site_audit_all400.csv"


def md5(p: pathlib.Path) -> str:
    return hashlib.md5(p.read_bytes()).hexdigest()


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--write", action="store_true")
    args = ap.parse_args()

    sel = list(csv.DictReader(open(SELECTED, encoding="utf-8")))
    by_name = {r["name"]: r for r in sel}
    audit = {
        r["name"]: r
        for r in csv.DictReader(open(AUDIT, encoding="utf-8"))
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

    picks = {}
    for name in offsite:
        cands = []
        for run, by in pools.items():
            for r in by.get(name, []):
                if not int(r["pb18"]):
                    continue
                pdb = RUNS[run] / name / f"{name}_model_{r['sample']}.pdb"
                if not pdb.exists():
                    continue
                d = d_cat(pdb)
                if d is None or d > D_CAT_OK:
                    continue
                cands.append({
                    "run": run,
                    "sample": int(r["sample"]),
                    "confidence": float(r["confidence"]),
                    "pb18": int(r["pb18"]),
                    "pb22": int(r["pb22"]),
                    "d_cat": d,
                })
        if not cands:
            continue
        best22 = [c for c in cands if c["pb22"]]
        pool = best22 if best22 else cands
        picks[name] = max(pool, key=lambda c: c["confidence"])

    print(f"swappable: {len(picks)} of {len(offsite)}")
    for name, c in sorted(picks.items()):
        print(f"  {name}: {float(audit[name]['d_cat']):5.1f} A -> "
              f"{c['d_cat']:5.1f} A   {c['run']} sample {c['sample']}  "
              f"conf {c['confidence']:.4f}  pb22 "
              f"{int(by_name[name]['pb22'])}->{c['pb22']}")

    # pre-write audits
    fail = []
    for name, c in picks.items():
        if float(audit[name]["d_cat"]) <= D_CAT_OFF:
            fail.append(f"{name}: replaced pose is not off-site")
        if c["d_cat"] > D_CAT_OK:
            fail.append(f"{name}: chosen pose is not in-site")
        if not c["pb18"]:
            fail.append(f"{name}: chosen pose does not pass pb18")
        if not int(by_name[name]["pb18"]):
            fail.append(f"{name}: replaced pose was not a pb18 passer")
    if fail:
        print("ABORT:", file=sys.stderr)
        for f in fail:
            print(f"  {f}", file=sys.stderr)
        return 1
    print("pre-write audits pass: every swap replaces an off-site pb18 "
          "passer with an in-site pb18 passer")

    d18 = sum(c["pb18"] for c in picks.values()) - sum(
        int(by_name[n]["pb18"]) for n in picks
    )
    d22 = sum(c["pb22"] for c in picks.values()) - sum(
        int(by_name[n]["pb22"]) for n in picks
    )
    base18 = sum(int(r["pb18"]) for r in sel)
    base22 = sum(int(r["pb22"]) for r in sel)
    n = len(sel)
    print("")
    print(f"pb18 {base18}/{n} -> {base18 + d18}/{n}   "
          f"pb22 {base22}/{n} -> {base22 + d22}/{n}")
    print(f"off-site passers {len(offsite)} -> {len(offsite) - len(picks)}")
    print(f"implied plausible ceiling "
          f"{base18 - len(offsite)}/{n} -> "
          f"{base18 + d18 - (len(offsite) - len(picks))}/{n}")
    if d18 < 0:
        print("ABORT: the swap would lower pb18", file=sys.stderr)
        return 1

    if not args.write:
        print("")
        print("(dry run -- pass --write to overwrite the submission PDBs)")
        return 0

    pre = {p.name: md5(p) for p in sorted(SUB.glob("*.pdb"))}
    for name, c in picks.items():
        src = RUNS[c["run"]] / name / f"{name}_model_{c['sample']}.pdb"
        shutil.copyfile(src, SUB / f"{name}.pdb")
    post = {p.name: md5(p) for p in sorted(SUB.glob("*.pdb"))}
    changed = {k for k in post if pre.get(k) != post[k]}
    expect = {f"{k}.pdb" for k in picks}
    print("")
    print(f"wrote {len(picks)}; files changed {len(changed)}, "
          f"expected {len(expect)}")
    if changed != expect or set(pre) != set(post):
        print(f"ABORT: unexpected change set "
              f"{sorted(changed ^ expect)[:10]}", file=sys.stderr)
        return 1
    print(f"  the other {len(pre) - len(expect)} files are byte-identical")

    for name, c in picks.items():
        by_name[name].update({
            "sample": c["sample"],
            "confidence": c["confidence"],
            "pb18": c["pb18"],
            "pb22": c["pb22"],
            "source": c["run"],
            "why": f"off-site swap: {float(audit[name]['d_cat']):.1f} A -> "
                   f"{c['d_cat']:.1f} A from catalytic Ser, "
                   f"{c['run']} sample {c['sample']}",
        })
    cols = ["name", "sample", "confidence", "pb18", "pb22", "source", "why"]
    with open(SELECTED, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore")
        w.writeheader()
        w.writerows(sel)
    print(f"selection table updated: {SELECTED}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
