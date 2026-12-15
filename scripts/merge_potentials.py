"""Merge rescued potentials poses into the submission. Rule fixed in advance.

The rule, from `data/cofold_prod/PREDICTION_potentials.md`, written before the
potentials run was built:

> For each of the 32: among the 5 potentials samples, if any passes pb18, take
> the highest-confidence pb18 passer, preferring one that also passes pb22
> (identical to RULE A+). If none passes, keep the currently shipped pose. The
> other 368 submission files are byte-untouched, asserted.

Why this cannot lose points: every one of the 32 has NO pb18-passing pose
anywhere in its template-free pool, so its shipped pose scores zero under
either backend PoseBusters configuration. Replacing a certain zero is
non-negative. The 368 compounds that already pass are never considered.

Confidence is compared only WITHIN a compound's own 5 potentials samples.
Cross-run confidence comparison is not meaningful and is not done.

Audits, all hard failures:
  * every compound written must be in stuck32.txt
  * every compound written must have had zero pb18 passers in the prod pool
  * after the write, exactly the rescued set differs from the pre-merge md5s

Usage:
  python scripts/merge_potentials.py [--write]
"""
from __future__ import annotations

import argparse
import collections
import csv
import hashlib
import pathlib
import shutil
import sys

PROJECT = pathlib.Path(__file__).resolve().parent.parent
POT_PRED = pathlib.Path(
    "<WINHOME>/boltz_pot/out/boltz_results_inputs/predictions"
)
OUT = PROJECT / "data/cofold_prod"
SUB = OUT / "submission"
POT_POOL = OUT / "potentials_pool_posebusters.csv"
PROD_POOL = OUT / "cofold_pool_posebusters.csv"
SELECTED = OUT / "selected_poses.csv"


def md5(path: pathlib.Path) -> str:
    return hashlib.md5(path.read_bytes()).hexdigest()


def load(path: pathlib.Path) -> dict[str, list[dict]]:
    by: dict[str, list[dict]] = collections.defaultdict(list)
    for r in csv.DictReader(open(path, encoding="utf-8")):
        r["sample"] = int(r["sample"])
        r["pb18"] = int(r["pb18"])
        r["pb22"] = int(r["pb22"])
        r["confidence"] = float(r["confidence"])
        by[r["name"]].append(r)
    for v in by.values():
        v.sort(key=lambda r: r["sample"])
    return by


def rule(v: list[dict]):
    """RULE A+ restricted to the potentials pool."""
    ok = [r for r in v if r["pb18"]]
    if not ok:
        return None, "no pb18 passer in potentials pool, kept shipped pose"
    best22 = [r for r in ok if r["pb22"]]
    pool = best22 if best22 else ok
    pick = max(pool, key=lambda r: r["confidence"])
    tag = "pb22-preferring" if best22 else "pb18 only"
    return pick, f"rescued ({tag}) from potentials sample {pick['sample']}"


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--write", action="store_true")
    args = ap.parse_args()

    stuck = set(
        OUT.joinpath("stuck32.txt").read_text(encoding="utf-8").split()
    )
    pot = load(POT_POOL)
    prod = load(PROD_POOL)

    # audit 1: the potentials pool must cover exactly the stuck set
    if set(pot) != stuck:
        print(f"ABORT: potentials pool covers {len(pot)} compounds, "
              f"stuck list has {len(stuck)}; "
              f"symmetric difference {sorted(set(pot) ^ stuck)[:10]}",
              file=sys.stderr)
        return 1

    # audit 2: each one must really have been a certain zero before
    not_zero = [k for k in stuck if any(r["pb18"] for r in prod[k])]
    print(f"stuck compounds: {len(stuck)}")
    print(f"  of those, prod pool had a pb18 passer: {len(not_zero)} "
          f"(must be 0)")
    if not_zero:
        print(f"  ABORT, not non-negative: {not_zero[:10]}", file=sys.stderr)
        return 1

    picks = {}
    for k in sorted(stuck):
        pick, why = rule(pot[k])
        picks[k] = (pick, why)

    rescued = [k for k, (p, _) in picks.items() if p is not None]
    r22 = [k for k, (p, _) in picks.items() if p is not None and p["pb22"]]
    print(f"\nrescued (gain a pb18 pass): {len(rescued)} of {len(stuck)}")
    print(f"  of those, also pb22      : {len(r22)}")

    pre = {p.name: md5(p) for p in sorted(SUB.glob("*.pdb"))}
    print(f"\npre-merge submission files: {len(pre)}")

    old18 = sum(
        1 for r in csv.DictReader(open(SELECTED, encoding="utf-8"))
        if int(r["pb18"])
    )
    old22 = sum(
        1 for r in csv.DictReader(open(SELECTED, encoding="utf-8"))
        if int(r["pb22"])
    )
    n_all = len(pre)
    print(f"  shipped before : pb18 {old18}/{n_all} "
          f"({100 * old18 / n_all:.1f}%)   pb22 {old22}/{n_all} "
          f"({100 * old22 / n_all:.1f}%)")
    print(f"  shipped after  : pb18 {old18 + len(rescued)}/{n_all} "
          f"({100 * (old18 + len(rescued)) / n_all:.1f}%)   "
          f"pb22 {old22 + len(r22)}/{n_all} "
          f"({100 * (old22 + len(r22)) / n_all:.1f}%)")

    if not args.write:
        print("\n(dry run -- pass --write to copy the rescued poses in)")
        for k in rescued[:10]:
            print(f"    {k}: {picks[k][1]}")
        return 0

    for k in rescued:
        pick = picks[k][0]
        src = POT_PRED / k / f"{k}_model_{pick['sample']}.pdb"
        shutil.copyfile(src, SUB / f"{k}.pdb")
    print(f"\nwrote {len(rescued)} rescued poses into {SUB}")

    # audit 3: exactly the rescued set changed on disk
    post = {p.name: md5(p) for p in sorted(SUB.glob("*.pdb"))}
    changed = {k for k in post if pre.get(k) != post[k]}
    expect = {f"{k}.pdb" for k in rescued}
    print(f"files changed on disk: {len(changed)}  expected {len(expect)}")
    if changed != expect:
        print(f"  ABORT: unexpected changes "
              f"{sorted(changed ^ expect)[:10]}", file=sys.stderr)
        return 1
    if set(post) != set(pre):
        print("  ABORT: submission file set changed", file=sys.stderr)
        return 1
    print("  exactly the rescued set changed; the other "
          f"{len(pre) - len(expect)} are byte-identical")

    # rewrite the selection table with provenance
    rows = list(csv.DictReader(open(SELECTED, encoding="utf-8")))
    by_name = {r["name"]: r for r in rows}
    for k in rescued:
        pick, why = picks[k]
        by_name[k].update({
            "sample": pick["sample"],
            "confidence": pick["confidence"],
            "pb18": pick["pb18"],
            "pb22": pick["pb22"],
            "why": why,
        })
    for r in rows:
        r["source"] = "potentials" if r["name"] in set(rescued) else (
            r.get("source") or "template-free"
        )
    cols = ["name", "sample", "confidence", "pb18", "pb22", "source", "why"]
    with open(SELECTED, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    print(f"selection table updated with provenance: {SELECTED}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
