"""Recover the chirality failures by swapping to pb22-passing in-site poses.

## The claim that blocked this for two days was wrong

It was recorded that capturing the chirality gain "means filtering on the
22-check set, which swaps out poses that already pass the 18-check set -- a
loss if the challenge backend gates on 18 checks."

That is false, and the data says so: **pb22 is a strict subset of pb18**, by
construction in `pb_pool.py` (`pb22 = ok18 and ...`) and in every one of the
2160 recorded pool rows (0 rows pass pb22 without pb18). A pb22-passing
replacement therefore passes pb18 as well, so the 18-check count **cannot**
fall. There is no backend configuration under which this swap loses a gate.

The real residual risk is accuracy, not the gate: the replacement is a
different pose of unknown RMSD, and it is lower-confidence than the one it
replaces (rank 0 is the confidence argmax). That risk is now partly priced --
confidence has been shown blind even to a ligand 22 A from the active site --
and it is bounded here by requiring the replacement to be in-site.

## The rule

For each compound whose shipped pose passes pb18 but FAILS pb22:

  * candidates: any pose in either pool that passes pb22 and sits within
    D_CAT_OK of the catalytic Ser OG;
  * take the highest-confidence candidate;
  * STRICT variant additionally requires the candidate to be no more than
    MARGIN further from the serine than the shipped pose, so a central pose is
    never traded for a peripheral one.

Both are reported. Chirality is validated independently in
`chirality_validate.py` (83/84 agreement with PoseBusters; the ETKDG reference
was separately confirmed to carry correct stereochemistry in 81/81), so this
optimises a real defect and not an artefact.

Usage:
  python scripts/chirality_swap.py [--write] [--strict]
"""
from __future__ import annotations

import argparse
import collections
import csv
import hashlib
import pathlib
import shutil
import statistics
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from offsite_repair_scope import D_CAT_OK, POOLS, RUNS, d_cat  # noqa: E402

PROJECT = pathlib.Path(__file__).resolve().parent.parent
OUT = PROJECT / "data/cofold_prod"
SUB = OUT / "submission"
SELECTED = OUT / "selected_poses.csv"
AUDIT = OUT / "site_audit_all400.csv"

MARGIN = 2.0  # A, strict variant: how much further from the serine is allowed


def md5(p: pathlib.Path) -> str:
    return hashlib.md5(p.read_bytes()).hexdigest()


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--write", action="store_true")
    ap.add_argument("--strict", action="store_true",
                    help="also require d_cat <= shipped d_cat + MARGIN")
    args = ap.parse_args()

    sel = list(csv.DictReader(open(SELECTED, encoding="utf-8")))
    by_name = {r["name"]: r for r in sel}
    audit = {
        r["name"]: r for r in csv.DictReader(open(AUDIT, encoding="utf-8"))
    }

    # guard: the audit table must describe the submission as it stands now
    stale = [
        n for n in by_name
        if int(audit[n]["pb18"]) != int(by_name[n]["pb18"])
        or int(audit[n]["pb22"]) != int(by_name[n]["pb22"])
    ]
    if stale:
        print(f"ABORT: site_audit_all400.csv is stale for {len(stale)} "
              f"compounds, e.g. {stale[:5]}; re-run site_audit_all400.py",
              file=sys.stderr)
        return 1

    targets = sorted(
        r["name"] for r in sel
        if int(r["pb18"]) and not int(r["pb22"])
    )
    print(f"shipped poses passing pb18 but failing pb22: {len(targets)}")

    pools: dict[str, dict[str, list[dict]]] = {}
    for run, fname in POOLS.items():
        by: dict[str, list[dict]] = collections.defaultdict(list)
        for r in csv.DictReader(open(OUT / fname, encoding="utf-8")):
            by[r["name"]].append(r)
        pools[run] = by

    # sanity, re-derived here: pb22 must never occur without pb18
    viol = [
        (run, r["name"], r["sample"])
        for run, by in pools.items() for v in by.values() for r in v
        if int(r["pb22"]) and not int(r["pb18"])
    ]
    if viol:
        print(f"ABORT: pb22 is not a subset of pb18 ({len(viol)} rows), so "
              f"this swap is not gate-safe: {viol[:5]}", file=sys.stderr)
        return 1
    print("verified: pb22 is a strict subset of pb18 in all pool rows, so a "
          "pb22-passing replacement cannot lower the 18-check count")

    picks_any, picks_strict = {}, {}
    for name in targets:
        shipped_d = float(audit[name]["d_cat"])
        cands = []
        for run, by in pools.items():
            for r in by.get(name, []):
                if not int(r["pb22"]):
                    continue
                pdb = RUNS[run] / name / f"{name}_model_{r['sample']}.pdb"
                if not pdb.exists():
                    continue
                d = d_cat(pdb)
                if d is None or d > D_CAT_OK:
                    continue
                cands.append({
                    "run": run, "sample": int(r["sample"]),
                    "confidence": float(r["confidence"]),
                    "pb18": int(r["pb18"]), "pb22": int(r["pb22"]),
                    "d_cat": d, "shipped_d": shipped_d,
                })
        if not cands:
            continue
        picks_any[name] = max(cands, key=lambda c: c["confidence"])
        tight = [c for c in cands if c["d_cat"] <= shipped_d + MARGIN]
        if tight:
            picks_strict[name] = max(tight, key=lambda c: c["confidence"])

    base18 = sum(int(r["pb18"]) for r in sel)
    base22 = sum(int(r["pb22"]) for r in sel)
    n = len(sel)
    offsite = sum(
        1 for r in sel
        if int(r["pb18"]) and float(audit[r["name"]]["d_cat"]) > D_CAT_OK
    )
    print("")
    print(f"{'variant':26s} {'swaps':>6s} {'pb18':>12s} {'pb22':>12s} "
          f"{'median d_cat move':>18s}")
    for lab, picks in (("permissive (in-site)", picks_any),
                       (f"strict (+{MARGIN:.0f} A cap)", picks_strict)):
        moves = [c["d_cat"] - c["shipped_d"] for c in picks.values()]
        mv = statistics.median(moves) if moves else 0.0
        print(f"{lab:26s} {len(picks):6d} {base18:5d}/{n} "
              f"{base22 + len(picks):5d}/{n} {mv:+17.2f} A")

    picks = picks_strict if args.strict else picks_any
    label = "strict" if args.strict else "permissive"
    print("")
    print(f"selected variant: {label}, {len(picks)} swaps")
    moves = sorted(
        (c["d_cat"] - c["shipped_d"], k) for k, c in picks.items()
    )
    if moves:
        print(f"  d_cat change: best {moves[0][0]:+.2f} A ({moves[0][1]}), "
              f"worst {moves[-1][0]:+.2f} A ({moves[-1][1]})")
        worse = [m for m in moves if m[0] > MARGIN]
        print(f"  swaps moving more than {MARGIN:.0f} A further out: "
              f"{len(worse)}")

    # hard audits before writing
    fail = []
    for k, c in picks.items():
        if not c["pb22"]:
            fail.append(f"{k}: candidate does not pass pb22")
        if not c["pb18"]:
            fail.append(f"{k}: candidate does not pass pb18")
        if int(by_name[k]["pb22"]):
            fail.append(f"{k}: shipped pose already passes pb22")
        if not int(by_name[k]["pb18"]):
            fail.append(f"{k}: shipped pose does not pass pb18")
        if c["d_cat"] > D_CAT_OK:
            fail.append(f"{k}: candidate is off-site")
    if fail:
        print("ABORT:", file=sys.stderr)
        for f in fail[:20]:
            print(f"  {f}", file=sys.stderr)
        return 1
    print("  audits pass: every swap replaces a pb18-passing, pb22-failing, "
          "in-site pose with a pb22-passing in-site pose")

    if not args.write:
        print("")
        print("(dry run -- pass --write to overwrite the submission PDBs)")
        return 0

    pre = {p.name: md5(p) for p in sorted(SUB.glob("*.pdb"))}
    for k, c in picks.items():
        src = RUNS[c["run"]] / k / f"{k}_model_{c['sample']}.pdb"
        shutil.copyfile(src, SUB / f"{k}.pdb")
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

    for k, c in picks.items():
        by_name[k].update({
            "sample": c["sample"],
            "confidence": c["confidence"],
            "pb18": c["pb18"],
            "pb22": c["pb22"],
            "source": c["run"],
            "why": f"chirality swap ({label}): pb22 0->1, d_cat "
                   f"{c['shipped_d']:.1f}->{c['d_cat']:.1f} A, "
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
