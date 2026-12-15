"""Pool-wide crystal-core agreement: which condemned compounds have a gated sample ANYWHERE in
the existing pools that sits where the crystal analogue's core sits? (zero GPU, zero slots;
PREREG_px_b2_group_swap.md sections 7.5 / 7.7 and 8)

Groups A and B/C act on ONE pose per donor (the production selection) or on new constrained
poses. Every compound also has a whole POOL on disk -- 10 `of3` samples (numbered 1..10) and
10 `px` samples (numbered 0..9) -- of which production kept one. For a compound whose shipped
pose reads `d_core >= 2 A` this reads every GATED sample (d_cat <= 11.83 A and pb22, from the
production tables) with `crystal_core_check.py` itself, on the same template as the shipped
reading.

This module is also imported by `build_pool_agreement.py`, so the measurement is ONE piece of
code. Three checks run on every measurement and abort on failure:
  * RECONCILIATION: gated samples found == poses read. (The first version of this scan looped
    `range(10)` over of3 samples numbered 1..10, silently dropped sample 10, and printed 730
    found vs 692 read without reconciling them -- a printed number is not a computed number.)
  * SELF-CHECK: the production-selected sample of each compound is IN the pool, so its pool
    reading must equal the production archive's reading exactly (run the baseline against
    itself; the production archives are byte copies of the raw selected files, verified).
  * SAME TEMPLATE: a pool reading must be against the template of the shipped reading.

⛔ This is a COUNT, not a result. Choosing a sample BY the instrument is selection by the
instrument, and the agreement of a picked sample carries less evidence than the agreement of
the production pick (F240: agreement is weak evidence).

Usage:
  .venv/Scripts/python.exe scripts/pool_agreement_scan.py
"""
from __future__ import annotations

import csv
import io
import pathlib
import shutil
import subprocess
import sys

PROJECT = pathlib.Path(__file__).resolve().parent.parent
CP = PROJECT / "data/cofold_prod"
PY = PROJECT / ".venv/Scripts/python.exe"
COVERAGE = "data/template_coverage_protease.csv"
SHIPPED_LO, FRAC, AGREE, DCAT_CUT = 2.0, 0.6, 1.5, 11.83
# engine -> (d_cat table, pb table, production-selected table, production archive)
ENGINES = {
    "px": ("px_dcat.csv", "px_pb.csv", "px_selected.csv", "submission_px"),
    "of3": ("of3_400_dcat.csv", "of3_400_pb.csv", "of3_400_selected.csv", "submission_of3"),
}


def rd(path):
    return list(csv.DictReader(io.open(path, encoding="utf-8")))


def read_ship(base_name: str) -> dict:
    return {r["name"]: r for r in rd(CP / ("crystal_core_%s_site0.csv" % base_name))}


def candidates(ship: dict, exclude=()) -> list:
    """Compounds whose shipped pose reads d_core >= SHIPPED_LO at frac >= FRAC."""
    return sorted(n for n, r in ship.items()
                  if r["status"] == "ok" and float(r["frac_measured"]) >= FRAC
                  and float(r["d_core"]) >= SHIPPED_LO and n not in set(exclude))


def gated_pool(cand: list) -> dict:
    """{(engine, name): {sample: (pdb Path, ranking)}} for the GATED samples of the candidates.
    Sample indices are whatever the tables hold (of3 1..10, px 0..9) -- never assumed."""
    want = set(cand)
    pools = {}
    for eng, (dc, pb, _sel, _arch) in ENGINES.items():
        pbt = {(r["name"], r["sample"]): r for r in rd(CP / pb)}
        for r in rd(CP / dc):
            if r["name"] not in want or r["d_cat"] == "":
                continue
            p = pbt.get((r["name"], r["sample"]))
            if float(r["d_cat"]) <= DCAT_CUT and p is not None and p["pb22"] == "1":
                pools.setdefault((eng, r["name"]), {})[int(r["sample"])] = (
                    pathlib.Path(r["pdb"]), float(r["ranking"] or "nan"))
    gone = [(k, s, v[0]) for k, d in pools.items() for s, v in d.items() if not v[0].is_file()]
    if gone:
        raise SystemExit("ABORT: %d pool files are gone, e.g. %s" % (len(gone), gone[:2]))
    return pools


def measure(pools: dict, ship: dict) -> list:
    """One reading per gated pool pose, via crystal_core_check.py. Returns row dicts."""
    rows = []
    for eng in ENGINES:
        ks = sorted({k for (e, _n), d in pools.items() if e == eng for k in d})
        for k in ks:
            tag = "_pool_%s_%d" % (eng, k)
            d = CP / tag
            out = CP / ("crystal_core_%s_site0.csv" % tag)
            if d.exists():
                shutil.rmtree(d, ignore_errors=True)
            d.mkdir(parents=True)
            try:
                copied = []
                for (e, name), smp in sorted(pools.items()):
                    if e == eng and k in smp:
                        shutil.copyfile(smp[k][0], d / (name + ".pdb"))
                        copied.append(name)
                r = subprocess.run([str(PY), str(PROJECT / "scripts/crystal_core_check.py"),
                                    "--sub", tag, "--coverage", COVERAGE, "--out", str(out)],
                                   capture_output=True, text=True)
                if r.returncode or not out.is_file():
                    raise SystemExit("ABORT: crystal_core_check failed on %s: %s"
                                     % (tag, (r.stdout + r.stderr)[-300:]))
                # the checker reports ALL 400 coverage names; the ones with no file read
                # `missing_input`. Every pose I copied must have a row that found its file,
                # and no row may be `ok` for a file I did not copy.
                got = {x["name"]: x for x in rd(out)}
                have = set(copied)
                absent = sorted(have - set(got))
                lost = sorted(n for n in have if n in got and got[n]["status"] == "missing_input")
                stray = sorted(n for n, x in got.items() if n not in have and x["status"] == "ok")
                if absent or lost or stray:
                    raise SystemExit("ABORT: %s: %d poses copied; no row for %s, file not found "
                                     "for %s, ok-reading without a file for %s"
                                     % (tag, len(copied), absent[:3], lost[:3], stray[:3]))
                for name in copied:
                    x = got[name]
                    ok = x["status"] == "ok"
                    rows.append({"name": name, "engine": eng, "sample": k,
                                 "status": x["status"],
                                 "d_core": float(x["d_core"]) if ok else None,
                                 "frac": float(x["frac_measured"]) if ok else None,
                                 "template": x["template"],
                                 "ranking": pools[(eng, name)][k][1],
                                 "pdb": str(pools[(eng, name)][k][0])})
            finally:
                shutil.rmtree(d, ignore_errors=True)
                if out.is_file():
                    out.unlink()
    n_found = sum(len(v) for v in pools.values())
    if len(rows) != n_found:
        raise SystemExit("ABORT: %d gated pool samples found but %d readings made"
                         % (n_found, len(rows)))
    # same template as the shipped reading, wherever both are measured
    bad = [r for r in rows if r["status"] == "ok" and ship[r["name"]]["status"] == "ok"
           and r["template"] != ship[r["name"]]["template"]]
    if bad:
        raise SystemExit("ABORT: %d pool readings used a different template than the shipped "
                         "one, e.g. %s" % (len(bad), bad[0]["name"]))
    return rows


def selfcheck(rows: list) -> int:
    """Production-selected samples re-read from the pool must equal the production tables."""
    n = 0
    for eng, (_dc, _pb, sel, arch) in ENGINES.items():
        prod = {r["name"]: r for r in rd(CP / ("crystal_core_%s_site0.csv" % arch))}
        picked = {r["name"]: r for r in rd(CP / sel)}
        for r in rows:
            if r["engine"] != eng:
                continue
            pk = picked[r["name"]]
            if pk["tier"] != "gated" or int(pk["sample"]) != r["sample"]:
                continue
            p = prod[r["name"]]
            same = (p["status"] == r["status"]
                    and (r["status"] != "ok"
                         or (float(p["d_core"]) == r["d_core"]
                             and float(p["frac_measured"]) == r["frac"]
                             and p["template"] == r["template"])))
            if not same:
                raise SystemExit("ABORT: self-check failed for %s %s sample %d: pool %s vs "
                                 "production %s" % (eng, r["name"], r["sample"],
                                                    (r["status"], r["d_core"], r["frac"]),
                                                    (p["status"], p["d_core"], p["frac_measured"])))
            n += 1
    if n == 0:
        raise SystemExit("ABORT: the self-check compared nothing")
    return n


def agreeing(rows: list) -> list:
    return [r for r in rows if r["status"] == "ok" and r["frac"] >= FRAC and r["d_core"] < AGREE]


def best_of(a: list):
    """The agreeing sample with the lowest d_core; ties by ranking, then engine, then sample."""
    return min(a, key=lambda r: (r["d_core"], -r["ranking"], r["engine"], r["sample"])) \
        if a else None


def main() -> int:
    ship = read_ship("submission_arb3")
    cand = candidates(ship)
    print("candidates (arb3 d_core >= %.1f at frac >= %.1f): %d" % (SHIPPED_LO, FRAC, len(cand)))
    pools = gated_pool(cand)
    n_found = sum(len(v) for v in pools.values())
    print("gated pool samples found: %d across %d (engine, compound) pools; sample indices %s"
          % (n_found, len(pools),
             {e: sorted({k for (ee, _n), d in pools.items() if ee == e for k in d})
              for e in ENGINES}))
    rows = measure(pools, ship)
    print("readings made: %d == found (reconciled)" % len(rows))
    stat = {}
    for r in rows:
        stat[r["status"]] = stat.get(r["status"], 0) + 1
    print("statuses: %s" % stat)
    print("SELF-CHECK: %d production-selected samples re-read from the pool equal the "
          "production readings exactly" % selfcheck(rows))

    with io.open(CP / "pool_agreement_all.csv", "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["name", "engine", "sample", "status", "d_core", "frac", "template",
                    "ranking", "pdb"])
        for r in sorted(rows, key=lambda r: (r["name"], r["engine"], r["sample"])):
            w.writerow([r["name"], r["engine"], r["sample"], r["status"],
                        "" if r["d_core"] is None else "%.3f" % r["d_core"],
                        "" if r["frac"] is None else "%.3f" % r["frac"],
                        r["template"], "%.6f" % r["ranking"], r["pdb"]])
    ag = agreeing(rows)
    by = {}
    for r in ag:
        by.setdefault(r["name"], []).append(r)
    print("\nreadings: %d gated pool poses; agreeing (frac >= %.1f, d_core < %.1f): %d"
          % (len(rows), FRAC, AGREE, len(ag)))
    print("candidates with >= 1 agreeing gated pool sample: %d of %d" % (len(by), len(cand)))
    with io.open(CP / "pool_agreement_scan.csv", "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["name", "ship_d_core", "tier", "n_pool_gated", "n_agree", "engines",
                    "best_d_core", "best_engine", "best_sample"])
        for n in cand:
            ds = float(ship[n]["d_core"])
            allp = [r for r in rows if r["name"] == n]
            a = by.get(n, [])
            best = best_of(a)
            w.writerow([n, ship[n]["d_core"], "T1" if ds >= 3.0 else "T2", len(allp), len(a),
                        "+".join(sorted({r["engine"] for r in a})),
                        "%.3f" % best["d_core"] if best else "",
                        best["engine"] if best else "", best["sample"] if best else ""])
    print("%-22s %6s %4s %6s %6s  %s" % ("compound", "shipd", "tier", "gated", "agree",
                                         "best agreeing sample"))
    for n in cand:
        a = by.get(n, [])
        allp = [r for r in rows if r["name"] == n]
        ds = float(ship[n]["d_core"])
        best = best_of(a)
        print("%-22s %6.2f %4s %6d %6d  %s" % (
            n, ds, "T1" if ds >= 3.0 else "T2", len(allp), len(a),
            "%s s%d d_core %.2f" % (best["engine"], best["sample"], best["d_core"])
            if best else "-"))
    t1 = sum(1 for n in by if float(ship[n]["d_core"]) >= 3.0)
    print("\nwith an agreeing gated sample: T1 %d, T2 %d" % (t1, len(by) - t1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
