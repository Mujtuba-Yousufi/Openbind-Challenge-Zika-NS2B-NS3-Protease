"""Gate the crystal-gated transplants against the pre-registered criteria.

`data/cofold_prod/PREREG_crystal_gated_transplant.md` fixes the rule before any
pose in this arm was built. The hypothesis filter is the **stratum**, already
assigned by `crystal_transplant.py`:

  A  trigger + series consistency does not worsen by > 0.5 A   -> ship
  B  trigger + NO series partner to check + frac >= 0.8        -> ship
  C  trigger but series consistency worsens by > 0.5 A         -> keep shipped

and admissibility is the same three checks the series arm used:

  1. `pb22 == 1`     the project's own 22-check column logic, NOT PoseBusters'
                     `full_report` ([[posebusters-full-report-verdict-trap]])
  2. `d_cat <= 11.83 A`   a PROVEN zero beyond the bound
  3. stereochemistry unchanged, re-read off disk by `stereo_write_pdb.py`

⛔ **The base archive is `submission_186`,** the scored 71.5 % entry -- NOT the
unscored 39-compound series entry in flight. So this arm SUPERSEDES the series
entry rather than stacking on it, and it re-fixes `146`/`248` by the better
route (the crystal says ~7 A wrong; both land under 0.7 A).

⚠️ Read `cons_delta` in this arm knowing the check is CONTAMINATED where a
compound's evaluators are themselves triggered: they are measured at their
un-transplanted positions, so a whole congeneric family that triggers together
cannot pass. See the `evaluators_triggered` column written here.

Usage:
  .venv/Scripts/python.exe scripts/crystal_gate.py
"""
from __future__ import annotations

import argparse
import collections
import csv
import io
import json
import pathlib
import shutil
import statistics
import subprocess
import sys

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from site_audit_all400 import catalytic_atoms, load  # noqa: E402

PROJECT = pathlib.Path(__file__).resolve().parent.parent
SHIPPED = PROJECT / "data/cofold_prod/submission_186"
PY = sys.executable
DCAT_CUT = 11.83


def d_cat(pdb: pathlib.Path):
    lig, _, bres = load(pdb)
    cat, _err = catalytic_atoms(bres)
    if cat is None or lig.size == 0:
        return None
    og, _resnum = cat["ser"]
    return float(np.linalg.norm(lig.mean(axis=0) - og))


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--recon", default="data/cofold_prod/crystal_transplant.json")
    ap.add_argument("--work", default="data/cofold_prod/crystal_work")
    ap.add_argument("--archive", default="data/cofold_prod/submission_crystal")
    ap.add_argument("--graph", default="data/cofold_prod/series_graph.csv")
    a = ap.parse_args()

    recs = json.loads(io.open(PROJECT / a.recon, encoding="utf-8").read())
    print("transplants built: %d" % len(recs))
    by_stratum = collections.Counter(r.get("stratum") for r in recs)
    for s in ("A", "B", "C", "none"):
        if by_stratum.get(s):
            print("  stratum %-5s %d" % (s, by_stratum[s]))

    # how contaminated is each compound's independent check?
    trig = {r["name"] for r in recs}
    adj = collections.defaultdict(list)
    for e in csv.DictReader(io.open(PROJECT / a.graph, encoding="utf-8")):
        if float(e["frac_a"]) >= 0.5:
            adj[e["a"]].append(e["b"])
        if float(e["frac_b"]) >= 0.5:
            adj[e["b"]].append(e["a"])

    # --- the hypothesis filter, applied before anything is written ---------
    cand = [r for r in recs if r.get("stratum") in ("A", "B")]
    print("stratum A u B (the pre-registered ship set): %d of %d"
          % (len(cand), len(recs)))
    if len(cand) < 10:
        print("STOP: fewer than 10 compounds reach A u B")
        return 1

    work = PROJECT / a.work
    if work.exists():
        shutil.rmtree(work)
    (work / "pdb").mkdir(parents=True)
    cjson = work / "candidates.json"
    io.open(cjson, "w", encoding="utf-8").write(json.dumps(cand, indent=1))

    # --- stereochemistry is enforced by the writer -------------------------
    w = subprocess.run(
        [PY, str(PROJECT / "scripts/stereo_write_pdb.py"),
         "--rebuilt", str(cjson), "--out-dir", str(work / "pdb"),
         "--report", str(work / "write.csv")],
        capture_output=True, text=True)
    written = sorted((work / "pdb").glob("*.pdb"))
    print("written by the validated writer: %d of %d  (exit %d)"
          % (len(written), len(cand), w.returncode))
    if len(written) < len(cand):
        tail = (w.stdout + w.stderr).strip().splitlines()[-8:]
        print("  writer dropped %d; last lines:" % (len(cand) - len(written)))
        for ln in tail:
            print("    " + ln)
    if not written:
        return 1

    # --- pb22 and d_cat ----------------------------------------------------
    g = subprocess.run(
        [PY, str(PROJECT / "scripts/stereo_gate.py"),
         "--dir", str(work / "pdb"), "--out", str(work / "pb.csv")],
        capture_output=True, text=True)
    pb = {}
    gp = work / "pb.csv"
    if gp.is_file():
        for r in csv.DictReader(io.open(gp, encoding="utf-8")):
            pb[r["name"]] = r
    if not pb:
        print("GATE ERROR: %s" % (g.stdout + g.stderr)[-400:])
        return 1

    by_name = {r["name"]: r for r in cand}
    rows, accepted = [], []
    for p in written:
        name = p.stem
        rec = by_name.get(name, {})
        dc = d_cat(p)
        ev = [o for o in dict.fromkeys(adj.get(name, [])) if o != name]
        row = {
            "name": name, "template": rec.get("template", ""),
            "stratum": rec.get("stratum", ""),
            "d_core_before": rec.get("d_core_before"),
            "frac": rec.get("frac"),
            "cons_before": rec.get("cons_before"),
            "cons_after": rec.get("cons_after"),
            "cons_delta": rec.get("cons_delta"),
            "n_eval": len(ev),
            "evaluators_triggered": sum(1 for o in ev if o in trig),
            "moved": rec.get("rmsd"),
            "d_cat": None if dc is None else round(dc, 3),
            "pb18": pb.get(name, {}).get("pb18", ""),
            "pb22": pb.get(name, {}).get("pb22", ""),
        }
        row["accepted"] = int(str(row["pb22"]) == "1"
                              and dc is not None and dc <= DCAT_CUT)
        rows.append(row)
        if row["accepted"]:
            accepted.append(name)

    with io.open(work / "gate.csv", "w", encoding="utf-8", newline="") as fh:
        wr = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        wr.writeheader()
        wr.writerows(rows)

    print()
    print("pb22 passing: %d of %d"
          % (sum(1 for r in rows if str(r["pb22"]) == "1"), len(rows)))
    print("d_cat <= %.2f: %d of %d"
          % (DCAT_CUT, sum(1 for r in rows if r["d_cat"] is not None
                           and r["d_cat"] <= DCAT_CUT), len(rows)))
    print("ACCEPTED: %d" % len(accepted))
    for r in rows:
        print("  %-22s %-14s %s  pb22 %s  d_cat %-7s moved %-7s %s"
              % (r["name"], r["template"], r["stratum"], r["pb22"],
                 r["d_cat"], r["moved"],
                 "ACCEPT" if r["accepted"] else "reject"))
    if accepted:
        mv = sorted(r["moved"] for r in rows
                    if r["accepted"] and r["moved"] is not None)
        print("  displacement from the shipped pose: median %.2f  max %.2f A"
              % (statistics.median(mv), mv[-1]))

    # --- build the candidate archive on the SCORED entry -------------------
    arch = PROJECT / a.archive
    if arch.exists():
        shutil.rmtree(arch)
    arch.mkdir(parents=True)
    src = sorted(SHIPPED.glob("*.pdb"))
    assert len(src) == 400, "expected 400 shipped complexes, got %d" % len(src)
    swapped = 0
    for p in src:
        if p.stem in accepted:
            shutil.copyfile(work / "pdb" / (p.stem + ".pdb"), arch / p.name)
            swapped += 1
        else:
            shutil.copyfile(p, arch / p.name)
    out = sorted(arch.glob("*.pdb"))
    assert len(out) == 400, "archive has %d files, expected 400" % len(out)
    print()
    print("candidate archive: %s" % arch)
    print("  400 complexes, %d swapped, %d byte-identical to submission_186"
          % (swapped, 400 - swapped))

    print()
    print("STOP RULES")
    print("  change set k = %d  (STOP if < 10)" % swapped)
    bad = [r for r in rows if r["accepted"]
           and (r["d_cat"] is None or r["d_cat"] > DCAT_CUT)]
    print("  accepted poses outside d_cat: %d  (STOP if > 0)" % len(bad))
    extremes = [r for r in rows
                if r["accepted"] and r["name"].endswith(("_111", "_020"))]
    print("  the two flagged extremes accepted: %d  (STOP if > 0)"
          % len(extremes))
    verdict = (swapped >= 10 and not bad and not extremes)
    print("  -> %s" % ("PROCEED to a full-archive pb22 check"
                       if verdict else "STOP, do not submit"))
    print("-> %s" % (work / "gate.csv"))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
