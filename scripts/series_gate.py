"""Gate the series reconstructions against the four pre-registered criteria.

`data/cofold_prod/PREREG_series_reconstruction.md` fixes all four before any
consistency number existed:

  1. `pb22 == 1`     the project's own 22-check column logic, NOT PoseBusters'
                     `full_report`, which reports 30 columns and has inverted a
                     clean result before
  2. `d_cat <= 11.83 A`   a PROVEN zero beyond the bound, triad by MOTIF
  3. `cons_after < cons_before - 0.10 A`   a MARGIN, so noise in a median over
                     few evaluators cannot buy an acceptance
  4. stereochemistry unchanged, re-read off disk -- enforced by
                     `stereo_write_pdb.py`, which drops any compound whose CIP
                     codes do not match the reference SMILES

⭐ Criterion 3 is applied FIRST, before anything is written, because it is the
only one of the four that is about the hypothesis; the rest are admissibility.
Writing then gating the whole set at once is cheap because every compound has a
distinct name, so one directory and one PoseBusters pass serve all of them.

Anything failing any criterion keeps its shipped pose, so the candidate archive
differs from the live one ONLY where a reconstruction passed everything and
local `pb22` cannot fall below 400/400.

Usage:
  .venv/Scripts/python.exe scripts/series_gate.py \
      --recon data/cofold_prod/series_recon.json \
      --work data/cofold_prod/series_work \
      --archive data/cofold_prod/submission_series
"""
from __future__ import annotations

import argparse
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
MARGIN = 0.10


def d_cat(pdb: pathlib.Path):
    lig, _, bres = load(pdb)
    cat, _err = catalytic_atoms(bres)
    if cat is None or lig.size == 0:
        return None
    og, _resnum = cat["ser"]
    return float(np.linalg.norm(lig.mean(axis=0) - og))


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--recon", default="data/cofold_prod/series_recon.json")
    ap.add_argument("--work", default="data/cofold_prod/series_work")
    ap.add_argument("--archive", default="data/cofold_prod/submission_series")
    ap.add_argument("--margin", type=float, default=MARGIN)
    a = ap.parse_args()

    recs = json.loads(io.open(PROJECT / a.recon, encoding="utf-8").read())
    print("reconstructions built: %d" % len(recs))

    # --- criterion 3, the hypothesis, applied before anything is written ----
    cand = [r for r in recs
            if r.get("cons_after") is not None
            and r.get("cons_before") is not None
            and r["cons_after"] < r["cons_before"] - a.margin]
    print("criterion 3 (consistency improves by > %.2f A): %d of %d"
          % (a.margin, len(cand), len(recs)))
    if not cand:
        print("nothing to gate -- the hypothesis failed outright")
        return 1

    work = PROJECT / a.work
    if work.exists():
        shutil.rmtree(work)
    (work / "pdb").mkdir(parents=True)
    cjson = work / "candidates.json"
    io.open(cjson, "w", encoding="utf-8").write(json.dumps(cand, indent=1))

    # --- criterion 4 is enforced by the writer -----------------------------
    w = subprocess.run(
        [PY, str(PROJECT / "scripts/stereo_write_pdb.py"),
         "--rebuilt", str(cjson), "--out-dir", str(work / "pdb"),
         "--report", str(work / "write.csv")],
        capture_output=True, text=True)
    written = sorted((work / "pdb").glob("*.pdb"))
    print("written by the validated writer: %d of %d  (exit %d)"
          % (len(written), len(cand), w.returncode))
    if len(written) < len(cand):
        tail = (w.stdout + w.stderr).strip().splitlines()[-6:]
        print("  writer dropped %d; last lines:" % (len(cand) - len(written)))
        for ln in tail:
            print("    " + ln)
    if not written:
        return 1

    # --- criteria 1 and 2 --------------------------------------------------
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
        row = {
            "name": name, "donor": rec.get("donor", ""),
            "cons_before": rec.get("cons_before"),
            "cons_after": rec.get("cons_after"),
            "cons_delta": rec.get("cons_delta"),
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
    print("pb22 passing: %d of %d" % (sum(1 for r in rows
                                          if str(r["pb22"]) == "1"), len(rows)))
    print("d_cat <= %.2f: %d of %d" % (DCAT_CUT,
                                       sum(1 for r in rows
                                           if r["d_cat"] is not None
                                           and r["d_cat"] <= DCAT_CUT),
                                       len(rows)))
    print("ACCEPTED (all four criteria): %d" % len(accepted))
    if accepted:
        mv = sorted(r["moved"] for r in rows
                    if r["accepted"] and r["moved"] is not None)
        dl = sorted(r["cons_delta"] for r in rows
                    if r["accepted"] and r["cons_delta"] is not None)
        print("  displacement from the shipped pose: median %.2f  max %.2f A"
              % (statistics.median(mv), mv[-1]))
        print("  consistency delta: median %+.3f  best %+.3f A"
              % (statistics.median(dl), dl[0]))

    # --- build the candidate archive: shipped everywhere else --------------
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
    print("  400 complexes, %d swapped, %d byte-identical to the live entry"
          % (swapped, 400 - swapped))

    # --- the pre-registered stop rules ------------------------------------
    print()
    built = [r for r in recs if r.get("cons_delta") is not None]
    print("STOP RULES")
    print("  change set k = %d  (STOP if < 10)" % swapped)
    frac = len(cand) / max(len(built), 1)
    print("  criterion-3 pass rate = %.1f %% of built  (STOP if not a minority)"
          % (100 * frac))
    bad = [r for r in rows if r["accepted"] and (r["d_cat"] is None
                                                 or r["d_cat"] > DCAT_CUT)]
    print("  accepted poses outside d_cat: %d  (STOP if > 0)" % len(bad))
    verdict = (swapped >= 10 and frac < 0.5 and not bad)
    print("  -> %s" % ("PROCEED to a full-archive pb22 check"
                       if verdict else "STOP, do not submit"))
    print("-> %s" % (work / "gate.csv"))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
