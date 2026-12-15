"""Gate the pass-3 candidates: write each into its source complex, then measure.

Every candidate for the same compound carries the SAME name, so they cannot
share an output directory -- `stereo_write_pdb.py` keys on the name to find the
source complex and would overwrite. Each candidate therefore gets its own
directory, is written by the project's own writer (which re-derives the atom
mapping, asserts element agreement and re-reads the CIP codes back off disk),
and is then put through the two hard gates:

  d_cat <= 11.83 A   catalytic-Ser distance, a PROVEN zero beyond the bound,
                     triad located by MOTIF and verified by residue name
  pb22               the project's own 22-check column logic, NOT PoseBusters'
                     full_report, which has inverted a clean result before

⛔ Nothing here measures accuracy. These gates decide only whether a pose is
ADMISSIBLE -- whether it can score at all. For a quaternary inversion the
binding mode genuinely changes, so passing this gate turns a certain zero into
an uncertain one and that is the whole claim.

Usage:
  python scripts/stereo_gate3.py --rebuilt data/cofold_prod/stereo_repair_pass3.json \
      --work data/cofold_prod/stereo_pass3 --out data/cofold_prod/stereo_pass3_gate.csv
"""
from __future__ import annotations

import argparse
import csv
import io
import json
import pathlib
import subprocess
import sys

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from site_audit_all400 import catalytic_atoms, load  # noqa: E402

PROJECT = pathlib.Path(__file__).resolve().parent.parent
PY = sys.executable
DCAT_CUT = 11.83


def d_cat(pdb: pathlib.Path):
    lig, _, bres = load(pdb)
    cat, err = catalytic_atoms(bres)
    if cat is None:
        return None, err
    og, resnum = cat["ser"]
    if lig.size == 0:
        return None, "no LIG atoms"
    return float(np.linalg.norm(lig.mean(axis=0) - og)), "SER%d" % resnum


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--rebuilt", required=True)
    ap.add_argument("--work", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    recs = json.loads(io.open(a.rebuilt, encoding="utf-8").read())
    if not recs:
        print("no candidates in %s -- nothing to gate" % a.rebuilt)
        return 1
    work = pathlib.Path(a.work)
    work.mkdir(parents=True, exist_ok=True)

    rows = []
    for i, rec in enumerate(recs):
        tag = "cand%02d" % i
        cdir = work / tag
        cdir.mkdir(exist_ok=True)
        cjson = work / ("%s.json" % tag)
        io.open(cjson, "w", encoding="utf-8").write(json.dumps([rec], indent=1))

        w = subprocess.run(
            [PY, str(PROJECT / "scripts/stereo_write_pdb.py"),
             "--rebuilt", str(cjson), "--out-dir", str(cdir),
             "--report", str(work / ("%s_write.csv" % tag))],
            capture_output=True, text=True)
        pdbs = sorted(cdir.glob("*.pdb"))
        if w.returncode != 0 or not pdbs:
            print("%s  WRITER DROPPED IT  %s"
                  % (tag, (w.stdout + w.stderr).strip().splitlines()[-1:]))
            rows.append({"cand": tag, "anchor": rec.get("anchor"),
                         "k": rec.get("k"), "all_rmsd": rec.get("all_rmsd"),
                         "clashes": rec.get("clashes"), "written": 0,
                         "d_cat": "", "ser": "", "pb18": "", "pb22": "",
                         "admissible": 0})
            continue

        pdb = pdbs[0]
        dc, ser = d_cat(pdb)
        g = subprocess.run(
            [PY, str(PROJECT / "scripts/stereo_gate.py"),
             "--dir", str(cdir), "--out", str(work / ("%s_pb.csv" % tag))],
            capture_output=True, text=True)
        pb18 = pb22 = ""
        gp = work / ("%s_pb.csv" % tag)
        if gp.is_file():
            for r in csv.DictReader(io.open(gp, encoding="utf-8")):
                pb18, pb22 = r.get("pb18", ""), r.get("pb22", "")
        if g.returncode != 0 and not pb22:
            print("%s  GATE ERROR  %s" % (tag, (g.stdout + g.stderr)[-300:]))

        ok = (dc is not None and dc <= DCAT_CUT and str(pb22) == "1")
        rows.append({"cand": tag, "anchor": rec.get("anchor"),
                     "k": rec.get("k"),
                     "all_rmsd": round(rec.get("all_rmsd", 0), 3),
                     "clashes": rec.get("clashes"), "written": 1,
                     "d_cat": "" if dc is None else round(dc, 3),
                     "ser": ser, "pb18": pb18, "pb22": pb22,
                     "admissible": int(ok)})

    with io.open(a.out, "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    print()
    print("%-7s %-5s %4s %9s %7s %8s %5s %5s %s"
          % ("cand", "anch", "k", "allRMSD", "clash", "d_cat", "pb18", "pb22",
             "ADMISSIBLE"))
    for r in rows:
        print("%-7s %-5s %4s %9s %7s %8s %5s %5s %s"
              % (r["cand"], r["anchor"], r["k"], r["all_rmsd"], r["clashes"],
                 r["d_cat"], r["pb18"], r["pb22"],
                 "YES" if r["admissible"] else "no"))
    good = [r for r in rows if r["admissible"]]
    print()
    print("admissible candidates: %d of %d" % (len(good), len(rows)))
    if good:
        best = min(good, key=lambda r: (r["clashes"], r["all_rmsd"]))
        print("best: %s  anchor=%s  d_cat %.3f  all-heavy RMSD %.3f A"
              % (best["cand"], best["anchor"], best["d_cat"], best["all_rmsd"]))
        print("  -> %s" % (pathlib.Path(a.work) / best["cand"]))
    print("-> %s" % a.out)
    return 0 if good else 1


if __name__ == "__main__":
    raise SystemExit(main())
