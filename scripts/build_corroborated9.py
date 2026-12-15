"""Assemble and gate the crystal-corroborated 9.

`data/cofold_prod/PREREG_crystal_corroborated_9.md` fixes the composition before
this script was run. One principle: **every swapped compound is here because an
experimental crystal says the shipped pose is wrong**, never because a pose
agrees with its own congeneric series.

  Group 1  7 crystal-gated transplants (strata A u B, admissible)
           <- data/cofold_prod/crystal_work/pdb/
  Group 2  2 series reconstructions the CRYSTAL corroborates
           <- data/cofold_prod/series_work/pdb/
  base     submission_186, the scored S = 143 / PB = 200 entry

⭐ **Group 2 is re-derived here, not hard-coded** ([[printed-number-is-not-a-computed-number]]):
the rule `delta d_core <= -1.0 A at frac_measured >= 0.6, measurable in BOTH
archives` is applied to `crystal_core_submission_186.csv` and
`crystal_core_submission_series.csv` at run time, and the script ABORTS if the
derived set is not the 2 compounds the prereg names. So a silent change in either
CSV cannot slip a different compound into the entry.

⛔ `057` must be excluded and reverted -- the crystal says the series made it
0.70 A WORSE at frac 0.95. The rule above excludes it by sign; the assertion
below makes that explicit so it cannot be lost in a refactor.

Four stop rules, all from the prereg:
  * full-400 pb22 must be 400/400
  * the differing set must be exactly the 9, by per-file md5 vs submission_186
  * none of the 9 may read d_cat > 11.83 A off the ASSEMBLED archive
  * nothing is packaged or sent by this script

Usage:
  .venv/Scripts/python.exe scripts/build_corroborated9.py
  .venv/Scripts/python.exe scripts/build_corroborated9.py --skip-gate
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import io
import pathlib
import shutil
import subprocess
import sys

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from site_audit_all400 import catalytic_atoms, load  # noqa: E402

PROJECT = pathlib.Path(__file__).resolve().parent.parent
CP = PROJECT / "data/cofold_prod"
BASE = CP / "submission_186"
PY = sys.executable
DCAT_CUT = 11.83

GROUP1 = ["039", "248", "336", "345", "349", "353", "360"]
GROUP2_EXPECTED = ["139", "146"]
G2_DELTA = -1.0
G2_FRAC = 0.6
MUST_REVERT = "057"


def nm(s: str) -> str:
    return "blind_challenge_%s" % s


def md5(p: pathlib.Path) -> str:
    return hashlib.md5(p.read_bytes()).hexdigest()


def d_cat(pdb: pathlib.Path):
    lig, _, bres = load(pdb)
    cat, _err = catalytic_atoms(bres)
    if cat is None or lig.size == 0:
        return None
    og, _resnum = cat["ser"]
    return float(np.linalg.norm(lig.mean(axis=0) - og))


def read_core(path: pathlib.Path):
    return {r["name"]: r for r in csv.DictReader(io.open(path, encoding="utf-8"))}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--archive", default="data/cofold_prod/submission_corr9")
    ap.add_argument("--skip-gate", action="store_true")
    a = ap.parse_args()

    # --- derive Group 2 from the instrument, do not trust a printed list ---
    A = read_core(CP / "crystal_core_submission_186.csv")
    S = read_core(CP / "crystal_core_submission_series.csv")
    derived, excluded = [], []
    for name, ra in A.items():
        rs = S.get(name)
        if not rs or ra["status"] != "ok" or rs["status"] != "ok":
            continue
        if float(rs["frac_measured"]) < G2_FRAC:
            continue
        delta = float(rs["d_core"]) - float(ra["d_core"])
        if delta <= G2_DELTA:
            derived.append((name, float(ra["d_core"]), float(rs["d_core"]),
                            delta, float(rs["frac_measured"])))
        elif delta >= 0.5:
            excluded.append((name, delta))
    derived.sort()
    print("GROUP 2, derived from the crystal instrument at run time")
    print("  rule: delta d_core <= %.1f A at frac >= %.1f, measurable in both"
          % (G2_DELTA, G2_FRAC))
    for name, da, ds, dl, fr in derived:
        tag = "(already in Group 1 via the crystal route)" \
            if name[-3:] in GROUP1 else "-> Group 2"
        print("  %-22s %5.2f -> %5.2f A  delta %+5.2f  frac %.2f  %s"
              % (name, da, ds, dl, fr, tag))
    g2 = sorted(n[-3:] for n, *_ in derived if n[-3:] not in GROUP1)
    print("  Group 2 = %s" % g2)
    assert g2 == GROUP2_EXPECTED, \
        "derived Group 2 %s != pre-registered %s" % (g2, GROUP2_EXPECTED)
    assert all(n[-3:] != MUST_REVERT for n, *_ in derived), \
        "%s must never enter Group 2" % MUST_REVERT
    print("  crystal says the series made these WORSE (reverted): %s"
          % ([n[-3:] for n, _d in excluded] or "none"))
    assert any(n[-3:] == MUST_REVERT for n, _d in excluded), \
        "expected %s among the worsened set" % MUST_REVERT

    swap = {}
    for c in GROUP1:
        swap[nm(c)] = CP / "crystal_work/pdb" / (nm(c) + ".pdb")
    for c in g2:
        swap[nm(c)] = CP / "series_work/pdb" / (nm(c) + ".pdb")
    for n, src in swap.items():
        assert src.is_file(), "source pose missing: %s" % src
    print()
    print("swap set: %d (Group 1 %d + Group 2 %d)"
          % (len(swap), len(GROUP1), len(g2)))

    # --- assemble ----------------------------------------------------------
    arch = PROJECT / a.archive
    if arch.exists():
        shutil.rmtree(arch)
    arch.mkdir(parents=True)
    src = sorted(BASE.glob("*.pdb"))
    assert len(src) == 400, "base has %d complexes, expected 400" % len(src)
    for p in src:
        shutil.copyfile(swap.get(p.stem, p), arch / p.name)
    out = sorted(arch.glob("*.pdb"))
    assert len(out) == 400, "archive has %d files, expected 400" % len(out)

    # --- stop rule: the differing set is exactly the 9 ---------------------
    diff = sorted(p.stem for p in out if md5(p) != md5(BASE / p.name))
    want = sorted(swap)
    print()
    print("differing from submission_186: %d" % len(diff))
    print("  == the intended swap set: %s" % (diff == want))
    if diff != want:
        print("  unexpected: %s" % sorted(set(diff) ^ set(want)))
        print("STOP: change set is not the 9")
        return 1

    # --- stop rule: d_cat off the assembled archive -----------------------
    print()
    print("d_cat re-read off the ASSEMBLED archive:")
    worst = 0.0
    for n in want:
        dc = d_cat(arch / (n + ".pdb"))
        flag = "" if (dc is not None and dc <= DCAT_CUT) else "  ** OUTSIDE **"
        worst = max(worst, dc or 99)
        print("  %-22s %6.3f A%s" % (n, dc if dc is not None else -1, flag))
        if dc is None or dc > DCAT_CUT:
            print("STOP: %s outside d_cat" % n)
            return 1
    print("  all 9 inside %.2f A (worst %.3f)" % (DCAT_CUT, worst))

    # --- stop rule: full-400 pb22 -----------------------------------------
    if a.skip_gate:
        print()
        print("--skip-gate: full-400 pb22 NOT run; archive is not cleared")
        return 0
    print()
    print("full-400 pb22 re-gate (integrity check) ...")
    g = subprocess.run(
        [PY, str(PROJECT / "scripts/stereo_gate.py"), "--dir", str(arch),
         "--out", str(CP / "corr9_pb_full400.csv")],
        capture_output=True, text=True)
    rows = list(csv.DictReader(io.open(CP / "corr9_pb_full400.csv",
                                       encoding="utf-8"))) \
        if (CP / "corr9_pb_full400.csv").is_file() else []
    if not rows:
        print("GATE ERROR: %s" % (g.stdout + g.stderr)[-400:])
        return 1
    p18 = sum(1 for r in rows if r["pb18"] == "1")
    p22 = sum(1 for r in rows if r["pb22"] == "1")
    print("  pb18 %d/%d   pb22 %d/%d" % (p18, len(rows), p22, len(rows)))
    bad = [r["name"] for r in rows if r["pb22"] != "1"]
    if bad:
        print("  FAILING: %s" % ", ".join(bad))

    print()
    print("STOP RULES")
    print("  full-400 pb22 == 400/400 : %s" % (p22 == 400 and len(rows) == 400))
    print("  change set == the 9      : True")
    print("  all 9 inside d_cat       : True")
    ok = (p22 == 400 and len(rows) == 400)
    print("  -> %s" % ("CLEARED for packaging (nothing sent)"
                       if ok else "STOP, do not package"))
    print("archive: %s" % arch)
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
