"""Assemble the clash-relief archive. PREREG_clash_relief.md.

5 of 10 clash-only pb22 failures were LIFTED by continuous sub-Angstrom relief;
3 cleared the filed displacement ceiling; **2 are shippable** (`322`, `359`).

Not shipped, deliberately:
  `146`  accepted here, but its series pose is already LIVE and crystal-
         corroborated -- measured as information, the live pose stands
  `350`  still fails; sec 8ao's receptor-side recovery remains the only route
  `096`  LIFTED and clean, but max displacement 0.6042 A against the
         PRE-REGISTERED 0.60 A ceiling -- over by 0.004 A. [STOP] The ceiling is
         NOT moved after seeing the number; see the prereg's outcome note.
  `369`  lifted but 1.056 A, far over the ceiling, as the prereg predicted

[*] Base defaults to `submission_rescue` (armed for the 2026-12-06 21:03 UTC
slot). If that send did not land, pass --base explicitly; the change-set size is
always quoted against the base actually used
([[comparison-needs-one-instrument]]).

Usage:
  .venv/Scripts/python.exe scripts/build_clash_relief.py --gate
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

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from stratum_c_gate import DCAT_MAX, d_cat  # noqa: E402

PROJECT = pathlib.Path(__file__).resolve().parent.parent
CP = PROJECT / "data/cofold_prod"
WORK = CP / "clash_relief_work/pdb"
NO_SHIP = {"blind_challenge_146", "blind_challenge_350"}
N_EXPECT = 2


def md5(p: pathlib.Path) -> str:
    h = hashlib.md5()
    h.update(p.read_bytes())
    return h.hexdigest()


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--base", default="data/cofold_prod/submission_rescue")
    ap.add_argument("--archive", default="data/cofold_prod/submission_relief")
    ap.add_argument("--gate", action="store_true")
    a = ap.parse_args()
    base = PROJECT / a.base

    acc = [r["name"] for r in csv.DictReader(
        io.open(CP / "clash_relief.csv", encoding="utf-8"))
        if r["accepted"] == "1"]
    ship = sorted(n for n in acc if n not in NO_SHIP)
    print("accepted by the filed rule : %d (%s)" % (len(acc), ", ".join(sorted(acc))))
    print("shippable from this arm    : %d (%s)" % (len(ship), ", ".join(ship)))
    assert len(ship) == N_EXPECT, (
        "expected %d shippable, got %d: %s" % (N_EXPECT, len(ship), ship))
    swap = {n: WORK / ("%s.pdb" % n) for n in ship}
    for n, src in swap.items():
        assert src.is_file(), "source pose missing: %s" % src
    print("base                       : %s" % base.name)

    arch = PROJECT / a.archive
    arch.mkdir(parents=True, exist_ok=True)
    for old in arch.glob("*.pdb"):
        old.unlink()
    src_files = sorted(base.glob("*.pdb"))
    assert len(src_files) == 400, "base has %d, expected 400" % len(src_files)
    for p in src_files:
        shutil.copyfile(swap.get(p.stem, p), arch / p.name)
    out = sorted(arch.glob("*.pdb"))
    assert len(out) == 400, "archive has %d, expected 400" % len(out)
    print("assembled 400 complexes -> %s" % arch)

    diff = sorted(p.stem for p in out if md5(p) != md5(base / p.name))
    want = sorted(swap)
    print()
    print("differing from %s: %d  == intended: %s"
          % (base.name, len(diff), diff == want))
    if diff != want:
        print("  unexpected: %s" % sorted(set(diff) ^ set(want)))
        print("STOP: change set is not the %d" % N_EXPECT)
        return 1
    for other in ("submission_corr9", "submission_stratumc"):
        d = CP / other
        if d.is_dir():
            dd = sorted(p.stem for p in out if md5(p) != md5(d / p.name))
            print("  differing from %-22s %d" % (other + ":", len(dd)))

    print()
    print("d_cat re-read off the ASSEMBLED archive:")
    worst = 0.0
    for n in want:
        dc = d_cat(arch / ("%s.pdb" % n))
        if dc is None or dc > DCAT_MAX:
            print("  %-22s %s  ** OUTSIDE **" % (n, dc))
            return 1
        worst = max(worst, dc)
        print("  %-22s %6.3f A" % (n, dc))
    print("  all %d inside %.2f A (worst %.3f)" % (len(want), DCAT_MAX, worst))

    if a.gate:
        print()
        print("full-400 pb18/pb22 re-gate...")
        gcsv = CP / "relief_pb_full400.csv"
        g = subprocess.run(
            [sys.executable, str(PROJECT / "scripts/stereo_gate.py"),
             "--dir", str(arch), "--out", str(gcsv)],
            capture_output=True, text=True)
        rows = list(csv.DictReader(io.open(gcsv, encoding="utf-8"))) \
            if gcsv.is_file() else []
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
        print("  400 complexes assembled      %s" % (len(out) == 400))
        print("  change set == intended %d     %s" % (N_EXPECT, diff == want))
        print("  swapped inside d_cat         True (worst %.3f)" % worst)
        print("  full-400 pb22 400/400        %s"
              % (p22 == 400 and len(rows) == 400))
        if not (p22 == 400 and len(rows) == 400):
            print("  -> STOP: do not package")
            return 1
        print()
        print("ready to package")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
