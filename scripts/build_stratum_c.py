"""Assemble the stratum-C archive on top of `submission_corr9`.

PREREG_stratum_c_rejudged.md. All 8 candidates were accepted by the filed rule
(`pb22 == 1` and `d_cat <= 11.83 A`), so the swap set is the full 8.

⛔ Base is `submission_corr9`, and the change-set size is quoted against it
([[comparison-needs-one-instrument]]: instrument, denominator AND baseline).
Against the LIVE entry this archive changes 8 + whatever `corr9` changes.

⚠️ `350` (the banked receptor-side recovery, §8ao Finding 216) is deliberately
NOT included: it changes the receptor and would put two different knobs in one
archive, destroying attribution. Ligand-only here.

Stop rules enforced, in order:
  1. base has exactly 400 complexes, archive has exactly 400;
  2. the differing set is EXACTLY the intended 8;
  3. `d_cat` re-read off the ASSEMBLED archive, not off the work dir;
  4. full-400 `pb18`/`pb22` must be 400/400 (run separately with --gate).

Usage:
  .venv/Scripts/python.exe scripts/build_stratum_c.py
  .venv/Scripts/python.exe scripts/build_stratum_c.py --gate   # + full 400 pb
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
BASE = CP / "submission_corr9"
WORK = CP / "stratum_c_work/pdb"


def md5(p: pathlib.Path) -> str:
    h = hashlib.md5()
    h.update(p.read_bytes())
    return h.hexdigest()


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--archive", default="data/cofold_prod/submission_stratumc")
    ap.add_argument("--gate", action="store_true")
    a = ap.parse_args()

    acc = [r["name"] for r in csv.DictReader(
        io.open(CP / "stratum_c_gate.csv", encoding="utf-8"))
        if r["accepted"] == "1"]
    print("accepted by the filed rule: %d" % len(acc))
    assert len(acc) == 8, "expected 8 accepted, got %d" % len(acc)
    swap = {n: WORK / ("%s.pdb" % n) for n in acc}
    for n, src in swap.items():
        assert src.is_file(), "source pose missing: %s" % src

    arch = PROJECT / a.archive
    arch.mkdir(parents=True, exist_ok=True)
    for old in arch.glob("*.pdb"):
        old.unlink()
    src_files = sorted(BASE.glob("*.pdb"))
    assert len(src_files) == 400, "base has %d, expected 400" % len(src_files)
    for p in src_files:
        shutil.copyfile(swap.get(p.stem, p), arch / p.name)
    out = sorted(arch.glob("*.pdb"))
    assert len(out) == 400, "archive has %d, expected 400" % len(out)
    print("assembled 400 complexes -> %s" % arch)

    diff = sorted(p.stem for p in out if md5(p) != md5(BASE / p.name))
    want = sorted(swap)
    print()
    print("differing from submission_corr9: %d" % len(diff))
    print("  == the intended swap set: %s" % (diff == want))
    if diff != want:
        print("  unexpected: %s" % sorted(set(diff) ^ set(want)))
        print("STOP: change set is not the 8")
        return 1

    print()
    print("d_cat re-read off the ASSEMBLED archive:")
    worst = 0.0
    for n in want:
        dc = d_cat(arch / ("%s.pdb" % n))
        if dc is None or dc > DCAT_MAX:
            print("  %-22s %s  ** OUTSIDE **" % (n, dc))
            print("STOP: %s outside d_cat" % n)
            return 1
        worst = max(worst, dc)
        print("  %-22s %6.3f A" % (n, dc))
    print("  all 8 inside %.2f A (worst %.3f)" % (DCAT_MAX, worst))

    if a.gate:
        print()
        print("full-400 pb18/pb22 re-gate (this is the slow one)...")
        gcsv = CP / "stratumc_pb_full400.csv"
        g = subprocess.run(
            [sys.executable, str(PROJECT / "scripts/stereo_gate.py"),
             "--dir", str(arch), "--out", str(gcsv)],
            capture_output=True, text=True)
        rows = list(csv.DictReader(io.open(gcsv, encoding="utf-8")))             if gcsv.is_file() else []
        if not rows:
            print("GATE ERROR: %s" % (g.stdout + g.stderr)[-400:])
            return 1
        p18 = sum(1 for r in rows if r["pb18"] == "1")
        p22 = sum(1 for r in rows if r["pb22"] == "1")
        print("  pb18 %d/%d   pb22 %d/%d" % (p18, len(rows), p22, len(rows)))
        bad = [r["name"] for r in rows if r["pb22"] != "1"]
        if bad:
            print("  FAILING: %s" % ", ".join(bad))
        ok = (p22 == 400 and len(rows) == 400)
        print()
        print("STOP RULES")
        print("  full-400 pb22 == 400/400 : %s" % ok)
        print("  change set == the 8      : True")
        print("  all 8 inside d_cat       : True")
        print("  -> %s" % ("CLEARED for packaging (nothing sent)"
                           if ok else "STOP, do not package"))
        return 0 if ok else 1
    else:
        print()
        print("⚠ full-400 pb22 NOT run. The prereg requires it before")
        print("  packaging: run with --gate, or scripts/pb_full400.py directly.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
