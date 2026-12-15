"""Assemble the graft-embed-rescue archive on top of `submission_stratumc`.

PREREG_graft_embed_rescue.md. Of the 5 `graft_embed_failed` compounds, all 5 BUILT
(the embed defect is real and fixable), **2 of 5** passed `pb22` on the
authoritative instrument, and **1** cleared the full filed rule
(`pb22 == 1` AND `d_cat <= 11.83 A` AND `core_rmsd <= 0.50 A`): `330`.

Rejections, each on a filed criterion:
  `020`  pb22 1 but `d_cat` 20.402 A -- OFF-SITE, rejected automatically, which
         is exactly what the prereg predicted for this compound
  `359`  `minimum_distance_to_protein` (core fidelity was the best of the five
         at 0.105 A, so this is the sec 8ag clash ceiling, not a bad graft)
  `369`  `minimum_distance_to_protein` + `volume_overlap_with_protein`, and
         `core_rmsd` 1.239 A over the 0.50 A ceiling
  `373`  `minimum_distance_to_protein`, and `core_rmsd` 0.968 A

[*] Base is `submission_stratumc` per the filed sequencing rule, so the
change-set size is quoted against it ([[comparison-needs-one-instrument]]:
instrument, denominator AND baseline). `stratumc` itself is 8 against
`submission_corr9`, which is live, so this archive is 10 against the board.

BRANCH on paper before `stratumc`'s row exists: if `stratumc` scores
`S <= 144`, rebase these 2 onto `submission_corr9` with `--base`.

Two deliberate exclusions, both to keep one knob per archive:
  `350`  the banked receptor-side recovery (sec 8ao F216) -- changes the RECEPTOR
  `026`  a one-compound transplant follow-up from sec 8ap -- different candidate rule

Stop rules enforced, in order:
  1. base has exactly 400 complexes, archive has exactly 400;
  2. the differing set is EXACTLY the intended 2;
  3. `d_cat` re-read off the ASSEMBLED archive, not off the work dir;
  4. full-400 `pb18`/`pb22` must be 400/400 (run with --gate).

Usage:
  .venv/Scripts/python.exe scripts/build_graft_rescue.py
  .venv/Scripts/python.exe scripts/build_graft_rescue.py --gate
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
WORK = CP / "graft_rescue_work/pdb"
N_EXPECT = 1


def md5(p: pathlib.Path) -> str:
    h = hashlib.md5()
    h.update(p.read_bytes())
    return h.hexdigest()


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--base", default="data/cofold_prod/submission_stratumc")
    ap.add_argument("--archive", default="data/cofold_prod/submission_rescue")
    ap.add_argument("--gate", action="store_true")
    a = ap.parse_args()
    base = PROJECT / a.base

    acc = [r["name"] for r in csv.DictReader(
        io.open(CP / "graft_rescue_gate.csv", encoding="utf-8"))
        if r["accepted"] == "1"]
    print("accepted by the filed rule: %d" % len(acc))
    assert len(acc) == N_EXPECT, (
        "expected %d accepted, got %d: %s" % (N_EXPECT, len(acc), acc))
    swap = {n: WORK / ("%s.pdb" % n) for n in acc}
    for n, src in swap.items():
        assert src.is_file(), "source pose missing: %s" % src
    print("  swapping: %s" % ", ".join(sorted(swap)))
    print("  base:     %s" % base.name)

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
    print("differing from %s: %d" % (base.name, len(diff)))
    print("  == the intended swap set: %s" % (diff == want))
    if diff != want:
        print("  unexpected: %s" % sorted(set(diff) ^ set(want)))
        print("STOP: change set is not the %d" % N_EXPECT)
        return 1

    # and against the LIVE entry, so the board read is never ambiguous
    live = CP / "submission_corr9"
    if live.is_dir():
        dlive = sorted(p.stem for p in out
                       if md5(p) != md5(live / p.name))
        print("  differing from the LIVE entry (submission_corr9): %d  -> %s"
              % (len(dlive), ", ".join(dlive)))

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
    print("  all %d inside %.2f A (worst %.3f)" % (len(want), DCAT_MAX, worst))

    if a.gate:
        print()
        print("full-400 pb18/pb22 re-gate (this is the slow one)...")
        gcsv = CP / "rescue_pb_full400.csv"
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
        print("  400 complexes assembled          %s" % (len(out) == 400))
        print("  change set == intended %d         %s"
              % (N_EXPECT, diff == want))
        print("  all swapped inside d_cat         True (worst %.3f)" % worst)
        print("  full-400 pb22 400/400            %s"
              % (p22 == 400 and len(rows) == 400))
        if not (p22 == 400 and len(rows) == 400):
            print("  -> STOP: do not package")
            return 1
        print()
        print("ready to package with scripts/package_submission.py")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
