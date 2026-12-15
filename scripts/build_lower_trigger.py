"""Assemble the sec 8at archives. PREREG_lower_trigger.md.

TWO archives are built, because the two groups carry OPPOSITE evidence and the
choice between them is a slot decision with a real downside:

  --group A    4 compounds (026, 319, 333, 346). All at d_core 3.5-8.7 A, the
               same regime as every converting transplant so far, and all were
               rejected by criteria that could not carry information about them
               (stratum `none` = the consistency check had 0 partners and never
               RAN; stratum C outside sec 8ap's n_clash rule). This is the
               sec 8ap/sec 8ar pattern, which has a measured track record.

  --group AB   12 compounds: A plus group B's 8 at d_core 2.0-3.0 A. [STOP] Group
               B is the EXPERIMENT. Per the prereg's own arithmetic, ~half of
               any 8 land in the scored 200 and at the archive's 72 % base rate
               ~2.9 of those may ALREADY be hits, so group B is not bounded
               below by zero and could be net negative.

[*] Base defaults to `submission_relief`, which is itself stacked on
`submission_rescue` (armed for 21:03 UTC today). Neither has been SENT. If
either does not land, pass --base explicitly; the change-set size is always
quoted against the base actually used ([[comparison-needs-one-instrument]]).

Usage:
  .venv/Scripts/python.exe scripts/build_lower_trigger.py --group A --gate
  .venv/Scripts/python.exe scripts/build_lower_trigger.py --group AB --gate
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
WORK = CP / "lower_trigger_work/pdb"
N_EXPECT = {"A": 4, "AB": 12}


def md5(p: pathlib.Path) -> str:
    h = hashlib.md5()
    h.update(p.read_bytes())
    return h.hexdigest()


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--group", choices=sorted(N_EXPECT), default="A")
    ap.add_argument("--base", default="data/cofold_prod/submission_relief")
    ap.add_argument("--archive", default="")
    ap.add_argument("--gate", action="store_true")
    a = ap.parse_args()
    base = PROJECT / a.base
    arch = PROJECT / (a.archive or
                      "data/cofold_prod/submission_lt%s" % a.group.lower())

    rows = list(csv.DictReader(io.open(CP / "lower_trigger_gate.csv",
                                       encoding="utf-8")))
    want_groups = set(a.group)
    ship = sorted(r["name"] for r in rows
                  if r["accepted"] == "1" and r["group"] in want_groups)
    byname = {r["name"]: r for r in rows}
    print("group(s)                   : %s" % ", ".join(sorted(want_groups)))
    print("accepted and shippable     : %d" % len(ship))
    for n in ship:
        r = byname[n]
        print("  %-22s grp %s  d_core %-7s frac %-6s d_cat %-8s relieved %s"
              % (n, r["group"], r["d_core"], r["frac"], r["d_cat"],
                 r["relieved"]))
    assert len(ship) == N_EXPECT[a.group], (
        "expected %d for group %s, got %d: %s"
        % (N_EXPECT[a.group], a.group, len(ship), ship))

    swap = {n: WORK / ("%s.pdb" % n) for n in ship}
    for n, src in swap.items():
        assert src.is_file(), "source pose missing: %s" % src
    print("base                       : %s" % base.name)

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
        print("STOP: change set is not the %d" % N_EXPECT[a.group])
        return 1
    for other in ("submission_rescue", "submission_corr9",
                  "submission_stratumc"):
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
        print("  [STOP] never skipped because the per-compound gate said yes:")
        print("     that redundant check is the only reason sec 8ar's broken")
        print("     filter surfaced at all.")
        gcsv = CP / ("lt%s_pb_full400.csv" % a.group.lower())
        g = subprocess.run(
            [sys.executable, str(PROJECT / "scripts/stereo_gate.py"),
             "--dir", str(arch), "--out", str(gcsv)],
            capture_output=True, text=True)
        grows = list(csv.DictReader(io.open(gcsv, encoding="utf-8"))) \
            if gcsv.is_file() else []
        if not grows:
            print("GATE ERROR: %s" % (g.stdout + g.stderr)[-400:])
            return 1
        p18 = sum(1 for r in grows if r["pb18"] == "1")
        p22 = sum(1 for r in grows if r["pb22"] == "1")
        print("  pb18 %d/%d   pb22 %d/%d" % (p18, len(grows), p22, len(grows)))
        bad = [r["name"] for r in grows if r["pb22"] != "1"]
        if bad:
            print("  FAILING: %s" % ", ".join(bad))
        print()
        print("STOP RULES")
        print("  400 complexes assembled      %s" % (len(out) == 400))
        print("  change set == intended %-2d    %s"
              % (N_EXPECT[a.group], diff == want))
        print("  swapped inside d_cat         True (worst %.3f)" % worst)
        print("  full-400 pb22 400/400        %s"
              % (p22 == 400 and len(grows) == 400))
        if not (p22 == 400 and len(grows) == 400):
            print("  -> STOP: do not package")
            return 1
        print()
        print("ready to package")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
