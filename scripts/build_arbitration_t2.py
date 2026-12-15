"""Build the T2-BAND ARBITRATION archive `submission_arb4` = arb3 + the compounds the
arb3 rule never judged (PREREG_px_b2_group_swap.md, section "Group A").

The arb3 rule (build_arbitration.py) routed a compound to a donor engine only where the
SHIPPED core sat > 3.0 A from its crystal analogue's. The instrument's own reading of
the band [2.0, 3.0) A is "locally suspect" (CLAUDE.md section 6; F240), and F254's
knockout read puts P(right | condemned, in the 85-group) near 0.1, so the 3.0 A bound was
a convenience, not a finding. This is the same move that has paid before: retire a
criterion, then re-run its rejections.

THE RULE (filed before any board read; nothing here may widen it)

    shipped (submission_arb3) d_core in [2.0, 3.0) A at frac_measured >= 0.6,
    donor (of3 or px) d_core < 1.5 A at frac_measured >= 0.6 on the SAME template,
    donor pose is the production selection with tier `gated` (d_cat <= 11.83 A, pb22,
    argmax ranking), and re-passes pb22 here.  Route to the donor with the lowest
    d_core.

⭐ The set is DERIVED at run time and the script ABORTS unless it is exactly EXPECTED
([[printed-number-is-not-a-computed-number]]). No donor pose is grafted, embedded or
rebuilt: each is an already-gated co-folded pose from an engine that never saw the
crystal, so `d_core` is non-circular here (unlike a transplant).

⛔ DELIVERY: a group swap read as ONE integer on the live board. It is a TEST of a
rule, not a decision for the final; the adopt rule is in the prereg. This script
packages and sends nothing.

Usage:
  .venv/Scripts/python.exe -I scripts/build_arbitration_t2.py --skip-gate --no-package
  .venv/Scripts/python.exe -I scripts/build_arbitration_t2.py
"""
from __future__ import annotations

import argparse
import csv
import io
import pathlib
import shutil
import subprocess
import sys
import tempfile

PROJECT = pathlib.Path(__file__).resolve().parent.parent
CP = PROJECT / "data/cofold_prod"
PY = PROJECT / ".venv/Scripts/python.exe"
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from b2_group_swap import (BASE, content_digest, fresh_dir, md5, need_base,  # noqa: E402
                           read_core)
from build_corroborated9 import DCAT_CUT, d_cat  # noqa: E402

DONORS = ["submission_of3", "submission_px"]
SEL = {"submission_of3": "of3_400_selected.csv", "submission_px": "px_selected.csv"}
SHIPPED_LO, SHIPPED_HI = 2.0, 3.0
DONOR_GOOD = 1.5
MIN_FRAC = 0.6
EXPECTED = [("blind_challenge_098", "submission_of3"),
            ("blind_challenge_244", "submission_of3"),
            ("blind_challenge_331", "submission_of3"),
            ("blind_challenge_335", "submission_of3"),
            ("blind_challenge_354", "submission_of3")]
OUT_NAME, ZIP_NAME = "submission_arb4", "openbind_bc1_arb4.zip"


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--skip-gate", action="store_true")
    ap.add_argument("--no-package", action="store_true")
    a = ap.parse_args()

    base = need_base()
    ship = read_core(CP / ("crystal_core_%s_site0.csv" % BASE))
    donors = {d: read_core(CP / ("crystal_core_%s_site0.csv" % d)) for d in DONORS}
    tiers = {d: {r["name"]: r for r in csv.DictReader(
        io.open(CP / SEL[d], encoding="utf-8"))} for d in DONORS}

    print("RULE: shipped d_core in [%.1f, %.1f) A, donor d_core < %.1f A, frac >= %.1f "
          "both, donor tier gated, same template" % (SHIPPED_LO, SHIPPED_HI,
                                                      DONOR_GOOD, MIN_FRAC))
    fired, considered = [], 0
    for name, rs in sorted(ship.items()):
        if rs["status"] != "ok":
            continue
        ds = float(rs["d_core"])
        if not (SHIPPED_LO <= ds < SHIPPED_HI) or float(rs["frac_measured"]) < MIN_FRAC:
            continue
        best = None
        for dn, tab in donors.items():
            rd = tab.get(name)
            if rd is None or rd["status"] != "ok":
                continue
            considered += 1
            if rd["template"] != rs["template"]:
                raise SystemExit("ABORT: %s read against different templates" % name)
            if float(rd["frac_measured"]) < MIN_FRAC or float(rd["d_core"]) >= DONOR_GOOD:
                continue
            if tiers[dn][name]["tier"] != "gated":
                print("  %s: %s donor agrees but its selection tier is %r -> inadmissible"
                      % (name, dn, tiers[dn][name]["tier"]))
                continue
            cand = (float(rd["d_core"]), dn, rd)
            if best is None or cand[0] < best[0]:
                best = cand
        if best is not None:
            fired.append((name, best[1], ds, best[0], float(best[2]["frac_measured"]),
                          best[2]["template"]))
    print("\n%-22s %-16s %8s %8s %6s %s" % ("compound", "donor", "shipped", "donor",
                                           "frac", "template"))
    for name, dn, ds, dd, fr, tm in fired:
        print("  %-20s %-16s %7.2f A %6.2f A %6.3f %s"
              % (name, dn.replace("submission_", ""), ds, dd, fr, tm))
    got = [(n, d) for n, d, _a, _b, _c, _t in fired]
    print("\nfired on %d compound(s); %d donor readings considered"
          % (len(fired), considered))
    assert got == EXPECTED, (
        "the rule derived %s but the prereg filed %s -- the instrument or an archive "
        "changed; re-read the prereg before touching this list" % (got, EXPECTED))
    print("  == the rule's filed output: True")

    # --- per-candidate pb22 gate: the rule proposes, pb22 disposes ---------------
    tmp = pathlib.Path(tempfile.mkdtemp(prefix="arb4_cand_"))
    for n, d in got:
        shutil.copyfile(CP / d / (n + ".pdb"), tmp / (n + ".pdb"))
    cg = CP / "arb4_candidate_gate.csv"
    r = subprocess.run([str(PY), str(PROJECT / "scripts/stereo_gate.py"),
                        "--dir", str(tmp), "--out", str(cg)],
                       capture_output=True, text=True)
    crows = {x["name"]: x for x in csv.DictReader(io.open(cg, encoding="utf-8"))} \
        if cg.is_file() else {}
    if not crows:
        print("GATE ERROR: %s" % (r.stdout + r.stderr)[-600:])
        return 1
    print("\nper-candidate pb18/pb22 on the donor pose:")
    for n, _d in got:
        row = crows[n]
        ok = row["pb18"] == "1" and row["pb22"] == "1"
        print("  %-22s pb18=%s pb22=%s  %s"
              % (n, row["pb18"], row["pb22"],
                 "ADMITTED" if ok else "REJECTED -- " + (row.get("note") or "")))
        if not ok:
            print("STOP: a filed candidate is inadmissible; the payload would change")
            return 1

    # --- assemble ------------------------------------------------------------
    arch = CP / OUT_NAME
    fresh_dir(arch)
    swap = {n: CP / d / (n + ".pdb") for n, d in got}
    for p in sorted(base.glob("*.pdb")):
        shutil.copyfile(swap.get(p.stem, p), arch / p.name)
    out = sorted(arch.glob("*.pdb"))
    assert len(out) == 400, "archive has %d files" % len(out)
    diff = sorted(p.stem for p in out if md5(p) != md5(base / p.name))
    want = sorted(swap)
    print("\ndiffering from %s: %d  == the swap set: %s" % (BASE, len(diff), diff == want))
    if diff != want:
        print("STOP: change set is not the derived set: %s" % sorted(set(diff) ^ set(want)))
        return 1
    print("d_cat re-read off the ASSEMBLED archive (cut %.2f A):" % DCAT_CUT)
    for n in want:
        dc = d_cat(arch / (n + ".pdb"))
        ok = dc is not None and dc <= DCAT_CUT
        print("  %-22s %6.3f A%s" % (n, dc if dc is not None else -1,
                                     "" if ok else "  ** OUTSIDE **"))
        if not ok:
            print("STOP: %s outside d_cat" % n)
            return 1
    with io.open(CP / (OUT_NAME + "_manifest.csv"), "w", encoding="utf-8",
                 newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["name", "donor", "ship_d_core", "donor_d_core", "frac", "template",
                    "md5_before", "md5_after"])
        for n, dn, ds, dd, fr, tm in fired:
            w.writerow([n, dn, ds, dd, fr, tm, md5(base / (n + ".pdb")),
                        md5(arch / (n + ".pdb"))])
    if a.skip_gate:
        print("\n--skip-gate: full-400 pb gate NOT run; archive is not cleared")
        return 0

    gate_csv = CP / ("pb_full400_%s.csv" % OUT_NAME)
    print("\nfull-400 pb18/pb22 re-gate ...")
    g = subprocess.run([str(PY), str(PROJECT / "scripts/stereo_gate.py"),
                        "--dir", str(arch), "--out", str(gate_csv)],
                       capture_output=True, text=True)
    grows = list(csv.DictReader(io.open(gate_csv, encoding="utf-8"))) \
        if gate_csv.is_file() else []
    if not grows:
        print("GATE ERROR: %s" % (g.stdout + g.stderr)[-600:])
        return 1
    p18 = sum(1 for x in grows if x["pb18"] == "1")
    p22 = sum(1 for x in grows if x["pb22"] == "1")
    print("  pb18 %d/%d   pb22 %d/%d" % (p18, len(grows), p22, len(grows)))
    bad = [x["name"] for x in grows if x["pb22"] != "1"]
    if bad:
        print("  FAILING pb22: %s" % ", ".join(bad))
    ok = len(grows) == 400 and p18 == 400 and p22 == 400
    print("\nSTOP RULES")
    print("  derived set == the filed rule   : True")
    print("  per-candidate pb22              : True")
    print("  change set == swap set (md5)    : True")
    print("  swapped poses inside d_cat      : True")
    print("  full-400 pb18 == 400/400        : %s" % (p18 == 400 and len(grows) == 400))
    print("  full-400 pb22 == 400/400        : %s" % (p22 == 400 and len(grows) == 400))
    if not ok:
        print("  -> STOP, do not package")
        return 1
    if a.no_package:
        print("  -> gate cleared; --no-package: nothing packaged")
        return 0
    r = subprocess.run([str(PY), str(PROJECT / "scripts/package_submission.py"),
                        "--sub", OUT_NAME, "--zip", ZIP_NAME],
                       capture_output=True, text=True)
    print((r.stdout + r.stderr)[-700:])
    if r.returncode:
        print("  -> STOP, packaging failed")
        return 1
    z = CP / ZIP_NAME
    print("zip %s  md5 %s  %d bytes" % (z.name, md5(z), z.stat().st_size))
    print("content digest %s" % content_digest(arch))
    print("  -> CLEARED (packaged, NOT sent; a send needs the user's go-ahead)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
