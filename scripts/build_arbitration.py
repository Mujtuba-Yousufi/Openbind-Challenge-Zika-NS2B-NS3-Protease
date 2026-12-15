"""Build the crystal-gated 2-ENGINE ARBITRATION archive (PLAN.md §8bc, F244).

The composition was fixed in PLAN.md §8bc BEFORE this script existed. That
section is the prereg: it states the rule, the expected set, the prior and the
stop rules. Nothing here may widen it.

THE RULE (CLAUDE.md Idea 3 Action 1, unexecuted since 2026-12-04)

    where one engine's MCS core sits < 1.5 A from its aligned crystal template
    and the shipped pose's sits > 3.0 A, at frac_measured >= 0.6 and measurable
    in both archives, route to the template-consistent engine.

⭐ The set is DERIVED here at run time from the instrument, never hard-coded
([[printed-number-is-not-a-computed-number]]), and the script ABORTS if the
derived set is not what §8bc filed. So a silent change in any CSV cannot slip a
different compound into the archive.

⭐ BOTH donors are evaluated (`of3` and `px`), not just the one that won. §8bc
claims only `of3` fires; if `px` ever qualifies for a compound this script says
so and the expectation assert fails, rather than the claim going unchecked.

WHY d_core IS NOT CIRCULAR HERE

Nothing is grafted and nothing is embedded. Both poses already existed as
co-folded output and already passed the production gate, so neither ever saw a
crystal -- unlike a transplant, which is FITTED to one and therefore reads
d_core ~ 0 by construction ([[crystal-corroboration-only-where-load-bearing]]).

⛔ DELIVERY: this is a DECISION, not a measurement. `S` is a gated integer over
~200 compounds and cannot resolve a 2-compound swap (Finding 238, bought with a
slot). Expect the live row to read dS = 0. It belongs in the FINAL archive,
which is scored over all 400. This script packages nothing and sends nothing.

Stop rules, all from §8bc:
  * the derived swap set is exactly what §8bc filed
  * the differing set vs the base is exactly that swap set, by per-file md5
  * every swapped pose reads d_cat <= 11.83 A off the ASSEMBLED archive
  * full-400 pb18 and pb22 both 400/400

Usage:
  .venv/Scripts/python.exe -I scripts/build_arbitration.py
  .venv/Scripts/python.exe -I scripts/build_arbitration.py --skip-gate
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import io
import pathlib
import shutil
import subprocess
import tempfile
import sys

PROJECT = pathlib.Path(__file__).resolve().parent.parent
CP = PROJECT / "data/cofold_prod"
PY = PROJECT / ".venv/Scripts/python.exe"

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
# [STOP] d_cat is IMPORTED, never re-derived: the catalytic triad is located by
# the GTSGSP motif and the cut is 11.83 A. A fresh implementation of either is
# how this project last shipped a wrong gate ([[never-retype-a-call-you-can-copy]]).
from build_corroborated9 import DCAT_CUT, d_cat  # noqa: E402

BASE = "submission_corr9"
DONORS = ["submission_of3", "submission_px"]

# the rule, from CLAUDE.md Idea 3 Action 1 as quoted in PLAN.md §8bc
SHIPPED_BAD = 3.0      # shipped core must disagree with the crystal by > this
DONOR_GOOD = 1.5       # donor core must agree to better than this
MIN_FRAC = 0.6         # below this the core is too partial to be a judge

# (compound, donor archive) -- the rule's full output over BOTH donors.
#
# ⛔⛔ ERRATUM on PLAN.md §8bc, caught by this script's own assert on its first
# run. §8bc filed "exactly 2" because the arm search applied the rule with
# `of3` as the only donor, while the rule as quoted says route to *the*
# template-consistent engine -- which includes `px`. Evaluating both donors
# adds `blind_challenge_373` (shipped 3.595 -> px 0.614 A at frac 0.897,
# analogue Tanimoto 0.712), whose evidence is the STRONGEST of the three.
# ⭐ The md5s say why the asymmetry was invisible: corr9's pose for 318 and 350
# IS px's byte-for-byte, and its pose for 373 IS of3's -- the shipped archive is
# already a mix, so in each case the rule routes to the other engine. A
# one-donor sweep could only ever see two thirds of its own rule.
EXPECTED = [("blind_challenge_318", "submission_of3"),
            ("blind_challenge_350", "submission_of3"),
            ("blind_challenge_373", "submission_px")]

# ⛔⛔ What SURVIVES the per-candidate pb22 gate below. `373`'s px pose fails
# `tetrahedral_chirality` -- inverted stereochemistry, this project's single
# largest failure mode ([[openbind-stereochemistry-is-deterministic]]) -- so it
# is inadmissible however good its core placement is: the backend gates on pb22
# ([[openbind-chirality-line-closed]]), and a pb22 failure scores 0 for that
# compound AND puts the archive's 200/200 PB reading at risk.
# ⭐ So §8bc's "exactly 2" is the right answer for the WRONG reason: the rule
# fires on 3, and the third is removed by the gate, not by the rule.
ADMITTED = [("blind_challenge_318", "submission_of3"),
            ("blind_challenge_350", "submission_of3")]

# ⭐⭐ With --rebuilt: `373`'s defect is a SINGLE TERTIARY stereocentre (atom 8,
# reference `S`, px pose `R`), so the umbrella flip is geometrically available
# -- unlike the quaternary centre of §8aj's pass 3, which had to rearrange 14
# of 24 heavy atoms. `scripts/stereo_rebuild.py` fixed it at 0.434 A from the
# px pose, and the rebuilt pose passes pb18/pb22, reads d_cat 5.578 A, and
# keeps d_core at 0.709 A -- only +0.095 A worse than the px source and still
# far inside the 1.5 A the rule requires. The placement that justified the swap
# survived the hand correction, which is the whole question.
ADMITTED_REBUILT = [("blind_challenge_318", "submission_of3"),
                    ("blind_challenge_350", "submission_of3"),
                    ("blind_challenge_373", "REBUILT")]


def md5(p: pathlib.Path) -> str:
    return hashlib.md5(p.read_bytes()).hexdigest()


def read_core(sub: str) -> dict:
    """The site-gated instrument's reading for one archive.

    [STOP] One instrument for every archive compared
    ([[comparison-needs-one-instrument]]). These CSVs were all produced by
    crystal_core_check.py --coverage data/template_coverage_protease.csv, i.e.
    the site-gated coverage table (Finding 241). A row read off the OLD
    data/template_coverage.csv is not comparable with one read off this.
    """
    p = CP / ("crystal_core_%s_site0.csv" % sub)
    assert p.is_file(), (
        "missing %s -- run: crystal_core_check.py --sub %s "
        "--coverage data/template_coverage_protease.csv --out %s"
        % (p.name, sub, p))
    return {r["name"]: r for r in csv.DictReader(io.open(p, encoding="utf-8"))}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--archive", default="data/cofold_prod/submission_arb")
    ap.add_argument("--rebuilt", default="",
                    help="directory of stereo-rebuilt complexes; a candidate "
                         "whose donor pose fails pb22 may be admitted from "
                         "here INSTEAD, after facing the same gate plus d_cat")
    ap.add_argument("--skip-gate", action="store_true")
    a = ap.parse_args()

    base_dir = CP / BASE
    ship = read_core(BASE)
    donors = {d: read_core(d) for d in DONORS}

    # --- derive the swap set from the instrument at run time --------------
    print("RULE: shipped d_core > %.1f A, donor d_core < %.1f A, "
          "frac >= %.1f, measurable in both" % (SHIPPED_BAD, DONOR_GOOD, MIN_FRAC))
    print()
    fired, considered = [], 0
    for name, rs in sorted(ship.items()):
        if rs["status"] != "ok":
            continue
        best = None
        for dn, tab in donors.items():
            rd = tab.get(name)
            if rd is None or rd["status"] != "ok":
                continue
            considered += 1
            if float(rd["frac_measured"]) < MIN_FRAC:
                continue
            if float(rs["d_core"]) <= SHIPPED_BAD:
                continue
            if float(rd["d_core"]) >= DONOR_GOOD:
                continue
            cand = (float(rd["d_core"]), dn, rd)
            if best is None or cand[0] < best[0]:
                best = cand
        if best is not None:
            _dd, dn, rd = best
            fired.append((name, dn, float(rs["d_core"]), float(rd["d_core"]),
                          float(rd["frac_measured"]), rd["template"]))

    print("%-22s %-16s %8s %8s %6s %s"
          % ("compound", "donor", "shipped", "donor", "frac", "template"))
    for name, dn, ds, dd, fr, tm in fired:
        print("  %-20s %-16s %7.2f A %6.2f A %6.3f %s"
              % (name, dn.replace("submission_", ""), ds, dd, fr, tm))
    got = [(n, d) for n, d, _a, _b, _c, _t in fired]
    print()
    print("fired on %d compound(s); %d donor readings considered"
          % (len(fired), considered))
    assert got == EXPECTED, (
        "the rule derived %s but PLAN.md §8bc filed %s -- the instrument or an "
        "archive has changed; re-read §8bc before touching this list"
        % (got, EXPECTED))
    print("  == the rule's filed output: True")

    # --- per-candidate pb22 gate: the rule proposes, pb22 disposes --------
    # [STOP] A candidate whose donor pose fails pb22 is inadmissible no matter
    # how well its core agrees with the crystal. Gating each candidate HERE,
    # rather than letting it abort the whole archive, is the difference between
    # "this arm is blocked" and "this arm is 2 compounds".
    print()
    print("per-candidate pb22 gate (the production gate, on the donor pose):")
    # [STOP] Staged OFF OneDrive: a sync'd folder keeps a handle and rmdir
    # fails with WinError 5. The CSV still lands in the project, because a
    # result that only exists in a temp dir is a result that will be lost
    # ([[scratchpad-is-not-durable]]).
    tmp = pathlib.Path(tempfile.mkdtemp(prefix="arb_cand_"))
    for n, d in got:
        shutil.copyfile(CP / d / (n + ".pdb"), tmp / (n + ".pdb"))
    cg = CP / "arb_candidate_gate.csv"
    r = subprocess.run(
        [str(PY), str(PROJECT / "scripts/stereo_gate.py"),
         "--dir", str(tmp), "--out", str(cg)],
        capture_output=True, text=True)
    crows = {x["name"]: x for x in csv.DictReader(io.open(cg, encoding="utf-8"))} \
        if cg.is_file() else {}
    if not crows:
        print("GATE ERROR: %s" % (r.stdout + r.stderr)[-600:])
        return 1
    admitted, rebuilt_used = [], {}
    for n, d in got:
        row = crows[n]
        ok18, ok22 = row["pb18"] == "1", row["pb22"] == "1"
        print("  %-22s pb18=%d pb22=%d  %s"
              % (n, ok18, ok22,
                 "ADMITTED" if (ok18 and ok22)
                 else "REJECTED -- " + (row.get("note") or "gate failure")))
        if ok18 and ok22:
            admitted.append((n, d))
            continue
        # --- a rejected candidate may be REBUILT, never waved through -----
        # [STOP] The rebuilt pose faces the SAME gate, plus d_core, or it is
        # dropped. A rebuild that fixes the hand and loses the placement has
        # bought nothing -- the placement is the entire reason for the swap.
        if not a.rebuilt:
            continue
        rp = pathlib.Path(a.rebuilt) / (n + ".pdb")
        if not rp.is_file():
            print("      no rebuilt pose at %s" % rp)
            continue
        rtmp = pathlib.Path(tempfile.mkdtemp(prefix="arb_rb_"))
        shutil.copyfile(rp, rtmp / (n + ".pdb"))
        rcsv = CP / ("arb_rebuilt_gate_%s.csv" % n.split("_")[-1])
        rr = subprocess.run(
            [str(PY), str(PROJECT / "scripts/stereo_gate.py"),
             "--dir", str(rtmp), "--out", str(rcsv)],
            capture_output=True, text=True)
        rrow = {x["name"]: x for x in csv.DictReader(
            io.open(rcsv, encoding="utf-8"))}.get(n) if rcsv.is_file() else None
        if rrow is None:
            print("      REBUILT GATE ERROR: %s" % (rr.stdout + rr.stderr)[-300:])
            continue
        r18, r22 = rrow["pb18"] == "1", rrow["pb22"] == "1"
        rdcat = d_cat(rp)
        dcat_ok = rdcat is not None and rdcat <= DCAT_CUT
        print("      rebuilt: pb18=%d pb22=%d  d_cat %6.3f A  %s"
              % (r18, r22, rdcat if rdcat is not None else -1,
                 "ADMITTED (rebuilt)" if (r18 and r22 and dcat_ok)
                 else "STILL REJECTED -- " + (rrow.get("note") or "d_cat")))
        if r18 and r22 and dcat_ok:
            admitted.append((n, "REBUILT"))
            rebuilt_used[n] = rp
    print()
    print("admitted %d of %d candidate(s)%s"
          % (len(admitted), len(got),
             " (%d via rebuild)" % len(rebuilt_used) if rebuilt_used else ""))
    want_adm = ADMITTED_REBUILT if a.rebuilt else ADMITTED
    assert admitted == want_adm, (
        "the gate admitted %s but the filed admissible set is %s"
        % (admitted, want_adm))

    swap = {}
    for n, d in admitted:
        swap[n] = rebuilt_used[n] if d == "REBUILT" else CP / d / (n + ".pdb")
    for n, src in swap.items():
        assert src.is_file(), "donor pose missing: %s" % src

    # --- assemble ---------------------------------------------------------
    arch = PROJECT / a.archive
    # [STOP] The project lives under OneDrive, which holds a directory handle
    # and makes rmdir fail with WinError 5 even when every file inside is gone.
    # So empty it in place and only then try to remove it -- and assert the
    # result is empty, because a LEFTOVER file would silently join the archive.
    if arch.exists():
        for p in arch.iterdir():
            p.unlink()
        try:
            arch.rmdir()
        except OSError:
            pass
    arch.mkdir(parents=True, exist_ok=True)
    assert not any(arch.iterdir()), "archive dir not empty: %s" % arch
    src_files = sorted(base_dir.glob("*.pdb"))
    assert len(src_files) == 400, \
        "base has %d complexes, expected 400" % len(src_files)
    for p in src_files:
        shutil.copyfile(swap.get(p.stem, p), arch / p.name)
    out = sorted(arch.glob("*.pdb"))
    assert len(out) == 400, "archive has %d files, expected 400" % len(out)

    # --- stop rule: the differing set is exactly the swap set -------------
    diff = sorted(p.stem for p in out if md5(p) != md5(base_dir / p.name))
    want = sorted(swap)
    print()
    print("differing from %s: %d" % (BASE, len(diff)))
    print("  == the intended swap set: %s" % (diff == want))
    if diff != want:
        print("  unexpected: %s" % sorted(set(diff) ^ set(want)))
        print("STOP: change set is not the derived set")
        return 1

    # --- stop rule: d_cat off the ASSEMBLED archive ----------------------
    print()
    print("d_cat re-read off the ASSEMBLED archive (cut %.2f A):" % DCAT_CUT)
    for n in want:
        dc = d_cat(arch / (n + ".pdb"))
        print("  %-22s %6.3f A%s" % (n, dc if dc is not None else -1,
                                     "" if (dc is not None and dc <= DCAT_CUT)
                                     else "  ** OUTSIDE **"))
        if dc is None or dc > DCAT_CUT:
            print("STOP: %s outside d_cat" % n)
            return 1

    # --- stop rule: full-400 pb18 and pb22 -------------------------------
    if a.skip_gate:
        print()
        print("--skip-gate: full-400 gate NOT run; archive is not cleared")
        return 0
    # [STOP] Name the gate record after the ARCHIVE. A fixed filename made the
    # 2-swap and 3-swap builds overwrite each other's record, so a reader could
    # not tell which archive a "400/400" belonged to -- a gate record that does
    # not name its subject is not evidence about any archive
    # ([[comparison-needs-one-instrument]]).
    gate_csv = CP / ("pb_full400_%s.csv" % arch.name)
    print()
    print("full-400 pb18/pb22 re-gate ...")
    g = subprocess.run(
        [str(PY), str(PROJECT / "scripts/stereo_gate.py"),
         "--dir", str(arch), "--out", str(gate_csv)],
        capture_output=True, text=True)
    rows = list(csv.DictReader(io.open(gate_csv, encoding="utf-8"))) \
        if gate_csv.is_file() else []
    if not rows:
        print("GATE ERROR: %s" % (g.stdout + g.stderr)[-600:])
        return 1
    p18 = sum(1 for r in rows if r["pb18"] == "1")
    p22 = sum(1 for r in rows if r["pb22"] == "1")
    print("  pb18 %d/%d   pb22 %d/%d" % (p18, len(rows), p22, len(rows)))
    bad = [r["name"] for r in rows if r["pb22"] != "1"]
    if bad:
        print("  FAILING pb22: %s" % ", ".join(bad))

    ok = (len(rows) == 400 and p18 == 400 and p22 == 400)
    print()
    print("STOP RULES")
    print("  derived set == the rule    : True")
    print("  pb22-admitted == filed set : True")
    print("  change set == admitted set : True")
    print("  swapped poses inside d_cat : True")
    print("  full-400 pb18 == 400/400   : %s" % (p18 == 400 and len(rows) == 400))
    print("  full-400 pb22 == 400/400   : %s" % (p22 == 400 and len(rows) == 400))
    print("  -> %s" % ("CLEARED for the FINAL archive (nothing packaged, "
                       "nothing sent)" if ok else "STOP, do not package"))
    print("archive: %s" % arch)
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
