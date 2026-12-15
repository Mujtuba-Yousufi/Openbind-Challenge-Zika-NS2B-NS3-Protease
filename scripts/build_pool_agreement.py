"""Build the POOL-AGREEMENT archives (Group D of PREREG_px_b2_group_swap.md, section 8).

THE RULE (filed before any D archive exists or any board row for it; nothing here may widen it)

    Base = the live archive's core table (`submission_arb3` or `submission_arb4`).
    Candidates: compounds whose base pose reads d_core >= 2.0 A at frac_measured >= 0.6,
    EXCLUDING Group A's five (098 244 331 335 354) by name on any base.
    Pool = every GATED sample (d_cat <= 11.83 A and pb22, from the production tables) of both
    engines (of3 samples 1..10, px samples 0..9), each read by crystal_core_check.py on the
    SAME template as the base reading.  A sample AGREES at frac_measured >= 0.6 and d_core
    < 1.5 A.  Route to the agreeing sample with the lowest d_core (ties: higher ranking_score,
    then engine, then sample).  The chosen file is copied RAW: the production archives are byte
    copies of the raw selected files, so this is the production convention.

⭐ The set is DERIVED at run time and the script ABORTS unless it is exactly EXPECTED
([[printed-number-is-not-a-computed-number]]). Nothing is grafted, embedded or rebuilt.
Measurement is imported from `pool_agreement_scan.py` (one piece of code), whose
reconciliation (gated samples found == poses read) and self-check (production picks re-read
identically from the pool) run on every build.

⛔ DELIVERY: a group swap read as ONE integer on the live board. It is a TEST of a rule, not a
decision for the final. Choosing a sample BY the instrument is selection by the instrument:
the board is the only judge. This script packages and sends nothing.

Usage:
  .venv/Scripts/python.exe -I scripts/build_pool_agreement.py --base submission_arb3
  .venv/Scripts/python.exe -I scripts/build_pool_agreement.py --base submission_arb4
  add --skip-gate --no-package for a dry run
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
import pool_agreement_scan as S  # noqa: E402
from b2_group_swap import BASES, content_digest, fresh_dir, md5, need_base  # noqa: E402
from build_corroborated9 import DCAT_CUT, d_cat  # noqa: E402

A_FIVE = ["blind_challenge_%s" % n for n in "098 244 331 335 354".split()]
N_CAND = 40       # 45 condemned on arb3 less Group A's five; the same 40 on arb4
EXPECTED = [("blind_challenge_027", "of3", 7), ("blind_challenge_029", "of3", 8),
            ("blind_challenge_043", "of3", 5), ("blind_challenge_045", "of3", 7),
            ("blind_challenge_087", "px", 6), ("blind_challenge_091", "px", 4),
            ("blind_challenge_095", "of3", 9), ("blind_challenge_137", "px", 4),
            ("blind_challenge_147", "of3", 10), ("blind_challenge_362", "of3", 8)]
OUT = {"submission_arb3": ("submission_arb3_poolD", "openbind_bc1_arb3_poolD.zip"),
       "submission_arb4": ("submission_arb4_poolD", "openbind_bc1_arb4_poolD.zip")}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--base", required=True, choices=sorted(BASES))
    ap.add_argument("--skip-gate", action="store_true")
    ap.add_argument("--no-package", action="store_true")
    a = ap.parse_args()
    out_name, zip_name = OUT[a.base]

    base = need_base(a.base)
    ship = S.read_ship(a.base)
    cand = S.candidates(ship, exclude=A_FIVE)
    print("RULE: base %s d_core >= %.1f at frac >= %.1f, A's five excluded -> %d candidates"
          % (a.base, S.SHIPPED_LO, S.FRAC, len(cand)))
    assert len(cand) == N_CAND, "expected %d candidates on %s, derived %d" % (
        N_CAND, a.base, len(cand))
    pools = S.gated_pool(cand)
    rows = S.measure(pools, ship)
    print("readings made: %d == gated samples found (reconciled); self-check: %d production "
          "picks re-read identically" % (len(rows), S.selfcheck(rows)))

    fired = []
    for n in cand:
        mine = [r for r in rows if r["name"] == n]
        ag = S.agreeing(mine)
        if ag:
            fired.append((n, S.best_of(ag), len(ag), len(mine)))
    print("\n%-22s %4s %8s %-4s %3s %8s %6s %6s %s" % (
        "compound", "tier", "base", "eng", "smp", "pool", "frac", "agree", "template"))
    for n, b, na, ng in fired:
        ds = float(ship[n]["d_core"])
        print("  %-20s %4s %7.2f A %-4s %3d %6.2f A %6.3f %3d/%-3d %s"
              % (n, "T1" if ds >= 3.0 else "T2", ds, b["engine"], b["sample"], b["d_core"],
                 b["frac"], na, ng, b["template"]))
    got = [(n, b["engine"], b["sample"]) for n, b, _na, _ng in fired]
    print("\nfired on %d compound(s)" % len(fired))
    assert got == EXPECTED, (
        "the rule derived %s but the prereg filed %s -- the instrument or an archive changed; "
        "re-read the prereg before touching this list" % (got, EXPECTED))
    print("  == the rule's filed output: True")

    # --- per-candidate pb22 gate: the rule proposes, pb22 disposes ---------------
    tmp = pathlib.Path(tempfile.mkdtemp(prefix="poolD_cand_"))
    for n, b, _na, _ng in fired:
        shutil.copyfile(b["pdb"], tmp / (n + ".pdb"))
    cg = CP / "poolD_candidate_gate.csv"
    r = subprocess.run([str(PY), str(PROJECT / "scripts/stereo_gate.py"),
                        "--dir", str(tmp), "--out", str(cg)], capture_output=True, text=True)
    crows = {x["name"]: x for x in csv.DictReader(io.open(cg, encoding="utf-8"))} \
        if cg.is_file() else {}
    if not crows:
        print("GATE ERROR: %s" % (r.stdout + r.stderr)[-600:])
        return 1
    print("\nper-candidate pb18/pb22 on the chosen pool pose:")
    for n, _b, _na, _ng in fired:
        row = crows[n]
        ok = row["pb18"] == "1" and row["pb22"] == "1"
        print("  %-22s pb18=%s pb22=%s  %s" % (n, row["pb18"], row["pb22"],
                                               "ADMITTED" if ok else "REJECTED -- "
                                               + (row.get("note") or "")))
        if not ok:
            print("STOP: a filed candidate is inadmissible; the payload would change")
            return 1
    shutil.rmtree(tmp, ignore_errors=True)

    # --- assemble ------------------------------------------------------------
    arch = CP / out_name
    fresh_dir(arch)
    swap = {n: pathlib.Path(b["pdb"]) for n, b, _na, _ng in fired}
    for p in sorted(base.glob("*.pdb")):
        shutil.copyfile(swap.get(p.stem, p), arch / p.name)
    out = sorted(arch.glob("*.pdb"))
    assert len(out) == 400, "archive has %d files" % len(out)
    diff = sorted(p.stem for p in out if md5(p) != md5(base / p.name))
    want = sorted(swap)
    print("\ndiffering from %s: %d  == the swap set: %s" % (a.base, len(diff), diff == want))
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
    with io.open(CP / (out_name + "_manifest.csv"), "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["name", "tier", "base_d_core", "engine", "sample", "pick_d_core", "frac",
                    "template", "n_agree", "n_gated", "pick_pdb", "md5_before", "md5_after"])
        for n, b, na, ng in fired:
            ds = float(ship[n]["d_core"])
            w.writerow([n, "T1" if ds >= 3.0 else "T2", ship[n]["d_core"], b["engine"],
                        b["sample"], "%.3f" % b["d_core"], "%.3f" % b["frac"], b["template"],
                        na, ng, b["pdb"], md5(base / (n + ".pdb")), md5(arch / (n + ".pdb"))])
    if a.skip_gate:
        print("\n--skip-gate: full-400 pb gate NOT run; archive is not cleared")
        return 0

    gate_csv = CP / ("pb_full400_%s.csv" % out_name)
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
    print("  candidates == %d, gated pool reconciled, self-check passed : True" % N_CAND)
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
                        "--sub", out_name, "--zip", zip_name], capture_output=True, text=True)
    print((r.stdout + r.stderr)[-700:])
    if r.returncode:
        print("  -> STOP, packaging failed")
        return 1
    z = CP / zip_name
    print("zip %s  md5 %s  %d bytes" % (z.name, md5(z), z.stat().st_size))
    print("content digest %s" % content_digest(arch))
    print("  -> CLEARED (packaged, NOT sent; a send needs the user's go-ahead)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
