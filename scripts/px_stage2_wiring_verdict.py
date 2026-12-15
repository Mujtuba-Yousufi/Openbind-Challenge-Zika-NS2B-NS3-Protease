"""Apply the wiring decision of PREREG_px_b2_group_swap.md section 7.3 LITERALLY.

`px_stage2_wiring.py` prints the numbers and writes `data/px_constraint/px_stage2_wiring.csv`; this reads that
CSV (and the B2 arm's run summary) and returns the verdict the prereg fixed BEFORE any constrained pose
existed, so the rule is applied as written and not by eye. Created 2026-12-11 ~16:57 UTC (clock read), before
either arm's poses were converted or opened.

  up = compounds with B2@4 > B0@4, dn = compounds with B2@4 < B0@4  (top-ranked pose of each arm)

  PASS            mean B2@4 > mean B0@4  AND  up > dn                                  -> exit 0
  WIRING FAULT    B2 equals B0 on ALL compounds at BOTH cuts (4.0 and 6.0 A),
                  OR the B2 run summary has QUERIES_WITH_POCKET != 33,
                  OR  mean B2@4 <= mean B0@4  AND  up <= dn                            -> exit 1
  AMBIGUOUS       anything else (the mean and the counts disagree)                     -> exit 2

On a fault: STOP, find it before any null or result is written down, build nothing from these poses.
On AMBIGUOUS: read the per-compound rows, write down what they show, tell the user, and do not build a payload
without saying so. A pass is a wiring statement only; it says nothing about accuracy.

Usage:
  .venv/Scripts/python.exe -I scripts/px_stage2_wiring_verdict.py
"""
import csv
import io
import pathlib
import re
import sys

PROJECT = pathlib.Path(__file__).resolve().parent.parent
WIRING = PROJECT / "data/px_constraint/px_stage2_wiring.csv"
B2_SUMMARY = PROJECT / "data/px_constraint/out_stage2_B2/summary.txt"
N_EXPECT = 33


def main() -> int:
    rows = list(csv.DictReader(io.open(WIRING, encoding="utf-8")))
    n = len(rows)
    if n != N_EXPECT:
        print("ABORT: the wiring table has %d rows, the run set is %d" % (n, N_EXPECT))
        return 3
    f = lambda k: [float(r[k]) for r in rows]  # noqa: E731
    b2_4, b0_4, b2_6, b0_6 = f("b2_c4"), f("b0_c4"), f("b2_c6"), f("b0_c6")
    mean = lambda v: sum(v) / len(v)  # noqa: E731
    up = sum(1 for a, b in zip(b2_4, b0_4) if a > b)
    dn = sum(1 for a, b in zip(b2_4, b0_4) if a < b)
    eq4 = sum(1 for a, b in zip(b2_4, b0_4) if a == b)
    equal_all = all(a == b for a, b in zip(b2_4, b0_4)) and all(a == b for a, b in zip(b2_6, b0_6))
    text = B2_SUMMARY.read_text("utf-8", errors="replace")
    m = re.search(r"QUERIES_WITH_POCKET=(\d+)", text)
    if not m:
        print("ABORT: no QUERIES_WITH_POCKET in %s" % B2_SUMMARY)
        return 3
    qwp = int(m.group(1))
    print("compounds %d | B2 run summary QUERIES_WITH_POCKET=%d" % (n, qwp))
    print("mean @4.0 A  B2 %.4f  B0 %.4f  (B2 - B0 = %+.4f)" % (mean(b2_4), mean(b0_4), mean(b2_4) - mean(b0_4)))
    print("mean @6.0 A  B2 %.4f  B0 %.4f" % (mean(b2_6), mean(b0_6)))
    print("B2 vs B0 at 4.0 A: up %d  down %d  equal %d  of %d" % (up, dn, eq4, n))
    print("B2 equals B0 on ALL compounds at BOTH cuts: %s" % equal_all)
    fault = equal_all or qwp != N_EXPECT or (mean(b2_4) <= mean(b0_4) and up <= dn)
    passed = mean(b2_4) > mean(b0_4) and up > dn
    if fault:
        print("VERDICT: WIRING FAULT -- STOP; build nothing from these poses")
        return 1
    if passed:
        print("VERDICT: PASS (a wiring statement only; nothing about accuracy)")
        return 0
    print("VERDICT: AMBIGUOUS -- read the per-compound rows, tell the user, do not build a payload without saying so")
    return 2


if __name__ == "__main__":
    sys.exit(main())
