"""Paired test of the templates-on/off GATE outcome over the same 400 compounds.

Reference-free and genuinely paired: identical compounds, identical seed, one
knob. So the right test is McNemar on the discordant pairs, not a comparison of
two marginal percentages -- the marginals hide how many compounds actually
changed state. Exact binomial, no scipy in this venv.

  python scripts/tmpl_gate_paired.py
"""
from __future__ import annotations

import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from gate_rate import per_compound  # noqa: E402

OUT = pathlib.Path("data/cofold_prod")


def logcomb(n: int, k: int) -> float:
    import math
    return (math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1))


def binom_two_sided(b: int, c: int) -> float:
    """Exact McNemar: P(|X - n/2| >= |b - n/2|) with X ~ Bin(n, 0.5), n = b+c."""
    import math
    n = b + c
    if n == 0:
        return 1.0
    obs = abs(b - n / 2)
    p = 0.0
    for k in range(n + 1):
        if abs(k - n / 2) >= obs - 1e-12:
            p += math.exp(logcomb(n, k) - n * math.log(2))
    return min(1.0, p)


def main() -> int:
    off = per_compound(OUT / "of3_400_dcat.csv", OUT / "of3_400_pb.csv")
    on = per_compound(OUT / "of3tmpl_dcat.csv", OUT / "of3tmpl_pb.csv")
    names = sorted(set(off) & set(on))
    assert len(names) == 400, len(names)

    a = b = c = d = 0           # off-adm/on-adm, off-adm/on-inadm, ...
    flipped_off_only, flipped_on_only = [], []
    for nm in names:
        o = bool(off[nm]["both"])
        t = bool(on[nm]["both"])
        if o and t:
            a += 1
        elif o and not t:
            b += 1
            flipped_off_only.append(nm)
        elif t and not o:
            c += 1
            flipped_on_only.append(nm)
        else:
            d += 1

    print("PER-COMPOUND ADMISSIBILITY, paired over 400 compounds")
    print("  both admissible      %3d" % a)
    print("  OFF only (on broke)  %3d   <- templates COST these" % b)
    print("  ON only  (on fixed)  %3d   <- templates GAINED these" % c)
    print("  neither              %3d" % d)
    print("  marginals: off %d/400 = %.1f%%   on %d/400 = %.1f%%   delta %+.2f pp"
          % (a + b, 100 * (a + b) / 400, a + c, 100 * (a + c) / 400,
             100 * (c - b) / 400))
    print("  discordant %d, exact McNemar two-sided p = %.4f"
          % (b + c, binom_two_sided(b, c)))
    if b + c:
        print("  net direction: %s" % ("templates WORSE" if b > c else
                                       "templates BETTER" if c > b else "tie"))

    # Per-sample pass count per compound: a finer, still paired, read.
    worse = sum(1 for nm in names if on[nm]["both"] < off[nm]["both"])
    better = sum(1 for nm in names if on[nm]["both"] > off[nm]["both"])
    same = 400 - worse - better
    tot_off = sum(off[nm]["both"] for nm in names)
    tot_on = sum(on[nm]["both"] for nm in names)
    print("\nPER-SAMPLE pb22 passes per compound (0-10), paired")
    print("  compounds with FEWER passing samples on: %d" % worse)
    print("  compounds with MORE  passing samples on: %d" % better)
    print("  unchanged: %d" % same)
    print("  total passing samples  off %d / 4000 = %.1f%%   on %d / 4000 = %.1f%%"
          % (tot_off, 100 * tot_off / 4000, tot_on, 100 * tot_on / 4000))
    print("  sign test on the %d changed compounds: exact p = %.4f"
          % (worse + better, binom_two_sided(worse, better)))
    if flipped_off_only:
        print("\nbroken by templates (%d): %s" % (b, flipped_off_only[:12]))
    if flipped_on_only:
        print("fixed by templates  (%d): %s" % (c, flipped_on_only[:12]))
    return 0


raise SystemExit(main())
