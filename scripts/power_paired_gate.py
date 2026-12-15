"""Exact power for a PAIRED on/off test of a gated binary outcome.

Written BEFORE choosing an n, not after ([[sample-size-does-not-buy-resolution]]).

The outcome per compound is the challenge's own gate: pass iff BiSyRMSD < 1.5 A
and lDDT-PLI > 0.8 and PoseBusters-22. Both arms see the same compound, so the
test is McNemar's -- which uses ONLY the discordant pairs. That is the whole
story of its power: concordant compounds carry no information however many of
them there are.

Parametrisation. Let
    p_disc = P(the two arms disagree on a compound)
    q      = P(on wins | the pair is discordant)
then the true effect in pass-rate points is
    delta  = p_disc * (2q - 1).
Divergence cuts BOTH ways, and the table below shows which way wins. It raises
the ceiling on what delta is even possible (delta <= p_disc, reached only at
q = 1), so a knob that changes nothing can never show a large effect. But at a
FIXED delta it HURTS: more discordant pairs splitting nearer 50/50 is more coin-
flipping to see through, so the minimum detectable effect RISES with p_disc.
Divergence is a precondition for a large effect, not a discount on measuring it.

Exact, no scipy: enumerate the discordant count n_d ~ Binomial(n, p_disc), then
the exact two-sided binomial test on n_d pairs.
"""
from __future__ import annotations

import math

ALPHA = 0.05


def logcomb(n: int, k: int) -> float:
    return math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)


def binom_pmf(n: int, k: int, p: float) -> float:
    if p <= 0.0:
        return 1.0 if k == 0 else 0.0
    if p >= 1.0:
        return 1.0 if k == n else 0.0
    return math.exp(logcomb(n, k) + k * math.log(p) + (n - k) * math.log1p(-p))


def rejects(n_d: int, k: int) -> bool:
    """Exact two-sided binomial test at p=0.5 on n_d discordant pairs."""
    if n_d == 0:
        return False
    obs = binom_pmf(n_d, k, 0.5)
    tail = sum(
        binom_pmf(n_d, i, 0.5)
        for i in range(n_d + 1)
        if binom_pmf(n_d, i, 0.5) <= obs * (1 + 1e-12)
    )
    return tail <= ALPHA


# which (n_d, k) reject -- cached, since it is reused across every cell
_REJ: dict[int, set[int]] = {}


def rej_set(n_d: int) -> set[int]:
    if n_d not in _REJ:
        _REJ[n_d] = {k for k in range(n_d + 1) if rejects(n_d, k)}
    return _REJ[n_d]


def power(n: int, p_disc: float, delta: float) -> float:
    """Power to reject no-difference, for a true effect of `delta` (fraction)."""
    if p_disc <= 0:
        return 0.0
    q = 0.5 + delta / (2 * p_disc)
    if not (0.0 <= q <= 1.0):
        return float("nan")  # this delta is impossible at this divergence
    tot = 0.0
    for n_d in range(n + 1):
        w = binom_pmf(n, n_d, p_disc)
        if w < 1e-12:
            continue
        ok = rej_set(n_d)
        tot += w * sum(binom_pmf(n_d, k, q) for k in ok)
    return tot


def mde(n: int, p_disc: float, target: float = 0.80) -> float | None:
    """Smallest delta (in pp) reaching `target` power; None if unreachable."""
    lo, hi = 0.0, p_disc  # delta cannot exceed p_disc (that is q = 1)
    if power(n, p_disc, hi) < target:
        return None
    for _ in range(40):
        mid = (lo + hi) / 2
        if power(n, p_disc, mid) >= target:
            hi = mid
        else:
            lo = mid
    return hi * 100


NS = [23, 40, 60, 109, 200, 400]
DISC = [0.15, 0.30, 0.45, 0.60]

print("Exact paired (McNemar) power, alpha=%.2f two-sided\n" % ALPHA)
print("MINIMUM DETECTABLE EFFECT at 80%% power, in pass-rate points")
print("  (rows: n compounds; cols: P(arms disagree on a compound))")
print("      n |" + "".join("  disc=%.2f" % d for d in DISC))
print("  ------+" + "----------" * len(DISC))
for n in NS:
    cells = []
    for d in DISC:
        m = mde(n, d)
        cells.append("       --" if m is None else "   %+5.1f " % m)
    print("  %5d |" % n + "".join(cells))

print("\nPOWER at a few candidate true effects (disc=0.45, the regime we measured)")
print("      n |" + "".join("  +%2dpp" % e for e in (3, 5, 10, 15, 20)))
print("  ------+" + "-------" * 5)
for n in NS:
    row = []
    for e in (3, 5, 10, 15, 20):
        p = power(n, 0.45, e / 100)
        row.append("   n/a" if p != p else " %5.0f%%" % (100 * p))
    print("  %5d |" % n + "".join(row))

print(
    "\nRead this as a budget, not a promise: the only ZIKV structures genuinely\n"
    "held out from of3-ob (after its 2025-06-30 cutoff) number 15, and of3-ob\n"
    "scores 1/15 on them against 60.0% on the blinded 400 -- a floor, so no\n"
    "paired test there can resolve a gain in either direction at any n."
)

# ---------------------------------------------------------------------------
# The leaderboard as the instrument.
# The board reports only the COUNT out of 200, not which compounds passed, so
# McNemar is unavailable -- but the two arms still see the same 200 compounds,
# so the pairing survives in the variance. Each compound contributes +1 with
# probability p_disc*q, -1 with p_disc*(1-q), else 0, giving
#     Var(delta_hat) = (p_disc - delta^2) / n
# which is far tighter than treating the two scores as independent samples.
print("\n\nTHE BOARD AS THE INSTRUMENT (one slot, same 200 compounds, counts only)")
print("  SD of the observed board delta, in pass-rate points:")
print("     n_scored |" + "".join("  disc=%.2f" % d for d in DISC))
print("     ---------+" + "----------" * len(DISC))
for n in (200, 400):
    print(
        "     %8d |" % n
        + "".join("    %5.2f " % (100 * math.sqrt(d / n)) for d in DISC)
    )
print(
    "\n  So one slot against our scored 143/200 resolves a board move of roughly\n"
    "  +-10 pp at 2 SD. A real +3 to +5 pp would be invisible; a +15 pp would not.\n"
    "  That is the whole decision: this knob is worth a slot only if we think it\n"
    "  can move the board by more than ten points."
)
