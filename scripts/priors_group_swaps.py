"""Planning priors for the group swaps (PREREG_px_b2_group_swap.md sections 5 and 8), computed
by code so the prereg quotes numbers that came from code.

Each swapped compound that lands in the SCORED half moves S by +1 (shipped wrong, new pose right),
-1 (shipped right, new pose wrong) or 0. A compound is in the scored half with probability
`share` (the live board scores ~200 of 400; the K1 group read 39 of 85 = 0.46). Outcomes are
treated as independent, which overstates the spread when compounds share a template.

These are PLANNING values with wide error bars: P(new right) has no direct calibration for the
pool-wide pick (section 8), and K1's only calibration is P(right | shipped pose agrees) ~ 0.6-0.75
in the 85-group (13 of 39 scored correct with ~15 non-condemned and ~24 condemned in the half).

Usage:
  .venv/Scripts/python.exe scripts/priors_group_swaps.py
"""
from math import comb


def conv(a, b):
    out = {}
    for i, x in a.items():
        for j, y in b.items():
            out[i + j] = out.get(i + j, 0.0) + x * y
    return out


def one_compound(share, p_right, p_ship_right):
    """PMF of one swapped compound's dS: not scored 0; scored +1 / -1 / 0."""
    pp = (1 - p_ship_right) * p_right
    pm = p_ship_right * (1 - p_right)
    return {1: share * pp, -1: share * pm, 0: 1 - share * pp - share * pm}


def pmf_given_nlive(n, pp, pm):
    one = {1: pp, -1: pm, 0: 1 - pp - pm}
    cur = {0: 1.0}
    for _ in range(n):
        cur = conv(cur, one)
    return cur


def mixture(Npmf, share, p_right, p_ship_right):
    """Npmf {N: prob} (swap count unknown); share = P(a swapped compound is scored)."""
    pp = (1 - p_ship_right) * p_right
    pm = p_ship_right * (1 - p_right)
    tot = {}
    for N, pN in Npmf.items():
        for n in range(N + 1):
            w = pN * comb(N, n) * share ** n * (1 - share) ** (N - n)
            for s, ps in pmf_given_nlive(n, pp, pm).items():
                tot[s] = tot.get(s, 0.0) + w * ps
    return tot


def heterogeneous(compounds, share, p_right):
    """compounds: list of P(shipped right), one per swapped compound."""
    cur = {0: 1.0}
    for ps in compounds:
        cur = conv(cur, one_compound(share, p_right, ps))
    return cur


def show(tag, tot):
    le_m1 = sum(v for k, v in tot.items() if k <= -1)
    p0, p1, p2 = tot.get(0, 0.0), tot.get(1, 0.0), tot.get(2, 0.0)
    ge3 = sum(v for k, v in tot.items() if k >= 3)
    ge1 = sum(v for k, v in tot.items() if k >= 1)
    mean = sum(k * v for k, v in tot.items())
    print("%-40s <=-1 %.2f | 0 %.2f | +1 %.2f | +2 %.2f | >=+3 %.2f || P(>=+1) %.2f  mean %+.2f"
          % (tag, le_m1, p0, p1, p2, ge3, ge1, mean))


if __name__ == "__main__":
    print("GROUP A: N = 5 exactly, share scored 0.5, P(shipped right) 0.12")
    for pr in (0.3, 0.5, 0.7):
        show("  p_right(donor) %.1f" % pr, mixture({5: 1.0}, 0.5, pr, 0.12))

    print("\nGROUP B (T1): N planning distribution, share scored 0.46, P(shipped right) 0.08")
    Npm = {0: 0.10, 1: 0.10, 2: 0.10, 3: 0.12, 4: 0.13, 5: 0.12, 6: 0.10, 7: 0.08, 9: 0.08,
           12: 0.07}
    print("  N pmf", Npm, " mean N = %.1f" % sum(k * v for k, v in Npm.items()))
    for pr in (0.2, 0.4, 0.6):
        show("  p_right(B2) %.1f" % pr, mixture(Npm, 0.46, pr, 0.08))

    print("\nGROUP D (pool-wide agreement): 10 compounds = 4 T1 (P(shipped right) 0.05) + "
          "6 T2 (0.12), share scored 0.5")
    d = [0.05] * 4 + [0.12] * 6
    for pr in (0.15, 0.30, 0.50):
        show("  p_right(pool pick) %.2f" % pr, heterogeneous(d, 0.5, pr))
    print("\nGROUP D if only support >= 2 agreeing samples (7 compounds: 2 T1 + 5 T2)")
    d7 = [0.05] * 2 + [0.12] * 5
    for pr in (0.15, 0.30, 0.50):
        show("  p_right(pool pick) %.2f" % pr, heterogeneous(d7, 0.5, pr))
