"""Read the Boltz-1 vs Boltz-2 result against the pre-registered bands.

The primary outcome is **stage 2 alone**, not the combined 150, because the
decision to run the extra 110 was taken after seeing +17.5 pp on the 40-query
pilot. The pilot estimate is therefore conditioned on having looked
interesting and the combined figure inherits that bias; the stage-2 subset is
the unbiased estimate. See data/cofold_prod/PREDICTION_boltz1.md.

Usage:
  python scripts/bench_stage2_readout.py
"""
from __future__ import annotations

import csv
import math
import pathlib
import sys

PROJECT = pathlib.Path(__file__).resolve().parent.parent
BENCH = PROJECT / "data/cofold_prod/bench150.csv"
SCORES = PROJECT / "data/cofold_prod/bench_oracle_AD150.csv"


def mcnemar(b01: int, b10: int) -> float:
    """Exact two-sided McNemar on the discordant pairs."""
    m = b01 + b10
    if m == 0:
        return 1.0
    return min(1.0, 2 * sum(math.comb(m, i)
                            for i in range(min(b01, b10) + 1)) / 2 ** m)


def collapse(rows: list[dict], arm: str) -> dict[str, dict]:
    """Per query: argmax-of-confidence success, oracle success, best RMSD."""
    by: dict[str, list[dict]] = {}
    for r in rows:
        if r["arm"] == arm:
            by.setdefault(r["name"], []).append(r)
    out = {}
    for name, v in by.items():
        cand = [x for x in v if x["confidence"] != ""]
        am = max(cand, key=lambda x: float(x["confidence"])) if cand else v[0]
        rmsds = [float(x["BiSyRMSD"]) for x in v if x["BiSyRMSD"] != ""]
        out[name] = {
            "argmax": int(am["success"]),
            "oracle": int(any(int(x["success"]) for x in v)),
            "best_rmsd": min(rmsds) if rmsds else None,
            "n_nan": sum(int(x["nan"]) for x in v),
            "n_heavy": int(v[0]["n_heavy"]),
        }
    return out


def report(label: str, A: dict, D: dict, names: list[str]) -> dict:
    n = len(names)
    if n == 0:
        print(f"\n{label}: no shared queries")
        return {}
    aa = sum(A[k]["argmax"] for k in names)
    dd = sum(D[k]["argmax"] for k in names)
    ao = sum(A[k]["oracle"] for k in names)
    do = sum(D[k]["oracle"] for k in names)
    b01 = sum(1 for k in names if D[k]["argmax"] and not A[k]["argmax"])
    b10 = sum(1 for k in names if A[k]["argmax"] and not D[k]["argmax"])
    m = b01 + b10
    p = mcnemar(b01, b10)
    o01 = sum(1 for k in names if D[k]["oracle"] and not A[k]["oracle"])
    o10 = sum(1 for k in names if A[k]["oracle"] and not D[k]["oracle"])
    eff = 100 * (dd - aa) / n
    oeff = 100 * (do - ao) / n

    def med(src):
        v = sorted(x["best_rmsd"] for k, x in src.items()
                   if k in names and x["best_rmsd"] is not None)
        return v[len(v) // 2] if v else float("nan")

    print(f"\n=== {label}  (n = {n} paired queries) ===")
    print(f"  arm A (Boltz-2) argmax {aa}/{n} = {100*aa/n:5.1f} %   "
          f"oracle {ao}/{n} = {100*ao/n:5.1f} %   med best RMSD {med(A):.2f} A")
    print(f"  arm D (Boltz-1) argmax {dd}/{n} = {100*dd/n:5.1f} %   "
          f"oracle {do}/{n} = {100*do/n:5.1f} %   med best RMSD {med(D):.2f} A")
    print(f"  ARGMAX effect {eff:+.1f} pp   discordant {m} "
          f"(D only {b01}, A only {b10})   exact McNemar p = {p:.4f}")
    print(f"  ORACLE effect {oeff:+.1f} pp   discordant {o01+o10} "
          f"(D only {o01}, A only {o10})   p = {mcnemar(o01, o10):.4f}")
    print(f"  max resolvable effect at this discordance: +-{100*m/n:.1f} pp")
    return {"n": n, "eff": eff, "p": p, "oeff": oeff,
            "a": 100 * aa / n, "d": 100 * dd / n}


def main() -> int:
    if not SCORES.exists():
        print(f"ABORT: {SCORES} not found -- run bench_oracle.py first",
              file=sys.stderr)
        return 1
    rows = list(csv.DictReader(open(SCORES, encoding="utf-8")))
    bench = {f"{r['entry']}_{r['lig_code']}": r
             for r in csv.DictReader(open(BENCH, encoding="utf-8"))}

    A, D = collapse(rows, "A"), collapse(rows, "D")
    shared = sorted(set(A) & set(D))
    stage = {k: bench[k]["stage"] for k in shared if k in bench}
    s2 = [k for k in shared if stage.get(k) == "stage2"]
    s1 = [k for k in shared if stage.get(k) != "stage2"]

    print(f"scored rows {len(rows)}   paired queries {len(shared)}   "
          f"pilot {len(s1)}   stage2 {len(s2)}")
    missing = sorted(set(bench) - set(shared))
    if missing:
        print(f"queries absent from the paired set ({len(missing)}): "
              f"{missing}")

    prim = report("STAGE 2 ONLY -- PRIMARY, unbiased", A, D, s2)
    report("pilot only (biased: the effect that triggered stage 2)", A, D, s1)
    comb = report("combined 150 (secondary, inherits the pilot's bias)",
                  A, D, shared)

    # ---- size confound: in the pilot, size ran the WRONG way (the gap
    # widened when post-stratified to the blinded 400). Re-check on stage 2.
    def bin_of(h: int) -> str:
        return ("<=16" if h <= 16 else "17-22" if h <= 22
                else "23-28" if h <= 28 else ">=29")

    if s2:
        print("\n=== stage 2 by heavy-atom bin (argmax) ===")
        print(f"  {'bin':6} {'n':>4}  {'arm A':>7}  {'arm D':>7}  {'delta':>7}")
        for b in ("<=16", "17-22", "23-28", ">=29"):
            ks = [k for k in s2 if bin_of(A[k]["n_heavy"]) == b]
            if not ks:
                continue
            a = 100 * sum(A[k]["argmax"] for k in ks) / len(ks)
            d = 100 * sum(D[k]["argmax"] for k in ks) / len(ks)
            print(f"  {b:6} {len(ks):>4}  {a:6.1f} %  {d:6.1f} %  {d-a:+6.1f} pp")

    # ---- unscoreable-sample rate, a declared instrument-distrust trigger ----
    for arm, src in (("A", A), ("D", D)):
        tot = sum(src[k]["n_nan"] for k in shared)
        print(f"\narm {arm}: {tot} unscoreable samples of {5*len(shared)} "
              f"= {100*tot/(5*len(shared)):.1f} %")
        worst = sorted((v["n_nan"], k) for k, v in src.items() if k in shared)
        bad = [(k, c) for c, k in worst if c >= 5]
        print(f"  queries with all 5 unscoreable: {bad if bad else 'none'}")

    # ---- read against the pre-registered bands ----
    print("\n" + "=" * 68)
    print("PRE-REGISTERED BANDS (PREDICTION_boltz1.md), stage 2 only")
    print("=" * 68)
    if prim:
        checks = [
            ("arm A argmax in 14-25 %", 14 <= prim["a"] <= 25, f"{prim['a']:.1f} %"),
            ("arm D argmax in 32-45 %", 32 <= prim["d"] <= 45, f"{prim['d']:.1f} %"),
            ("effect in +12 to +25 pp", 12 <= prim["eff"] <= 25, f"{prim['eff']:+.1f} pp"),
        ]
        for label, ok, got in checks:
            print(f"  [{'HIT ' if ok else 'MISS'}] {label}: {got}")
        print("\nDECISION, by the rule fixed in advance:")
        if prim["d"] < prim["a"]:
            print("  arm D is WORSE -> the pilot was noise. Keep Boltz-2.")
        elif prim["p"] >= 0.05:
            print(f"  p = {prim['p']:.4f} >= 0.05 -> DO NOT REBUILD.")
        elif prim["eff"] >= 10:
            print(f"  effect {prim['eff']:+.1f} pp >= +10 and p = {prim['p']:.4f}"
                  f" < 0.05 -> REBUILD the 400 with Boltz-1.")
        elif prim["eff"] >= 5:
            ok = prim["oeff"] >= 10
            print(f"  effect {prim['eff']:+.1f} pp in +5..+10 at p = "
                  f"{prim['p']:.4f}; oracle gap {prim['oeff']:+.1f} pp -> "
                  f"{'REBUILD' if ok else 'record and stop'}.")
        else:
            print(f"  effect {prim['eff']:+.1f} pp < +5 pp -> record and stop.")
        if comb:
            print(f"\n  (combined 150 for reference: {comb['eff']:+.1f} pp, "
                  f"p = {comb['p']:.4f} -- NOT the deciding number)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
