"""Four engines on the SAME 15 held-out compounds, one scorer, one denominator.

⛔ This is Stage 1 of `PREREG_second_engine.md`, which declares in advance that
it **decides nothing** about engine quality: n = 15. The numbers are printed
with the resolution they actually carry, and the decision stays with Stage 2 on
the blinded 400.

Every row below is: object = the 15 bench150 entries deposited after
2025-06-30 (held out from of3-ob AND Protenix by training cutoff, and after
Boltz-2's 2023-06-01 cutoff too); instrument = `ost_score_permissive.py`,
success = BiSyRMSD < 1.5 AND lDDT-PLI > 0.8; 5 samples per query in every arm
([[comparison-needs-one-instrument]]).

Usage:
  python scripts/px_heldout_compare.py
"""
from __future__ import annotations

import csv
import math
import pathlib

PROJECT = pathlib.Path(__file__).resolve().parent.parent
OUT = PROJECT / "data/cofold_prod"
BENCH = OUT / "bench150.csv"
CUTOFF = "2025-06-30"

ARMS = [
    ("Boltz-2",            "bench_armAho_samples.csv"),
    ("of3-ob, unpaired",   "bench_armCho_samples.csv"),
    ("of3-ob, paired MSA", "bench_armCho_paired_samples.csv"),
    ("Protenix-2025",      "bench_armPX_samples.csv"),
]


def mcnemar(b01: int, b10: int) -> float:
    m = b01 + b10
    if m == 0:
        return 1.0
    tail = sum(math.comb(m, i) for i in range(min(b01, b10) + 1))
    return min(1.0, 2 * tail / 2 ** m)


def load(path: pathlib.Path, keep: set[str]):
    """-> {name: {'oracle':0/1, 'pick':0/1, 'best_rmsd':float|None}}"""
    by: dict[str, list[dict]] = {}
    for r in csv.DictReader(open(path, encoding="utf-8")):
        if r["name"] in keep:
            by.setdefault(r["name"], []).append(r)
    out = {}
    for name, rows in by.items():
        cand = [x for x in rows if x.get("confidence")]
        pick = (max(cand, key=lambda x: float(x["confidence"]))
                if cand else rows[0])
        rs = [float(x["BiSyRMSD"]) for x in rows if x.get("BiSyRMSD")]
        out[name] = {
            "n_sample": len(rows),
            "oracle": int(any(int(x["success"]) for x in rows)),
            "pick": int(pick["success"]),
            "has_conf": bool(cand),
            "best_rmsd": min(rs) if rs else None,
        }
    return out


def main() -> int:
    keep = {r["entry"] + "_" + r["lig_code"]
            for r in csv.DictReader(open(BENCH, encoding="utf-8"))
            if r["deposit_date"] > CUTOFF}
    n = len(keep)
    print("object    : %d bench150 entries deposited after %s" % (n, CUTOFF))
    print("instrument: ost_score_permissive.py, "
          "success = BiSyRMSD < 1.5 AND lDDT-PLI > 0.8")

    data = {}
    for label, fn in ARMS:
        p = OUT / fn
        if not p.exists():
            print("  (missing %s -- arm skipped)" % fn)
            continue
        d = load(p, keep)
        if len(d) != n:
            print("  WARNING %s covers %d of the %d, not all" % (fn, len(d), n))
        data[label] = d

    print("\n%-20s %-8s %-10s %-10s %-10s" %
          ("arm", "n", "selected", "oracle", "best RMSD med"))
    print("-" * 62)
    for label, _ in ARMS:
        d = data.get(label)
        if not d:
            continue
        sel = sum(v["pick"] for v in d.values())
        orc = sum(v["oracle"] for v in d.values())
        rs = sorted(v["best_rmsd"] for v in d.values()
                    if v["best_rmsd"] is not None)
        med = "%.2f A" % rs[len(rs) // 2] if rs else "n/a"
        conf = "" if all(v["has_conf"] for v in d.values()) else "  (no conf)"
        print("%-20s %-8d %-10s %-10s %-10s%s"
              % (label, len(d),
                 "%d (%.0f%%)" % (sel, 100 * sel / len(d)),
                 "%d (%.0f%%)" % (orc, 100 * orc / len(d)),
                 med, conf))

    # ------------------------------------------------- the paired comparisons
    print("\npaired, per compound, oracle best-of-5 "
          "(the quantity a generation arm is about):")
    base = "of3-ob, paired MSA"
    if base in data and "Protenix-2025" in data:
        a, b = data[base], data["Protenix-2025"]
        shared = sorted(set(a) & set(b))
        b01 = sum(1 for k in shared if b[k]["oracle"] and not a[k]["oracle"])
        b10 = sum(1 for k in shared if a[k]["oracle"] and not b[k]["oracle"])
        na = sum(a[k]["oracle"] for k in shared)
        nb = sum(b[k]["oracle"] for k in shared)
        p = mcnemar(b01, b10)
        print("  %s vs %s on %d shared" % ("Protenix-2025", base, len(shared)))
        print("    %-20s %d/%d" % (base, na, len(shared)))
        print("    %-20s %d/%d" % ("Protenix-2025", nb, len(shared)))
        print("    discordant: PX only %d, of3-ob only %d" % (b01, b10))
        print("    exact two-sided McNemar p = %.4f" % p)
        print("    union oracle (either engine): %d/%d"
              % (sum(1 for k in shared
                     if a[k]["oracle"] or b[k]["oracle"]), len(shared)))
        won = [k for k in shared if b[k]["oracle"] and not a[k]["oracle"]]
        lost = [k for k in shared if a[k]["oracle"] and not b[k]["oracle"]]
        print("    PX wins : %s" % (", ".join(won) or "-"))
        print("    PX loses: %s" % (", ".join(lost) or "-"))

    # ----------------------------------------------- what n=15 cannot resolve
    print("\n*** what this n can and cannot say ***")
    if base in data and "Protenix-2025" in data:
        shared = sorted(set(data[base]) & set(data["Protenix-2025"]))
        m = sum(1 for k in shared
                if data[base][k]["oracle"] != data["Protenix-2025"][k]["oracle"])
        print("  An exact McNemar on %d compounds reaches p < 0.05 only if the"
              % len(shared))
        print("  discordant pairs split at least 6-0 (p = 0.0312) in one")
        print("  direction. Observed discordance is %d pairs." % m)
        print("  [STOP] So this arm is NOT the test. The pre-registered")
        print("     decision is Stage 2: Protenix alone on the blinded 400,")
        print("     read against the 4-rung ladder vs our 120/200.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
