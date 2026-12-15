"""Did the MCS-atom proxy tell the truth about the real gates?

PLAN.md 7e forecast the transplant at 56 % from MCS-atom RMSD between pairs of
crystals. That is a proxy for what the challenge gates on, and it could err in
either direction: it ignores the error added by embedding the non-core atoms
(pessimism would be wrong), and it ignores that a correct core with a misplaced
tail still fails both gates (optimism would be wrong).

This is the paired test. Same 39 compounds, proxy prediction against real
scorer verdict, compound by compound -- far stronger than comparing two rates,
because it shows WHERE the proxy and the instrument disagree.

The decomposition matters as much as the rate:

  * `core_rmsd` from the transplant log says whether the graft itself held. It
    is a restraint diagnostic, near zero by construction; if it is not, the
    transplant is broken and nothing downstream means anything.
  * `proxy_mcs_rmsd` is the irreducible core PLACEMENT error -- where the
    template's core sits versus where the query's really does. The transplant
    cannot beat it.
  * `BiSyRMSD - proxy_mcs_rmsd` is therefore what the non-core atoms cost,
    i.e. the embedding penalty the proxy could not see.
  * Gate attribution says which of the three gates actually binds, which
    decides what would be worth fixing.
"""
from __future__ import annotations

import argparse
import collections
import csv
import json

import numpy as np

PROXY_GATE = 1.2      # A; measured lDDT-PLI 0.8 crossing (7b Finding 1)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--proxy", required=True)
    ap.add_argument("--scored", required=True)
    ap.add_argument("--log", required=True)
    args = ap.parse_args()

    proxy = json.load(open(args.proxy, encoding="utf-8"))
    scored = {r["Molecule_Name"]: r for r in
              csv.DictReader(open(args.scored, encoding="utf-8"))}
    log = {r["entry"]: r for r in
           csv.DictReader(open(args.log, encoding="utf-8"))}

    def fl(v, d=float("nan")):
        try:
            return float(v)
        except (TypeError, ValueError):
            return d

    rows = []
    for e, p in proxy.items():
        s = scored.get(e)
        if not s:
            continue
        g = log.get(e, {})
        rows.append({
            "entry": e,
            "n_mcs": p["n_mcs"],
            "proxy": p["proxy_mcs_rmsd"],
            "proxy_pass": p["proxy_mcs_rmsd"] < PROXY_GATE,
            "template": g.get("template", ""),
            "core_rmsd": fl(g.get("core_rmsd")),
            "n_clash": fl(g.get("n_clash")),
            "rmsd": fl(s["BiSyRMSD"]),
            "pli": fl(s["LDDT-PLI"]),
            "evaluable": s["evaluable"] == "True",
            "g_rmsd": s["rmsd_gate"] == "True",
            "g_pli": s["pli_gate"] == "True",
            "g_pb18": s["pb18_gate"] == "True",
            "g_pb22": s["pb22_gate"] == "True",
            "real18": s["success_pb18"] == "True",
            "real22": s["success_pb22"] == "True",
            "pb_error": s.get("pb_error", ""),
        })
    n = len(rows)
    print(f"paired compounds: {n}")
    if not n:
        raise SystemExit("nothing paired")

    # ---- did the transplant itself work? ----
    cr = np.array([r["core_rmsd"] for r in rows])
    cl = np.array([r["n_clash"] for r in rows])
    print()
    print("=== transplant mechanics (must be sane before reading anything) ===")
    print(f"  core restraint held: median {np.nanmedian(cr):.3f} A, "
          f"max {np.nanmax(cr):.3f} A")
    print(f"  receptor clashes < 2.4 A: {int((cl == 0).sum())}/{n} clash-free, "
          f"median {np.nanmedian(cl):.0f}")
    ev = sum(1 for r in rows if r["evaluable"])
    print(f"  scorer could evaluate: {ev}/{n}"
          + ("" if ev == n else "  (NaN = hard failure)"))

    # ---- headline ----
    pp = sum(1 for r in rows if r["proxy_pass"])
    r18 = sum(1 for r in rows if r["real18"])
    r22 = sum(1 for r in rows if r["real22"])
    print()
    print("=== proxy vs real, same compounds ===")
    print(f"  proxy predicted success : {pp}/{n} = {100 * pp / n:.0f} %")
    print(f"  REAL success (PB 18-chk): {r18}/{n} = {100 * r18 / n:.0f} %")
    print(f"  REAL success (PB 22-chk): {r22}/{n} = {100 * r22 / n:.0f} %")

    print()
    print("=== 2x2: where proxy and instrument disagree (PB 22-check) ===")
    cm = collections.Counter((r["proxy_pass"], r["real22"]) for r in rows)
    print(f"{'':>22} {'real PASS':>10} {'real FAIL':>10}")
    for pv, lab in ((True, "proxy PASS"), (False, "proxy FAIL")):
        print(f"{lab:>22} {cm[(pv, True)]:>10} {cm[(pv, False)]:>10}")
    opt = cm[(True, False)]
    pes = cm[(False, True)]
    print(f"  proxy optimistic (said pass, really failed): {opt}")
    print(f"  proxy pessimistic (said fail, really passed): {pes}")
    agree = cm[(True, True)] + cm[(False, False)]
    print(f"  agreement: {agree}/{n} = {100 * agree / n:.0f} %")

    # ---- which gate binds ----
    print()
    print("=== which gate actually binds ===")
    for key, lab in (("g_rmsd", f"BiSyRMSD < 1.5 A"),
                     ("g_pli", "lDDT-PLI > 0.8"),
                     ("g_pb18", "PoseBusters 18-check"),
                     ("g_pb22", "PoseBusters 22-check")):
        k = sum(1 for r in rows if r[key])
        print(f"  {lab:<24} passes {k:>3}/{n}  ({100 * k / n:5.1f} %)")
    fails = [r for r in rows if not r["real22"]]
    attrib = collections.Counter()
    for r in fails:
        which = []
        if not r["g_rmsd"]:
            which.append("RMSD")
        if not r["g_pli"]:
            which.append("PLI")
        if not r["g_pb22"]:
            which.append("PB")
        attrib["+".join(which) or "none"] += 1
    print(f"  failure modes among {len(fails)} failures:")
    for k, v in attrib.most_common():
        print(f"    {k}: {v}")
    pbe = collections.Counter(r["pb_error"].split(":")[0]
                              for r in rows if r["pb_error"])
    if pbe:
        print("  PoseBusters messages:")
        for k, v in pbe.most_common(6):
            print(f"    {k}: {v}")
        for r in rows:
            if r["pb_error"]:
                print(f"      e.g. {r['entry']}: {r['pb_error'][:88]}")
                break

    # ---- what did the non-core atoms cost? ----
    okev = [r for r in rows if r["evaluable"]]
    if okev:
        d = np.array([r["rmsd"] - r["proxy"] for r in okev])
        print()
        print("=== what the proxy could not see: non-core embedding cost ===")
        print(f"  BiSyRMSD - proxy_core_rmsd over {len(okev)} evaluable: "
              f"median {np.median(d):+.2f} A, "
              f"25th {np.percentile(d, 25):+.2f}, "
              f"75th {np.percentile(d, 75):+.2f}")
        below = int((d < 0).sum())
        print(f"  BiSyRMSD BELOW the core proxy in {below}/{len(okev)} cases "
              f"(whole-ligand fit better than the shared core alone)")

    print()
    print("=== by shared-atom count ===")
    print(f"{'n_mcs':>10} {'n':>4} {'proxy':>7} {'real22':>7} "
          f"{'med RMSD':>9} {'med PLI':>8}")
    for lo, hi in [(3, 8), (9, 11), (12, 15), (16, 20), (21, 999)]:
        sel = [r for r in rows if lo <= r["n_mcs"] <= hi]
        if not sel:
            continue
        pv = 100 * sum(1 for r in sel if r["proxy_pass"]) / len(sel)
        rv = 100 * sum(1 for r in sel if r["real22"]) / len(sel)
        mr = np.median([r["rmsd"] for r in sel])
        mp = np.median([r["pli"] for r in sel])
        print(f"{str(lo) + '-' + str(hi):>10} {len(sel):>4} {pv:>6.0f}% "
              f"{rv:>6.0f}% {mr:>9.2f} {mp:>8.3f}")

    # ---- verdict ----
    print()
    print("=== verdict ===")
    delta = 100 * (r22 - pp) / n
    if abs(delta) <= 10:
        print(f"  The proxy is CONFIRMED to within {abs(delta):.0f} pp "
              f"({100 * pp / n:.0f} % predicted vs {100 * r22 / n:.0f} % real).")
        print("  The 56 % population forecast of 7e stands.")
    elif delta < 0:
        print(f"  The proxy was OPTIMISTIC by {abs(delta):.0f} pp: real "
              f"{100 * r22 / n:.0f} % vs {100 * pp / n:.0f} % predicted.")
        print("  7e's 56 % is an OVERESTIMATE; the transplant is worse still.")
    else:
        print(f"  The proxy was PESSIMISTIC by {delta:.0f} pp: real "
              f"{100 * r22 / n:.0f} % vs {100 * pp / n:.0f} % predicted.")
        print("  7e's 56 % UNDERSTATES the transplant -- revisit the verdict.")
    lo95 = 100 * (r22 / n - 1.96 * np.sqrt(r22 / n * (1 - r22 / n) / n))
    hi95 = 100 * (r22 / n + 1.96 * np.sqrt(r22 / n * (1 - r22 / n) / n))
    print(f"  real rate 95 % CI (normal approx, n={n}): "
          f"{lo95:.0f}-{hi95:.0f} %; the 81.2 % bar is "
          f"{'INSIDE' if lo95 <= 81.2 <= hi95 else 'OUTSIDE'} it.")

    with open("data/transplant/proxy_vs_real.csv", "w", newline="",
              encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(sorted(rows, key=lambda r: -r["n_mcs"]))
    print("\nwrote data/transplant/proxy_vs_real.csv")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
