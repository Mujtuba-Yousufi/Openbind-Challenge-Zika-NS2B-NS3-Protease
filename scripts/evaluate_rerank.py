"""H3/H4: is ensemble consistency a better SELECTOR than the incumbent rule?

The pre-registered test (data/rerank/PREREG.md). Per query there are up to 5
candidate poses whose true BiSyRMSD and gate verdicts are known. Four selectors
are compared:

  incumbent  rank_incumbent == 0, i.e. max n_mcs -- what transplant.py ships,
             and the baseline that matters. Beating random is not the claim.
  oracle     lowest true BiSyRMSD. This is H3: if the oracle is not meaningfully
             better than the incumbent there is nothing for any selector to win
             and the arm closes regardless of how good the score looks.
  random     expectation over the candidate set, computed exactly rather than
             sampled (mean over candidates per query), as the floor.
  score      top-1 by each H1-surviving consistency score.

H4 requires BOTH strictly more gate-clearing queries than the incumbent AND a
one-sided paired sign test p < 0.05 on the selected pose's BiSyRMSD. Ties in
the sign test are discarded, which is the conservative convention.
"""
from __future__ import annotations

import argparse
import collections
import csv
import math

import numpy as np

# H1/H5 survivors; cov/cov_typed were dropped for saturating at a true median
# of exactly 1.000. cfd/cfs are PREREG2's redesign of cfp; occ/con ride along as
# PREREG2's H8, a pre-registered out-of-sample replication of the n=37 result.
SCORES = ("occ", "con", "cfp", "cfd", "cfs")
ABLATION = ("cen",)                     # trivial baseline, reported alongside


def spearman(x, y) -> float:
    x, y = np.asarray(x, float), np.asarray(y, float)
    ok = ~np.isnan(x) & ~np.isnan(y)
    x, y = x[ok], y[ok]
    if len(x) < 3:
        return float("nan")

    def rank(v):
        o = np.argsort(v, kind="mergesort")
        r = np.empty(len(v), float)
        r[o] = np.arange(len(v), dtype=float)
        # average ties
        i = 0
        vs = v[o]
        while i < len(vs):
            j = i
            while j + 1 < len(vs) and vs[j + 1] == vs[i]:
                j += 1
            if j > i:
                r[o[i:j + 1]] = np.mean(np.arange(i, j + 1))
            i = j + 1
        return r

    rx, ry = rank(x), rank(y)
    rx -= rx.mean()
    ry -= ry.mean()
    den = np.sqrt((rx ** 2).sum() * (ry ** 2).sum())
    return float((rx * ry).sum() / den) if den else float("nan")


def sign_test(wins: int, losses: int) -> float:
    """One-sided binomial p for >= wins successes out of wins+losses at p=0.5."""
    n = wins + losses
    if n == 0:
        return float("nan")
    return sum(math.comb(n, k) for k in range(wins, n + 1)) / 2.0 ** n


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--consistency", required=True)
    ap.add_argument("--truth", required=True,
                    help="score_submission per_compound.csv for the candidates")
    ap.add_argument("--pb", default="pb22", choices=["pb18", "pb22"])
    ap.add_argument("--prereg", type=int, default=1, choices=[1, 2, 3],
                    help="1 = PREREG.md (primary: sign test on BiSyRMSD). "
                         "2 = PREREG2.md (primary: McNemar on the GATE, "
                         "declared in advance after PREREG 1's outcome "
                         "variable was found to be mis-specified). "
                         "3 = PREREG3.md (primary: con, McNemar on the GATE, "
                         "with the cen ablation as a DISQUALIFIER, a headroom "
                         "readability gate read first, and NaN kept as a "
                         "failure rather than dropped).")
    ap.add_argument("--consistency-t04", default=None,
                    help="PREREG3 H9 condition 3: the Tanimoto 0.4 holdout's "
                         "consistency.csv. Required under --prereg 3.")
    ap.add_argument("--max-k", type=int, default=None,
                    help="PREREG3 M4: truncate each query to candidates with "
                         "rank_incumbent < max_k. The k=5 set is exactly "
                         "nested in the k=8 set, so this is free -- and it "
                         "carries NO verdict (only k=8 decides).")
    ap.add_argument("--primary", default=None,
                    help="score whose verdict is the pre-registered primary "
                         "(PREREG2: cfd). Others are reported as secondaries.")
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    truth = {r["Molecule_Name"]: r for r in
             csv.DictReader(open(args.truth, encoding="utf-8"))}

    def fl(v):
        try:
            return float(v)
        except (TypeError, ValueError):
            return float("nan")

    # PREREG3 section 3: a non-evaluable (NaN) candidate is counted as a
    # FAILURE, not dropped. The official pipeline scores NaN as a hard failure
    # (BiSyRMSD -> 20 A, LDDT-PLI -> 0), which score_submission.py already
    # writes. Dropping it also silently promotes the next-best rank into the
    # incumbent slot, handing the baseline a pose it would never have shipped.
    keep_nan = args.prereg == 3

    def load(path):
        cons = {r["cand_id"]: r for r in
                csv.DictReader(open(path, encoding="utf-8"))}
        pq: dict[str, list[dict]] = collections.defaultdict(list)
        nnan = 0
        for cid, c in cons.items():
            t = truth.get(cid)
            if not t:
                continue
            bad = t["evaluable"] != "True"
            if bad:
                nnan += 1
                if not keep_nan:
                    continue
            rank = int(c["rank_incumbent"])
            if args.max_k is not None and rank >= args.max_k:
                continue
            row = {"cand_id": cid, "entry": c["entry"],
                   "template": c["template"],
                   "rank_incumbent": rank,
                   "n_mcs": int(c["n_mcs"]),
                   "rmsd": fl(t["BiSyRMSD"]), "pli": fl(t["LDDT-PLI"]),
                   "evaluable": not bad,
                   "success": (not bad) and t[f"success_{args.pb}"] == "True"}
            for s in (*SCORES, *ABLATION):
                row[s] = fl(c.get(s))
            pq[c["entry"]].append(row)
        return pq, nnan

    per_q, n_nan = load(args.consistency)
    if args.prereg == 3 and not args.consistency_t04:
        raise SystemExit("--prereg 3 requires --consistency-t04 "
                         "(PREREG3 H9 condition 3)")
    per_q_t04 = load(args.consistency_t04)[0] if args.consistency_t04 else None
    if keep_nan:
        print(f"NaN candidates KEPT as failures (PREREG3 section 3): {n_nan}")
    if args.max_k is not None:
        print(f"candidate list truncated to rank_incumbent < {args.max_k} "
              f"(PREREG3 M4 -- no verdict attached)")

    qs = sorted(per_q)
    sizes = np.array([len(per_q[q]) for q in qs])
    print(f"queries: {len(qs)}; candidates scored both ways: {int(sizes.sum())}"
          f" (median {np.median(sizes):.0f}/query); "
          f"non-evaluable (NaN): {n_nan} ({'kept as failures' if keep_nan else 'dropped'})")
    print(f"PoseBusters variant: {args.pb}")

    # ---- is there anything to choose BETWEEN? ----------------------------
    # The templates for a query are often one congeneric series (6KK4's top 5
    # are Tanimoto 0.80-0.94 of each other), so the candidate set can be five
    # near-copies. If the within-query spread is small, no selector can help
    # and the right conclusion is about the candidate generator, not the score.
    multi = [q for q in qs if len(per_q[q]) >= 2]
    if multi:
        spread = np.array([max(r["rmsd"] for r in per_q[q])
                           - min(r["rmsd"] for r in per_q[q]) for q in multi])
        nsucc = np.array([sum(1 for r in per_q[q] if r["success"])
                          for q in multi])
        ncand = np.array([len(per_q[q]) for q in multi])
        print(f"\n=== candidate diversity ({len(multi)} queries with >= 2) ===")
        print(f"  within-query BiSyRMSD spread: median {np.median(spread):.2f} A, "
              f"25th {np.percentile(spread, 25):.2f}, "
              f"75th {np.percentile(spread, 75):.2f}")
        print(f"  queries where candidates DISAGREE on the gates: "
              f"{int(((nsucc > 0) & (nsucc < ncand)).sum())}"
              f"/{len(multi)}  (only these are decidable by any selector)")
        print(f"  queries with >= 1 clearing candidate: {int((nsucc > 0).sum())}"
              f"/{len(multi)}")

    # ---- pooled discrimination -------------------------------------------
    print("\n=== pooled: does the score track pose error at all? ===")
    allrows = [r for q in qs for r in per_q[q]]
    for s in (*SCORES, *ABLATION):
        rho_r = spearman([r[s] for r in allrows], [r["rmsd"] for r in allrows])
        rho_p = spearman([r[s] for r in allrows], [r["pli"] for r in allrows])
        print(f"  {s:>5}: Spearman vs BiSyRMSD {rho_r:+.3f}  "
              f"(want negative)   vs lDDT-PLI {rho_p:+.3f}  (want positive)")
    # within-query only: the pooled number is inflated by between-molecule
    # differences the selector never has to resolve
    print("\n  within-query (the selector's actual job; mean over queries "
          "with >= 3 candidates):")
    if args.prereg == 3:
        print("  !! PREREG3 M1: this is a MEASUREMENT with NO decision "
              "attached. It cannot")
        print("     pass, fail, qualify or disqualify anything. PLAN.md 7h "
              "Finding 23: on the")
        print("     fresh 72 the trivial 'cen' passed this test more strongly "
              "(43/62, p=0.0016)")
        print("     than the score it was ablating, while selecting 3 queries "
              "BELOW the incumbent.")
    for s in (*SCORES, *ABLATION):
        rr = [spearman([r[s] for r in per_q[q]], [r["rmsd"] for r in per_q[q]])
              for q in qs if len(per_q[q]) >= 3]
        rr = [v for v in rr if not np.isnan(v)]
        if rr:
            pos = sum(1 for v in rr if v < 0)
            # PREREG2 H7: the DIRECTION test. This is the thing cfp failed
            # (5/12 = chance) and occ passed (29/37, p = 0.00038). A score can
            # pass here and still fail the selection test, and that distinction
            # is the single most useful output of the whole arm.
            print(f"  {s:>5}: mean rho {np.mean(rr):+.3f}  "
                  f"median {np.median(rr):+.3f}  "
                  f"correct sign in {pos}/{len(rr)} queries  "
                  f"(binomial p = {sign_test(pos, len(rr) - pos):.5f})")

    # ---- selectors --------------------------------------------------------
    def pick_in(pq, q, key):
        c = pq[q]
        if key == "incumbent":
            z = [r for r in c if r["rank_incumbent"] == 0]
            return z[0] if z else min(c, key=lambda r: r["rank_incumbent"])
        if key == "oracle":        # lowest true BiSyRMSD
            return min(c, key=lambda r: r["rmsd"])
        if key == "oracle_gate":   # any candidate that clears all three gates
            return min(c, key=lambda r: (not r["success"], r["rmsd"]))
        return max(c, key=lambda r: (r[key] if not np.isnan(r[key])
                                     else -1e9))

    def pick(q, key):
        return pick_in(per_q, q, key)

    sel = {}
    for key in ("incumbent", "oracle", "oracle_gate", *SCORES, *ABLATION):
        sel[key] = {q: pick(q, key) for q in qs}

    print("\n=== selectors ===")
    print(f"{'selector':>11} {'cleared':>9} {'rate':>7} {'med RMSD':>9} "
          f"{'mean RMSD':>10} {'med PLI':>8}")
    rows_out = []
    for key in ("incumbent", *SCORES, *ABLATION, "oracle", "oracle_gate"):
        c = [sel[key][q] for q in qs]
        k = sum(1 for r in c if r["success"])
        md = np.median([r["rmsd"] for r in c])
        mn = np.mean([r["rmsd"] for r in c])
        mp = np.median([r["pli"] for r in c])
        print(f"{key:>11} {k:>6}/{len(qs)} {100 * k / len(qs):>6.1f}% "
              f"{md:>9.2f} {mn:>10.2f} {mp:>8.3f}")
        rows_out.append({"selector": key, "cleared": k, "n": len(qs),
                         "med_rmsd": round(md, 3), "mean_rmsd": round(mn, 3),
                         "med_pli": round(mp, 3)})
    # random: exact expectation over each query's candidate set
    rr = np.mean([np.mean([r["rmsd"] for r in per_q[q]]) for q in qs])
    rk = sum(np.mean([1.0 if r["success"] else 0.0 for r in per_q[q]])
             for q in qs)
    print(f"{'random(E)':>11} {rk:>6.1f}/{len(qs)} {100 * rk / len(qs):>6.1f}% "
          f"{'':>9} {rr:>10.2f}")
    rows_out.append({"selector": "random_expectation", "cleared": round(rk, 2),
                     "n": len(qs), "med_rmsd": "", "mean_rmsd": round(rr, 3),
                     "med_pli": ""})

    # ---- H3 ---------------------------------------------------------------
    inc = sum(1 for q in qs if sel["incumbent"][q]["success"])
    orc = sum(1 for q in qs if sel["oracle"][q]["success"])
    org = sum(1 for q in qs if sel["oracle_gate"][q]["success"])
    print("\n=== H3: is there headroom for ANY selector? ===")
    print(f"  incumbent clears {inc}")
    print(f"  RMSD-oracle (lowest BiSyRMSD) clears {orc}")
    print(f"  GATE-oracle (any clearing candidate) clears {org}  <- the ceiling")
    # The pre-registration said "oracle = lowest true BiSyRMSD". That was my
    # error: clearing the gates is NOT a monotone function of BiSyRMSD, because
    # the lowest-RMSD candidate can still fail PoseBusters while a slightly
    # worse one passes. An RMSD-oracle can therefore clear FEWER queries than a
    # real selector, which is how a score came out above "oracle" on the 12-query
    # interim -- an impossible-looking number that was the definition's fault,
    # not the score's. Headroom is measured against the GATE-oracle.
    head = org - inc
    if args.prereg == 3:
        # PREREG3 section 5. b is bounded above by the headroom, and the
        # smallest outcome reaching p < 0.05 is b = 5 with c = 0. So a headroom
        # of 4 or less makes the primary incapable of significance under ANY
        # result, and the test is VOID rather than failed. Read before H9; it
        # can only close the arm, never credit a score.
        h3 = head >= 5
        print(f"  headroom {head} queries "
              f"(PREREG3 H10 readability line: >= +5, because b <= headroom "
              f"and the smallest significant outcome is b=5 c=0)")
        if not h3:
            print("  H10 FAIL -- the primary cannot reach p < 0.05 under any")
            print("  outcome. PREREG3 section 10: the test is VOID for want of")
            print("  headroom, H9 is NOT read, and the arm closes.")
        else:
            print("  H10 PASS -- the primary is readable")
    else:
        h3 = head >= 3
        print(f"  headroom {head} queries (pre-registered line: >= +3)")
        print(f"  H3 {'PASS -- a selector could matter' if h3 else 'FAIL -- the arm closes here'}")

    # ---- H4 / H6 / H9 -----------------------------------------------------
    p3 = args.prereg == 3
    p2 = args.prereg in (2, 3)
    name = "H9" if p3 else ("H6" if args.prereg == 2 else "H4")
    print(f"\n=== {name}: does the score beat the INCUMBENT? ===")
    if p3:
        print("  PRIMARY (PREREG3.md) is 'con'. Four conditions, ALL required:")
        print("    1. strictly more queries cleared than the incumbent;")
        print("    2. one-sided exact McNemar on the GATE outcome, p < 0.05;")
        print("    3. under the Tanimoto 0.4 holdout, K > K_inc and b > c")
        print("       (direction preserved; no second significance line);")
        print("    4. the 'cen' DISQUALIFIER D1 does not fire.")
        print("  The table gives conditions 1-2 for every score. Only the 'con'")
        print("  row is the primary; every other row is a secondary and cannot")
        print("  substitute for it.")
    elif p2:
        print("  PRIMARY (PREREG2.md): strictly more queries cleared AND a")
        print("  one-sided exact McNemar test on the GATE outcome, p < 0.05.")
        print("  The outcome variable is the gate, and that was declared in")
        print("  advance: PREREG 1's primary used raw BiSyRMSD, which charges a")
        print("  6 A pose becoming 8 A as a loss although both fail every gate.")
        print("  The sign test on BiSyRMSD is still computed, as a secondary.")
    else:
        print("  primary (pre-registered): more queries cleared AND a one-sided "
              "paired sign test on BiSyRMSD, p < 0.05")
    print(f"{'score':>6} {'cleared':>9} {'vs inc':>7} {'b':>4} {'c':>4} "
          f"{'McNemar p':>10} {'win':>4} {'los':>4} {'tie':>4} {'sign p':>8}"
          f"  {name}")
    verdicts, stats = {}, {}
    for s in (*SCORES, *ABLATION):
        k = sum(1 for q in qs if sel[s][q]["success"])
        w = l = t = 0
        for q in qs:
            a, bb = sel[s][q]["rmsd"], sel["incumbent"][q]["rmsd"]
            if abs(a - bb) < 1e-9:
                t += 1
            elif a < bb:
                w += 1
            else:
                l += 1
        p_sign = sign_test(w, l)
        b = sum(1 for q in qs if sel[s][q]["success"]
                and not sel["incumbent"][q]["success"])
        c = sum(1 for q in qs if sel["incumbent"][q]["success"]
                and not sel[s][q]["success"])
        p_mcn = sign_test(b, c)
        ok = ((k > inc) and (b > c) and (p_mcn < 0.05)) if p2 else \
             ((k > inc) and (w > l) and (p_sign < 0.05))
        verdicts[s] = ok
        stats[s] = {"k": k, "b": b, "c": c, "p": p_mcn,
                    "w": w, "l": l, "t": t, "p_sign": p_sign}
        print(f"{s:>6} {k:>6}/{len(qs)} {k - inc:>+7} {b:>4} {c:>4} "
              f"{p_mcn:>10.4f} {w:>4} {l:>4} {t:>4} {p_sign:>8.4f}  "
              f"{'PASS' if ok else 'FAIL'}")
        rows_out.append({"selector": f"{name}_{s}", "cleared": k,
                         "n": len(qs), "med_rmsd": "", "mean_rmsd": "",
                         "med_pli": f"b={b} c={c} mcnemar={p_mcn:.4f} "
                                    f"wins={w} loss={l} tie={t} "
                                    f"sign={p_sign:.4f}"})

    print()
    # ---- PREREG3 H9 conditions 3 and 4 ------------------------------------
    if p3:
        prim = args.primary or "con"
        st = stats[prim]
        cond1 = st["k"] > inc
        cond2 = (st["b"] > st["c"]) and (st["p"] < 0.05)

        # condition 3: Tanimoto 0.4 holdout, DIRECTION only. PREREG3 H9(3):
        # no second significance line, because splitting alpha across two
        # near-perfectly-correlated tests at power 0.6 would make the design
        # unpassable, and because the band set has median 0 twins so T04 is
        # close to a no-op here. A sign flip closes the arm; a loss of
        # significance does not.
        print("=== H9 condition 3: Tanimoto 0.4 holdout (direction only) ===")
        selt = {key: {q: pick_in(per_q_t04, q, key)
                      for q in sorted(per_q_t04)}
                for key in ("incumbent", prim, *ABLATION)}
        qt = sorted(per_q_t04)
        inc_t = sum(1 for q in qt if selt["incumbent"][q]["success"])
        k_t = sum(1 for q in qt if selt[prim][q]["success"])
        b_t = sum(1 for q in qt if selt[prim][q]["success"]
                  and not selt["incumbent"][q]["success"])
        c_t = sum(1 for q in qt if selt["incumbent"][q]["success"]
                  and not selt[prim][q]["success"])
        print(f"  n={len(qt)}  incumbent {inc_t}  {prim} {k_t} "
              f"({k_t - inc_t:+d})  b={b_t} c={c_t}  "
              f"McNemar p={sign_test(b_t, c_t):.4f} (reported, not a line)")
        cond3 = (k_t > inc_t) and (b_t > c_t)
        print(f"  condition 3 {'PASS' if cond3 else 'FAIL'} "
              f"(needs K > K_inc and b > c)")

        # condition 4: D1, the cen disqualifier
        print("=== D1: the 'cen' centroid ablation DISQUALIFIER ===")
        cs = stats["cen"]
        d1a = cs["p"] < 0.05
        d1b = cs["k"] > st["k"] - 3
        print(f"  cen clears {cs['k']}/{len(qs)} ({cs['k'] - inc:+d} vs inc), "
              f"b={cs['b']} c={cs['c']}, McNemar p={cs['p']:.4f}")
        print(f"  (a) cen reaches p < 0.05            : "
              f"{'FIRES' if d1a else 'no'}")
        print(f"  (b) K_cen > K_{prim} - 3  ({cs['k']} > {st['k'] - 3})   : "
              f"{'FIRES' if d1b else 'no'}")
        cond4 = not (d1a or d1b)
        if not cond4:
            print("  D1 FIRES. PREREG3 section 10: the arm closes even if")
            print("  conditions 1-3 hold, and the recorded conclusion is that")
            print("  the field machinery adds nothing over centroid distance.")
        else:
            print("  D1 does not fire")

        print()
        print("=== PREREG3 H9 VERDICT ===")
        for i, (lab, v) in enumerate([
                ("1. cleared > incumbent "
                 f"({st['k']} > {inc})", cond1),
                ("2. exact McNemar on the gate, p < 0.05 "
                 f"(b={st['b']} c={st['c']} p={st['p']:.4f})", cond2),
                ("3. Tanimoto 0.4 direction preserved", cond3),
                ("4. cen disqualifier D1 does not fire", cond4)], 1):
            print(f"  [{'PASS' if v else 'FAIL'}] {lab}")
        h9 = cond1 and cond2 and cond3 and cond4 and h3
        if not h3:
            print("  H10 VOIDED the primary; H9 is not read.")
        print(f"  PRIMARY '{prim}' under PREREG3: "
              f"{'PASS' if h9 else 'FAIL'}")
        if not h9:
            print("  PREREG3 section 10 applies as written: this is a NULL")
            print("  RESULT, the reranker arm closes, and it is recorded as")
            print("  'unproven at the resolution available' (power ~0.6), not")
            print("  as a refutation. No other score, radius, k, PoseBusters")
            print("  variant, holdout or subgroup is promoted to rescue it.")
        rows_out.append({"selector": "PREREG3_H9_verdict",
                         "cleared": st["k"], "n": len(qs),
                         "med_rmsd": "", "mean_rmsd": "",
                         "med_pli": f"primary={prim} c1={cond1} c2={cond2} "
                                    f"c3={cond3} c4={cond4} H10={h3} "
                                    f"VERDICT={'PASS' if h9 else 'FAIL'}"})

    if p2 and args.primary and not p3:
        s = args.primary
        if s in verdicts:
            print(f"  PRE-REGISTERED PRIMARY is '{s}': "
                  f"{'PASS' if verdicts[s] else 'FAIL'}. Every other row above "
                  f"is a secondary and cannot substitute for it.")
            if not verdicts[s]:
                print("  PREREG2's stated consequence applies: cfd is a null "
                      "result and the cfp line closes. The size-matched "
                      "variant passing would be a hypothesis for a third test "
                      "on new data, not a result.")
    won = [s for s, v in verdicts.items() if v and s in SCORES]
    abl = [s for s, v in verdicts.items() if v and s in ABLATION]
    if p3:
        print("  (rows other than the primary are PREREG3 M5 secondaries and "
              "carry no verdict)")
    elif abl:
        print(f"  !! the trivial baseline {abl} also passes. If it matches the "
              f"field scores, the field machinery is adding nothing over "
              f"'is the ligand near where ligands usually sit' and should be "
              f"reported as unnecessary.")
    if p3:
        pass
    elif won:
        print(f"  {name} PASS for {won}: beats the incumbent on both the gate "
              f"count and the paired test.")
    elif True:
        print(f"  {name} FAILS for every score. Pre-registered consequence: "
              f"this is a NULL RESULT and the reranker is not used. Any "
              f"threshold, radius or subgroup found from here on is "
              f"exploratory, not the verdict.")

    with open(args.out, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=["selector", "cleared", "n",
                                           "med_rmsd", "mean_rmsd", "med_pli"])
        w.writeheader()
        w.writerows(rows_out)
    print(f"wrote {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
