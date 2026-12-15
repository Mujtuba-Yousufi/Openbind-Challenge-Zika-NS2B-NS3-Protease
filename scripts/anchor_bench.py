"""Held-out test of the basic-N / acid anchor on bench150 (references exist).

Three questions, all answered from files already on disk, zero slots:
  1. Among bench compounds with a basic N, does a sample that satisfies the
     anchor (N within 4 A of NS2B Asp83 or NS3 Asp129) succeed more often?
  2. Does ANCHOR-FIRST selection (highest-confidence sample that satisfies the
     anchor, else the argmax) beat the confidence argmax?  Paired exact McNemar,
     with the trivial ablation (same number of random moves) beside it.
  3. Where do the failures live?  Truth site vs predicted site vs not anchored.

The engine here is protenix_base_constraint_v0.5.0 (trained before 2021-09-30,
so every bench reference is held out for it). That is a WEAK engine (B0 26.7 %),
so this measures the rule, not the shipped pipeline.

Usage: python scripts/anchor_bench.py
"""
import collections
import csv
import io
import math
import pathlib
import random
import sys

import numpy as np
from rdkit import Chem, RDLogger

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from anchor_check import ANCHORS, CUT, receptor_carboxylates  # noqa: E402
from anchor_survey import basic_nitrogens  # noqa: E402
from stereo_rebuild import split_lig  # noqa: E402

RDLogger.DisableLog("rdApp.*")
P = pathlib.Path(__file__).resolve().parent.parent
BENCHCSV = P / "data/cofold_prod/bench150.csv"
SURVEY = P / "data/anchor/public_anchor_survey.csv"
PDBROOT = pathlib.Path("<WINHOME>/px_constraint_bench")
ARMS = ["B0", "B1", "B2"]
SITE_OF = {("A", 40, "ASP"): "A83", ("B", 120, "ASP"): "B129"}


def mcnemar_exact(b, c):
    n = b + c
    if n == 0:
        return 1.0
    k = min(b, c)
    p = sum(math.comb(n, i) for i in range(0, k + 1)) / 2 ** n
    return min(1.0, 2 * p)


def sample_site(pdb, smiles):
    tmpl = Chem.MolFromSmiles(smiles)
    m, _ = split_lig(pdb, tmpl)
    if m is None:
        return None
    bn = basic_nitrogens(m)
    if not bn:
        return dict(n_basic=0)
    xyz = m.GetConformer().GetPositions()
    cx = receptor_carboxylates(pdb)
    if any(k not in cx for k in ANCHORS):
        return None
    best = {}
    for key, lab in SITE_OF.items():
        best[lab] = min(float(np.linalg.norm(o - xyz[i])) for i, _ in bn for o in cx[key])
    site = "none"
    if min(best.values()) <= CUT:
        site = min(best, key=best.get)
    return dict(n_basic=len(bn), d_A83=best["A83"], d_B129=best["B129"], site=site)


def main():
    bench = list(csv.DictReader(io.open(BENCHCSV, encoding="utf-8")))
    ref = {}
    for r in csv.DictReader(io.open(SURVEY, encoding="utf-8")):
        if r.get("has_basic") != "1":
            continue
        e = r["entry"]
        d = float(r["d_N_carboxylate"])
        if e not in ref or d < ref[e][0]:
            ref[e] = (d, r["entry_residue"])
    refsite = {}
    for e, (d, res) in ref.items():
        refsite[e] = ("A83" if res.startswith("A83") else "B129" if res.startswith("B129") else "other") if d <= CUT else "none"

    out_rows = []
    for arm in ARMS:
        samp = collections.defaultdict(dict)
        for r in csv.DictReader(io.open(P / ("data/cofold_prod/bench_armPX%s_samples.csv" % arm), encoding="utf-8")):
            samp[r["name"]][int(r["sample"])] = r
        for b in bench:
            name = "%s_%s" % (b["entry"], b["lig_code"])
            if name not in samp:
                continue
            for k, r in samp[name].items():
                pdb = PDBROOT / ("pdb_" + arm) / name / ("%s_sample_%d_model.pdb" % (name, k))
                if not pdb.is_file():
                    continue
                s = sample_site(pdb, b["smiles"])
                if s is None:
                    continue
                out_rows.append(dict(arm=arm, name=name, entry=b["entry"], sample=k, conf=float(r["confidence"]),
                                     success=int(r["success"]), n_heavy=int(b["n_heavy"]), **s))
    print("sample rows scored:", len(out_rows))
    cols = ["arm", "name", "entry", "sample", "conf", "success", "n_heavy", "n_basic", "d_A83", "d_B129", "site"]
    with io.open(P / "data/anchor/anchor_bench_samples.csv", "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore")
        w.writeheader()
        w.writerows(out_rows)

    rng = random.Random(20261210)
    for arm in ARMS:
        rows = [r for r in out_rows if r["arm"] == arm and r["n_basic"] > 0]
        names = sorted({r["name"] for r in rows})
        print("\n=== %s: %d compounds with a basic N (%d samples)" % (arm, len(names), len(rows)))
        # 1. sample-level
        sat = [r for r in rows if r["site"] != "none"]
        vio = [r for r in rows if r["site"] == "none"]
        f = lambda xs: (sum(x["success"] for x in xs), len(xs))
        a, n_a = f(sat)
        v, n_v = f(vio)
        print("  sample level: anchored %d/%d = %.1f%% success | NOT anchored %d/%d = %.1f%%" % (
            a, n_a, 100.0 * a / max(1, n_a), v, n_v, 100.0 * v / max(1, n_v)))
        # 2. selection
        by = collections.defaultdict(list)
        for r in rows:
            by[r["name"]].append(r)
        base = anch = 0
        moved = []
        pairs = []
        for n in names:
            xs = sorted(by[n], key=lambda r: -r["conf"])
            top = xs[0]
            cand = [x for x in xs if x["site"] != "none"]
            pick = cand[0] if cand else top
            base += top["success"]
            anch += pick["success"]
            pairs.append((top["success"], pick["success"]))
            if pick is not top:
                moved.append(n)
        b_ = sum(1 for x, y in pairs if x == 1 and y == 0)
        c_ = sum(1 for x, y in pairs if x == 0 and y == 1)
        print("  argmax %d/%d = %.1f%% | anchor-first %d/%d = %.1f%% | moved %d | wins %d losses %d | exact McNemar p = %.3f" % (
            base, len(names), 100.0 * base / len(names), anch, len(names), 100.0 * anch / len(names),
            len(moved), c_, b_, mcnemar_exact(b_, c_)))
        # trivial ablation: move the same number of compounds to a RANDOM other sample
        gains = []
        for _ in range(2000):
            pick_names = rng.sample(names, len(moved)) if moved else []
            g = 0
            for n in pick_names:
                xs = sorted(by[n], key=lambda r: -r["conf"])
                alt = rng.choice(xs[1:]) if len(xs) > 1 else xs[0]
                g += alt["success"] - xs[0]["success"]
            gains.append(g)
        gains.sort()
        print("  random-move ablation (same #moved): mean %+.2f, 95%% band [%+d, %+d]; observed %+d" % (
            sum(gains) / len(gains), gains[int(0.025 * len(gains))], gains[int(0.975 * len(gains))], anch - base))
        # 3. taxonomy of the argmax failures
        tax = collections.Counter()
        for n in names:
            top = sorted(by[n], key=lambda r: -r["conf"])[0]
            if top["success"]:
                tax["success"] += 1
                continue
            e = top["entry"]
            truth = refsite.get(e, "unknown")
            tax["FAIL pred=%s truth=%s" % (top["site"], truth)] += 1
        for k, v in sorted(tax.items(), key=lambda kv: -kv[1]):
            print("    %-44s %3d" % (k, v))
    print("-> data/anchor/anchor_bench_samples.csv")


if __name__ == "__main__":
    sys.exit(main())
