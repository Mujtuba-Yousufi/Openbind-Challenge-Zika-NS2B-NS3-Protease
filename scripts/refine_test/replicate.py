"""Pre-registered replication: vinardo in the pose's OWN co-folded pocket,
the variant available at inference, judged against a random pick from the same
pool.  Arm A (already read), arm D (independent), and the two POOLED into
10-pose pools, which is the shape of our production pool.
"""
from __future__ import annotations
import collections, io, json, pathlib
import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import rdMolAlign
RDLogger.DisableLog("rdApp.*")

HERE = pathlib.Path(__file__).resolve().parent
HIT = 1.5
RNG = np.random.default_rng(2026)


def read_scores(p):
    d = {}
    for ln in io.open(p, encoding="utf-8"):
        q = ln.split()
        if len(q) == 2 and q[1] != "NA":
            d[q[0]] = float(q[1])
    return d


def load(p):
    m = Chem.MolFromMolFile(str(p), removeHs=True, sanitize=True)
    return m if m is not None else Chem.MolFromMolFile(str(p), removeHs=True,
                                                       sanitize=False)


def moved(mol, R, t):
    m2 = Chem.Mol(mol)
    c = m2.GetConformer()
    new = np.array(c.GetPositions()) @ np.array(R).T + np.array(t)
    for i in range(m2.GetNumAtoms()):
        c.SetAtomPosition(i, new[i].tolist())
    return m2


def collect(dirname, arm):
    root = HERE / dirname
    man = json.loads(io.open(root / "manifest.json", encoding="utf-8").read())
    sc = read_scores(root / "start_vinardo.txt")
    pools = collections.defaultdict(list)
    for m in man:
        ref = load(root / "lig" / (m["entry"] + "_REF.sdf"))
        lig = load(root / "lig" / (m["tag"] + ".sdf"))
        if ref is None or lig is None or m["tag"] not in sc:
            continue
        try:
            r = rdMolAlign.CalcRMS(moved(lig, m["R"], m["t"]), ref)
        except Exception:                                  # noqa: BLE001
            continue
        pools[m["name"]].append(dict(rmsd=r, score=sc[m["tag"]], arm=arm))
    return pools


def report(label, pools):
    pools = {k: v for k, v in pools.items() if len(v) >= 2}
    n = len(pools)
    picked = sum(min(ps, key=lambda p: p["score"])["rmsd"] < HIT
                 for ps in pools.values())
    draws = np.array([sum(RNG.choice([p["rmsd"] for p in ps]) < HIT
                          for ps in pools.values()) for _ in range(400)])
    oracle = sum(min(p["rmsd"] for p in ps) < HIT for ps in pools.values())
    worst = sum(max(ps, key=lambda p: p["score"])["rmsd"] < HIT
                for ps in pools.values())
    z = (picked - draws.mean()) / draws.std(ddof=1)
    gap = oracle - draws.mean()
    cap = (picked - draws.mean()) / gap * 100 if gap > 0 else float("nan")
    print("%-26s pools=%3d  poses/pool=%.1f" % (label, n,
          np.mean([len(v) for v in pools.values()])))
    print("   random %5.1f   vinardo %3d   oracle %3d   | z = %+.2f, "
          "captures %4.1f%% of the gap" % (draws.mean(), picked, oracle, z, cap))
    print("   anti-selector (pick the WORST score): %d  <- must be below random"
          % worst)
    return picked, draws.mean(), oracle, z


A = collect("cf", "A")
D = collect("cfd", "D")
report("arm A", A)
report("arm D (replication)", D)

pooled = collections.defaultdict(list)
for src in (A, D):
    for k, v in src.items():
        pooled[k].extend(v)
report("arm A + D pooled", pooled)
