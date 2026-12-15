"""Can a physics score pick the right pose out of a pool?

Every selector tried so far has failed (confidence is worse than random, medoid
closed, a third engine is a coin flip).  Physics rescoring is the family that
was never tested.  Judged against BOTH ablations that matter: a random pick
from the same pool, and the oracle.
"""
from __future__ import annotations
import io, json, pathlib, collections
import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import rdMolAlign
RDLogger.DisableLog("rdApp.*")

HERE = pathlib.Path(__file__).resolve().parent
CF, CFX = HERE / "cf", HERE / "cfx"
HIT = 1.5
man = json.loads(io.open(CF / "manifest.json", encoding="utf-8").read())


def read_scores(p):
    d = {}
    for ln in io.open(p, encoding="utf-8"):
        q = ln.split()
        if len(q) == 2 and q[1] != "NA":
            d[q[0]] = float(q[1])
    return d


own = read_scores(CFX / "score_own.txt")
cofold = read_scores(CF / "start_vinardo.txt")   # own CO-FOLDED pocket
fixed = read_scores(CFX / "score_fixed.txt")


def load(p):
    m = Chem.MolFromMolFile(str(p), removeHs=True, sanitize=True)
    return m if m is not None else Chem.MolFromMolFile(str(p), removeHs=True,
                                                       sanitize=False)


def minaff(p):
    t = io.open(p, encoding="utf-8").read()
    k = "<minimizedAffinity>"
    if k not in t:
        return None
    try:
        return float(t.split(k, 1)[1].split()[0])
    except (IndexError, ValueError):
        return None


pools = collections.defaultdict(list)
for m in man:
    ref = load(CF / "lig" / (m["entry"] + "_REF.sdf"))
    lig = load(CFX / "lig" / (m["tag"] + ".sdf"))     # already in crystal frame
    if ref is None or lig is None:
        continue
    try:
        r = rdMolAlign.CalcRMS(lig, ref)
    except Exception:                                  # noqa: BLE001
        continue
    pools[m["name"]].append(dict(
        tag=m["tag"], sample=m["sample"], rmsd=r,
        s_own=own.get(m["tag"]), s_fixed=fixed.get(m["tag"]),
        s_cofold=cofold.get(m["tag"]),
        s_min=minaff(CFX / "min_vinardo" / (m["tag"] + ".sdf"))))

pools = {k: v for k, v in pools.items() if len(v) >= 2}
print("%d pools, %d poses\n" % (len(pools), sum(len(v) for v in pools.values())))


def evaluate(key, label):
    hits = n = 0
    for name, ps in pools.items():
        cand = [p for p in ps if p[key] is not None]
        if not cand:
            continue
        n += 1
        hits += min(cand, key=lambda p: p[key])["rmsd"] < HIT
    return hits, n


print("selector                         pools   hits    rate")
rows = [("s_cofold", "vinardo, own CO-FOLDED pocket"),
        ("s_own", "vinardo, own crystal pocket"),
        ("s_fixed", "vinardo, ONE generic pocket (7ZNO)"),
        ("s_min", "minimise then rescore, own pocket")]
for key, lab in rows:
    h, n = evaluate(key, lab)
    print("%-32s %5d %6d  %5.1f%%" % (lab, n, h, 100 * h / max(n, 1)))

# ablations
rand = []
rng = np.random.default_rng(11)
for _ in range(200):
    h = sum(rng.choice([p["rmsd"] for p in ps]) < HIT for ps in pools.values())
    rand.append(h)
rand = np.array(rand)
first = sum(min(ps, key=lambda p: p["sample"])["rmsd"] < HIT for ps in pools.values())
oracle = sum(min(p["rmsd"] for p in ps) < HIT for ps in pools.values())
print("%-32s %5d %6.1f  %5.1f%%   <- ABLATION (random pick)"
      % ("random pose from the pool", len(pools), rand.mean(),
         100 * rand.mean() / len(pools)))
print("%-32s %5d %6d  %5.1f%%" % ("sample 0 (arbitrary)", len(pools), first,
                                  100 * first / len(pools)))
print("%-32s %5d %6d  %5.1f%%   <- CEILING" % ("oracle (best in pool)",
                                               len(pools), oracle,
                                               100 * oracle / len(pools)))

h_own, n_own = evaluate("s_own", "")
z = (h_own - rand.mean()) / rand.std(ddof=1)
print("\nvinardo(own) vs random ablation: %+.1f hits, z = %+.2f" % (h_own - rand.mean(), z))
h_cf, _ = evaluate("s_cofold", "")
print("vinardo(co-folded) vs random   : %+.1f hits, z = %+.2f"
      % (h_cf - rand.mean(), (h_cf - rand.mean()) / rand.std(ddof=1)))
h_fx, _ = evaluate("s_fixed", "")
print("vinardo(generic) vs random     : %+.1f hits, z = %+.2f"
      % (h_fx - rand.mean(), (h_fx - rand.mean()) / rand.std(ddof=1)))

# does the score correlate with accuracy at all, within a pool?
cors = []
for ps in pools.values():
    c = [(p["s_own"], p["rmsd"]) for p in ps if p["s_own"] is not None]
    if len(c) >= 4:
        a = np.array(c)
        if a[:, 0].std() > 1e-9 and a[:, 1].std() > 1e-9:
            cors.append(np.corrcoef(a[:, 0], a[:, 1])[0, 1])
print("\nwithin-pool correlation(score, rmsd): mean %+.3f over %d pools"
      % (float(np.mean(cors)), len(cors)))
print("(positive = lower score goes with lower RMSD = the selector works)")
