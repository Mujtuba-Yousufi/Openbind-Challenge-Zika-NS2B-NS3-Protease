"""The confound: our production selection is already GATE-FIRST (pb22, then
the d_cat site bound).  If vinardo is just detecting clashes, the gates already
do that and the gain vanishes where it would actually be applied.

So re-run the selector INSIDE the gated candidate set, which is the only set it
would ever see in production.
"""
from __future__ import annotations
import collections, csv, io, json, pathlib
import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import rdMolAlign
RDLogger.DisableLog("rdApp.*")

PROJ = pathlib.Path(__file__).resolve().parents[2]
HERE = pathlib.Path(__file__).resolve().parent
HIT, D_CAT_MAX = 1.5, 11.83
RNG = np.random.default_rng(99)

pb = {}
for r in csv.DictReader(io.open(PROJ / "data/cofold_prod/bench_pb_pool.csv",
                                encoding="utf-8")):
    try:
        dc = float(r["d_cat"]) if r["d_cat"] not in ("", "nan") else 99.0
    except ValueError:
        dc = 99.0
    pb[(r["name"], int(r["sample"]))] = (r["pb22"] == "1", r["pb18"] == "1", dc,
                                         float(r["confidence"]))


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


sc = {}
for ln in io.open(HERE / "cf" / "start_vinardo.txt", encoding="utf-8"):
    q = ln.split()
    if len(q) == 2 and q[1] != "NA":
        sc[q[0]] = float(q[1])

man = json.loads(io.open(HERE / "cf" / "manifest.json", encoding="utf-8").read())
pools = collections.defaultdict(list)
for m in man:
    key = (m["name"], m["sample"])
    if key not in pb or m["tag"] not in sc:
        continue
    ref = load(HERE / "cf" / "lig" / (m["entry"] + "_REF.sdf"))
    lig = load(HERE / "cf" / "lig" / (m["tag"] + ".sdf"))
    if ref is None or lig is None:
        continue
    try:
        r = rdMolAlign.CalcRMS(moved(lig, m["R"], m["t"]), ref)
    except Exception:                                       # noqa: BLE001
        continue
    ok22, ok18, dc, conf = pb[key]
    pools[m["name"]].append(dict(rmsd=r, score=sc[m["tag"]], pb22=ok22,
                                 pb18=ok18, d_cat=dc, conf=conf))


def report(label, sel):
    ps = {k: [p for p in v if sel(p)] for k, v in pools.items()}
    ps = {k: v for k, v in ps.items() if len(v) >= 2}
    if not ps:
        print("%-34s no pools survive" % label)
        return
    n = len(ps)
    vin = sum(min(v, key=lambda p: p["score"])["rmsd"] < HIT for v in ps.values())
    cf = sum(max(v, key=lambda p: p["conf"])["rmsd"] < HIT for v in ps.values())
    draws = np.array([sum(RNG.choice([p["rmsd"] for p in v]) < HIT
                          for v in ps.values()) for _ in range(400)])
    orc = sum(min(p["rmsd"] for p in v) < HIT for v in ps.values())
    z = (vin - draws.mean()) / draws.std(ddof=1)
    gap = orc - draws.mean()
    print("%-34s pools=%3d  mean size %.1f" % (label, n,
          np.mean([len(v) for v in ps.values()])))
    print("    random %5.1f | confidence %3d | vinardo %3d | oracle %3d "
          "| z=%+.2f  captures %4.1f%%"
          % (draws.mean(), cf, vin, orc, z,
             100 * (vin - draws.mean()) / gap if gap > 0 else float("nan")))


report("all poses (as read earlier)", lambda p: True)
report("pb22 only  <- production gate", lambda p: p["pb22"])
report("pb22 + d_cat <= 11.83  <- full gate",
       lambda p: p["pb22"] and p["d_cat"] <= D_CAT_MAX)
report("pb18 only", lambda p: p["pb18"])
