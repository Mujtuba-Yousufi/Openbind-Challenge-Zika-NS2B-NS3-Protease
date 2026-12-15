"""Does refinement help a CO-FOLDED pose in its OWN co-folded pocket?

Instrument validated against OpenStructure in cofold_validate.py
(r = 0.9997, same hit verdict on 99.7 % of 740 poses).
"""
from __future__ import annotations
import io, json, pathlib
import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import rdMolAlign
RDLogger.DisableLog("rdApp.*")

HERE = pathlib.Path(__file__).resolve().parent / "cf"
HIT = 1.5
METHOD = "vinardo"
man = json.loads(io.open(HERE / "manifest.json", encoding="utf-8").read())

start_sc = {}
for ln in io.open(HERE / ("start_%s.txt" % METHOD), encoding="utf-8"):
    p = ln.split()
    if len(p) == 2:
        start_sc[p[0]] = None if p[1] == "NA" else float(p[1])


def load(p):
    m = Chem.MolFromMolFile(str(p), removeHs=True, sanitize=True)
    return m if m is not None else Chem.MolFromMolFile(str(p), removeHs=True,
                                                       sanitize=False)


def minimized_affinity(path):
    txt = io.open(path, encoding="utf-8").read()
    key = "<minimizedAffinity>"
    if key not in txt:
        return None
    try:
        return float(txt.split(key, 1)[1].split()[0])
    except (IndexError, ValueError):
        return None


def moved(mol, R, t):
    m2 = Chem.Mol(mol)
    c = m2.GetConformer()
    new = np.array(c.GetPositions()) @ np.array(R).T + np.array(t)
    for i in range(m2.GetNumAtoms()):
        c.SetAtomPosition(i, new[i].tolist())
    return m2


d = HERE / ("min_%s" % METHOD)
recs = []
for m in man:
    ref = load(HERE / "lig" / (m["entry"] + "_REF.sdf"))
    st = load(HERE / "lig" / (m["tag"] + ".sdf"))
    en = load(d / (m["tag"] + ".sdf"))
    if ref is None or st is None or en is None:
        continue
    try:
        r0 = rdMolAlign.CalcRMS(moved(st, m["R"], m["t"]), ref)
        r1 = rdMolAlign.CalcRMS(moved(en, m["R"], m["t"]), ref)
        mv = rdMolAlign.CalcRMS(en, st)
    except Exception:                                       # noqa: BLE001
        continue
    s0, s1 = start_sc.get(m["tag"]), minimized_affinity(d / (m["tag"] + ".sdf"))
    recs.append(dict(m, r0=r0, r1=r1, mv=mv,
                     ds=(s1 - s0) if (s0 is not None and s1 is not None) else None))

print("n = %d poses, %d complexes\n" % (len(recs), len({r["name"] for r in recs})))
mv = np.array([r["mv"] for r in recs])
print("how far refinement moved a pose: median %.2f A, mean %.2f A, max %.2f A"
      % (float(np.median(mv)), float(mv.mean()), float(mv.max())))

print("\n=== transition rates, CO-FOLDED receptor ===")
bins = [(0.0, 1.5, "already a hit"), (1.5, 2.5, "near miss"), (2.5, 99, "far miss")]
rate = {}
for lo, hi, lab in bins:
    g = [r for r in recs if lo <= r["r0"] < hi]
    if not g:
        continue
    eh = sum(r["r1"] < HIT for r in g)
    rate[lab] = eh / len(g)
    dm = float(np.mean([r["r1"] - r["r0"] for r in g]))
    print("%-14s n=%3d   end as hits %3d (%2.0f%%)   mean dRMSD %+.2f A"
          % (lab, len(g), eh, 100 * eh / len(g), dm))

h0 = sum(r["r0"] < HIT for r in recs)
h1 = sum(r["r1"] < HIT for r in recs)
print("\nON THIS SET: hits %d -> %d  (%+d of %d)" % (h0, h1, h1 - h0, len(recs)))

print("\n=== re-weighted to OUR submission (143 hits, 56 misses) ===")
OUR_HITS, OUR_MISS = 143, 56
keep = rate["already a hit"]
for near in (0.56, 0.44, 0.30):
    resc = OUR_MISS * (near * rate["near miss"] + (1 - near) * rate["far miss"])
    tot = OUR_HITS * keep + resc
    print("  misses %2.0f%% near -> kept %5.1f + rescued %4.1f = %5.1f  (%+.1f)"
          % (100 * near, OUR_HITS * keep, resc, tot, tot - OUR_HITS))

gd = [r for r in recs if r["ds"] is not None]
if gd:
    print("\n=== score gate on d(affinity) ===")
    for lab, sel in (("DAMAGED (hit->miss)", lambda r: r["r0"] < HIT <= r["r1"]),
                     ("kept    (hit->hit) ", lambda r: r["r0"] < HIT and r["r1"] < HIT),
                     ("RESCUED (miss->hit)", lambda r: r["r0"] >= HIT > r["r1"]),
                     ("still miss         ", lambda r: r["r0"] >= HIT and r["r1"] >= HIT)):
        g = [r for r in gd if sel(r)]
        if g:
            v = np.array([r["ds"] for r in g])
            print("%-20s n=%3d  d(score) median %+7.2f" % (lab, len(g), float(np.median(v))))
