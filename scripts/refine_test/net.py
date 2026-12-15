"""Two questions the aggregate hid:
 1. what does blanket refinement do to a submission that is 72 % hits?
 2. can smina's own score tell a rescue from a damage BEFORE we see truth?
"""
from __future__ import annotations
import io, json, pathlib
import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import rdMolAlign
RDLogger.DisableLog("rdApp.*")

HERE = pathlib.Path(__file__).resolve().parent
HIT = 1.5
METHOD = "vinardo"
man = json.loads(io.open(HERE / "manifest.json", encoding="utf-8").read())

start_sc = {}
for ln in io.open(HERE / ("start_%s.txt" % METHOD), encoding="utf-8"):
    parts = ln.split()
    if len(parts) == 2:
        start_sc[parts[0]] = None if parts[1] == "NA" else float(parts[1])


def load(p):
    m = Chem.MolFromMolFile(str(p), removeHs=True, sanitize=True)
    return m if m is not None else Chem.MolFromMolFile(
        str(p), removeHs=True, sanitize=False)


def minimized_affinity(path):
    """MolFromMolFile ignores SDF data fields, so read the tag from the text."""
    txt = io.open(path, encoding="utf-8").read()
    key = "<minimizedAffinity>"
    if key not in txt:
        return None
    try:
        return float(txt.split(key, 1)[1].split()[0])
    except (IndexError, ValueError):
        return None


recs = []
d = HERE / ("min_%s" % METHOD)
for m in man:
    ref = load(HERE / "probe" / ("%s_ref.sdf" % m["entry"]))
    st = load(HERE / "probe" / (m["tag"] + ".sdf"))
    en = load(d / (m["tag"] + ".sdf"))
    if ref is None or st is None or en is None:
        continue
    try:
        r0 = rdMolAlign.CalcRMS(st, ref)
        r1 = rdMolAlign.CalcRMS(en, ref)
    except Exception:                                    # noqa: BLE001
        continue
    s0 = start_sc.get(m["tag"])
    s1 = minimized_affinity(d / (m["tag"] + ".sdf"))
    if s0 is None or s1 is None:
        continue
    recs.append(dict(m, r0=r0, r1=r1, ds=s1 - s0))

print("n = %d\n" % len(recs))

# --- 1. transition rates, by where the pose STARTS -----------------------
print("=== transition rates by starting RMSD ===")
bins = [(0.0, 1.5, "already a hit"), (1.5, 2.5, "near miss"), (2.5, 9.9, "far miss")]
rate = {}
for lo, hi, lab in bins:
    g = [r for r in recs if lo <= r["r0"] < hi]
    if not g:
        continue
    end_hit = sum(r["r1"] < HIT for r in g)
    rate[lab] = end_hit / len(g)
    print("%-14s n=%3d   end as hits: %3d  (%.0f%%)"
          % (lab, len(g), end_hit, 100 * end_hit / len(g)))

# --- 2. re-weight to OUR submission --------------------------------------
print("\n=== what that does to OUR 199 admissible poses ===")
OUR_HITS, OUR_MISS = 143, 56
keep = rate["already a hit"]
print("our %d hits x %.0f%% kept = %.1f  (%+.1f)"
      % (OUR_HITS, 100 * keep, OUR_HITS * keep, OUR_HITS * keep - OUR_HITS))
print("our misses average 3.4-3.8 A, so most sit in the FAR bin:")
for near_frac in (0.5, 0.35, 0.2):
    resc = OUR_MISS * (near_frac * rate["near miss"]
                       + (1 - near_frac) * rate["far miss"])
    tot = OUR_HITS * keep + resc
    print("  misses %2.0f%% near / %2.0f%% far -> rescued %4.1f   TOTAL %5.1f  (%+.1f)"
          % (100 * near_frac, 100 * (1 - near_frac), resc, tot, tot - OUR_HITS))

# --- 3. can the score gate it? -------------------------------------------
print("\n=== does smina's own score separate rescue from damage? ===")
dam = [r for r in recs if r["r0"] < HIT <= r["r1"]]
saf = [r for r in recs if r["r0"] < HIT and r["r1"] < HIT]
res = [r for r in recs if r["r0"] >= HIT > r["r1"]]
mis = [r for r in recs if r["r0"] >= HIT and r["r1"] >= HIT]
for lab, g in (("DAMAGED  (hit -> miss)", dam), ("kept     (hit -> hit)", saf),
               ("RESCUED  (miss -> hit)", res), ("still miss", mis)):
    if g:
        v = np.array([r["ds"] for r in g])
        print("%-24s n=%3d   d(score) mean %+6.2f  median %+6.2f"
              % (lab, len(g), v.mean(), float(np.median(v))))

print("\ngate 'take the minimised pose only if d(score) < T' (on THIS mixture):")
print("     T   accepted   rescues   damage    net")
for T in (0.0, -0.5, -1.0, -2.0, -3.0, -5.0):
    acc = [r for r in recs if r["ds"] < T]
    rk = sum(1 for r in acc if r["r0"] >= HIT > r["r1"])
    dk = sum(1 for r in acc if r["r0"] < HIT <= r["r1"])
    print("%6.1f   %5d      %5d     %5d   %+5d" % (T, len(acc), rk, dk, rk - dk))
