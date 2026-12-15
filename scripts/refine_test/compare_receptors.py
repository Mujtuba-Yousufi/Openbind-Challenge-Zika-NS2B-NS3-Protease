"""Same poses, same refinement, same metric.  Only the receptor differs."""
from __future__ import annotations
import io, json, pathlib
import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import rdMolAlign
RDLogger.DisableLog("rdApp.*")

HERE = pathlib.Path(__file__).resolve().parent
CF, CFX = HERE / "cf", HERE / "cfx"
HIT, METHOD = 1.5, "vinardo"
man = json.loads(io.open(CF / "manifest.json", encoding="utf-8").read())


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


rows = []
for m in man:
    ref = load(CF / "lig" / (m["entry"] + "_REF.sdf"))
    st = load(CF / "lig" / (m["tag"] + ".sdf"))
    e_cf = load(CF / ("min_%s" % METHOD) / (m["tag"] + ".sdf"))
    e_cx = load(CFX / ("min_%s" % METHOD) / (m["tag"] + ".sdf"))
    if None in (ref, st, e_cf, e_cx):
        continue
    try:
        r0 = rdMolAlign.CalcRMS(moved(st, m["R"], m["t"]), ref)
        r_cf = rdMolAlign.CalcRMS(moved(e_cf, m["R"], m["t"]), ref)
        r_cx = rdMolAlign.CalcRMS(e_cx, ref)          # already in crystal frame
        mv_cf = rdMolAlign.CalcRMS(e_cf, st)
        mv_cx = rdMolAlign.CalcRMS(e_cx, moved(st, m["R"], m["t"]))
    except Exception:                                  # noqa: BLE001
        continue
    rows.append((r0, r_cf, r_cx, mv_cf, mv_cx))

a = np.array(rows)
print("n = %d poses\n" % len(a))
print("how far the SAME pose moves when minimised:")
print("   in its own CO-FOLDED pocket : median %.2f A" % float(np.median(a[:, 3])))
print("   in the matched CRYSTAL pocket: median %.2f A" % float(np.median(a[:, 4])))

print("\n                       co-folded receptor      crystal receptor")
print("start            n     end hits   dRMSD      end hits   dRMSD")
bins = [(0.0, 1.5, "already a hit"), (1.5, 2.5, "near miss"), (2.5, 99, "far miss")]
rate = {}
for lo, hi, lab in bins:
    g = a[(a[:, 0] >= lo) & (a[:, 0] < hi)]
    if not len(g):
        continue
    hcf = int((g[:, 1] < HIT).sum())
    hcx = int((g[:, 2] < HIT).sum())
    rate[lab] = (hcf / len(g), hcx / len(g))
    print("%-14s %4d   %4d (%2.0f%%) %+6.2f   %4d (%2.0f%%) %+6.2f"
          % (lab, len(g), hcf, 100*hcf/len(g), float((g[:, 1]-g[:, 0]).mean()),
             hcx, 100*hcx/len(g), float((g[:, 2]-g[:, 0]).mean())))

h0 = int((a[:, 0] < HIT).sum())
print("\nTOTAL hits  start %d  ->  co-folded %d (%+d)   crystal %d (%+d)"
      % (h0, int((a[:, 1] < HIT).sum()), int((a[:, 1] < HIT).sum())-h0,
         int((a[:, 2] < HIT).sum()), int((a[:, 2] < HIT).sum())-h0))

print("\n=== projected onto OUR 199 admissible poses (143 hits / 56 misses) ===")
for which, idx in (("co-folded receptor (what we could actually ship)", 0),
                   ("crystal receptor (upper bound, needs the answer)", 1)):
    keep = rate["already a hit"][idx]
    print("  %s" % which)
    for near in (0.56, 0.44, 0.30):
        resc = 56 * (near*rate["near miss"][idx] + (1-near)*rate["far miss"][idx])
        tot = 143*keep + resc
        print("     misses %2.0f%% near -> %5.1f  (%+.1f vs 143)"
              % (100*near, tot, tot-143))
