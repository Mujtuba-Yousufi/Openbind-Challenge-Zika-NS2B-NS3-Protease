"""Instrument check: does my pocket-superposed, symmetry-corrected RMSD
reproduce the OpenStructure BiSyRMSD already stored for arm A?

If it does not, nothing measured with it afterwards means anything.
"""
from __future__ import annotations
import csv, io, json, pathlib
import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import rdMolAlign
RDLogger.DisableLog("rdApp.*")

PROJ = pathlib.Path(__file__).resolve().parents[2]
HERE = pathlib.Path(__file__).resolve().parent / "cf"
man = json.loads(io.open(HERE / "manifest.json", encoding="utf-8").read())

ost = {}
for r in csv.DictReader(io.open(PROJ / "data/cofold_prod/bench_oracle_AD150.csv",
                                encoding="utf-8")):
    if r["arm"] != "A":
        continue
    v = r["BiSyRMSD"]
    if v not in ("", "nan", "NA", None):
        ost[(r["name"], int(r["sample"]))] = float(v)
print("OST BiSyRMSD values for arm A: %d" % len(ost))


def load(p):
    m = Chem.MolFromMolFile(str(p), removeHs=True, sanitize=True)
    return m if m is not None else Chem.MolFromMolFile(str(p), removeHs=True,
                                                       sanitize=False)


def moved(mol, R, t):
    m2 = Chem.Mol(mol)
    c = m2.GetConformer()
    xyz = np.array(c.GetPositions())
    new = xyz @ np.array(R).T + np.array(t)
    for i in range(m2.GetNumAtoms()):
        c.SetAtomPosition(i, new[i].tolist())
    return m2


rows = []
for m in man:
    key = (m["name"], m["sample"])
    if key not in ost:
        continue
    ref = load(HERE / "lig" / (m["entry"] + "_REF.sdf"))
    lig = load(HERE / "lig" / (m["tag"] + ".sdf"))
    if ref is None or lig is None:
        continue
    try:
        mine = rdMolAlign.CalcRMS(moved(lig, m["R"], m["t"]), ref)
    except Exception:                                      # noqa: BLE001
        continue
    rows.append((m["tag"], mine, ost[key]))

a = np.array([[r[1], r[2]] for r in rows])
d = a[:, 0] - a[:, 1]
print("paired n = %d" % len(rows))
print("mine vs OST: median diff %+.3f A   mean |diff| %.3f A   max |diff| %.3f A"
      % (float(np.median(d)), float(np.abs(d).mean()), float(np.abs(d).max())))
print("correlation r = %.4f" % float(np.corrcoef(a[:, 0], a[:, 1])[0, 1]))
agree = int((np.abs(d) < 0.25).sum())
print("within 0.25 A of OST: %d/%d (%.1f%%)" % (agree, len(d), 100 * agree / len(d)))
h_mine = int((a[:, 0] < 1.5).sum())
h_ost = int((a[:, 1] < 1.5).sum())
same = int(((a[:, 0] < 1.5) == (a[:, 1] < 1.5)).sum())
print("hit calls: mine %d, OST %d, SAME VERDICT on %d/%d (%.1f%%)"
      % (h_mine, h_ost, same, len(d), 100 * same / len(d)))
worst = sorted(rows, key=lambda r: -abs(r[1] - r[2]))[:5]
print("worst disagreements:")
for t, mi, o in worst:
    print("  %-22s mine %6.2f  OST %6.2f" % (t, mi, o))
