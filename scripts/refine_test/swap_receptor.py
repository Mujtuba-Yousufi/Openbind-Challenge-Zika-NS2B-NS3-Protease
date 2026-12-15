"""One variable: the RECEPTOR.

Identical ligand poses, identical refinement, identical metric -- but minimised
against the compound's own CRYSTAL pocket instead of the co-folded one.  The
library structures are already in a common aligned frame, and cofold_prep
stored the transform from each prediction's frame into it, so the poses can be
moved there exactly.
"""
from __future__ import annotations
import io, json, pathlib
import numpy as np
from rdkit import Chem, RDLogger
RDLogger.DisableLog("rdApp.*")

PROJ = pathlib.Path(__file__).resolve().parents[2]
ALIGNED = PROJ / "data" / "library" / "aligned"
HERE = pathlib.Path(__file__).resolve().parent
CF = HERE / "cf"
OUT = HERE / "cfx"
(OUT / "rec").mkdir(parents=True, exist_ok=True)
(OUT / "lig").mkdir(parents=True, exist_ok=True)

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


done_rec = set()
n = 0
for m in man:
    entry = m["entry"]
    if entry not in done_rec:
        src = ALIGNED / (entry + ".pdb")
        lines = [l for l in io.open(src, encoding="utf-8").read().splitlines()
                 if l.startswith(("ATOM", "TER")) and l[17:20].strip() != "LIG"]
        io.open(OUT / "rec" / (entry + ".pdb"), "w", encoding="utf-8").write(
            "\n".join(lines) + "\nEND\n")
        done_rec.add(entry)
    lig = load(CF / "lig" / (m["tag"] + ".sdf"))
    if lig is None:
        continue
    Chem.MolToMolFile(moved(lig, m["R"], m["t"]),
                      str(OUT / "lig" / (m["tag"] + ".sdf")))
    n += 1

io.open(OUT / "manifest.json", "w", encoding="utf-8").write(json.dumps(man))
print("wrote %d poses in the crystal frame over %d crystal receptors"
      % (n, len(done_rec)))
