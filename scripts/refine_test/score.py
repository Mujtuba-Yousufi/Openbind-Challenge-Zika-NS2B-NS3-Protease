"""Did local minimisation move the probe TOWARD the crystal pose?"""
from __future__ import annotations
import io, json, pathlib, sys
import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import rdMolAlign
RDLogger.DisableLog("rdApp.*")

HERE = pathlib.Path(__file__).resolve().parent
HIT  = 1.5
man  = json.loads(io.open(HERE/"manifest.json", encoding="utf-8").read())


def rms_inplace(probe, ref):
    """Symmetry-aware RMSD with NO superposition (CalcRMS, not GetBestRMS)."""
    return rdMolAlign.CalcRMS(probe, ref)


def load(p):
    m = Chem.MolFromMolFile(str(p), removeHs=True, sanitize=True)
    if m is None:
        m = Chem.MolFromMolFile(str(p), removeHs=True, sanitize=False)
    return m


for method in ("vina", "vinardo"):
    d = HERE / ("min_%s" % method)
    recs = []
    for m in man:
        ref = load(HERE/"probe"/("%s_ref.sdf" % m["entry"]))
        start = load(HERE/"probe"/(m["tag"]+".sdf"))
        end = load(d/(m["tag"]+".sdf"))
        if ref is None or end is None or start is None:
            continue
        try:
            r0 = rms_inplace(start, ref)
            r1 = rms_inplace(end, ref)
        except Exception as e:                       # noqa: BLE001
            continue
        recs.append(dict(m, r0=r0, r1=r1))
    print("=== %s ===  n=%d" % (method, len(recs)))
    print("start  n   RMSD in -> out    moved    hits in -> out   net")
    for t in sorted({r["target"] for r in recs}):
        g = [r for r in recs if r["target"] == t]
        r0 = np.array([r["r0"] for r in g]); r1 = np.array([r["r1"] for r in g])
        h0 = int((r0 < HIT).sum()); h1 = int((r1 < HIT).sum())
        print("%4.1f  %3d  %5.2f -> %5.2f   %+5.2f    %3d -> %3d      %+d"
              % (t, len(g), r0.mean(), r1.mean(), (r1-r0).mean(), h0, h1, h1-h0))
    allr = np.array([(r["r0"], r["r1"]) for r in recs])
    print("TOTAL hits %d -> %d   (net %+d of %d probes)"
          % (int((allr[:,0] < HIT).sum()), int((allr[:,1] < HIT).sum()),
             int((allr[:,1] < HIT).sum()) - int((allr[:,0] < HIT).sum()), len(recs)))
    # the damage question, asked directly
    ok = [r for r in recs if r["r0"] < HIT]
    broke = [r for r in ok if r["r1"] >= HIT]
    print("DAMAGE: of %d probes that already scored, %d were pushed out (%.1f%%)"
          % (len(ok), len(broke), 100*len(broke)/max(len(ok), 1)))
    res = [r for r in recs if r["r0"] >= HIT]
    saved = [r for r in res if r["r1"] < HIT]
    print("RESCUE: of %d probes that did not score, %d were pulled in (%.1f%%)"
          % (len(res), len(saved), 100*len(saved)/max(len(res), 1)))
    print()
