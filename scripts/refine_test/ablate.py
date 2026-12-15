"""The ablation: move each probe the SAME DISTANCE smina moved it, but in a
random direction.  Anything smina does beyond this is real direction.
"""
from __future__ import annotations
import io, json, pathlib
import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import rdMolAlign
RDLogger.DisableLog("rdApp.*")

HERE = pathlib.Path(__file__).resolve().parent
HIT, K, SEED = 1.5, 40, 7
man = json.loads(io.open(HERE/"manifest.json", encoding="utf-8").read())
rng = np.random.default_rng(SEED)


def rot(axis, ang):
    axis = axis/np.linalg.norm(axis)
    K3 = np.array([[0,-axis[2],axis[1]],[axis[2],0,-axis[0]],[-axis[1],axis[0],0]])
    return np.eye(3) + np.sin(ang)*K3 + (1-np.cos(ang))*(K3@K3)


def load(p):
    m = Chem.MolFromMolFile(str(p), removeHs=True, sanitize=True)
    return m if m is not None else Chem.MolFromMolFile(str(p), removeHs=True,
                                                       sanitize=False)


def shove(xyz, dist, rng, f_rot=0.7):
    """Rigid displacement of exactly `dist` RMSD, random direction."""
    if dist <= 1e-6:
        return xyz.copy()
    cen = xyz.mean(0); axis = rng.normal(size=3)
    lo, hi, want = 0.0, np.pi, f_rot*dist
    for _ in range(50):
        mid = .5*(lo+hi)
        mv = (xyz-cen) @ rot(axis, mid).T + cen
        if np.sqrt(((mv-xyz)**2).sum(1).mean()) < want: lo = mid
        else: hi = mid
    mv = (xyz-cen) @ rot(axis, .5*(lo+hi)).T + cen
    rem = dist**2 - ((mv-xyz)**2).sum(1).mean()
    if rem > 0:
        d = rng.normal(size=3); d /= np.linalg.norm(d)
        mv = mv + d*np.sqrt(rem)
    return mv


for method in ("vina", "vinardo"):
    d = HERE/("min_%s" % method)
    print("=== %s : smina vs the same-distance RANDOM move ===" % method)
    print("start  n   moved   hits: start  smina   random(mean of %d draws)" % K)
    tot = [0, 0, 0.0]
    for t in sorted({m["target"] for m in man}):
        g = [m for m in man if m["target"] == t]
        hs = hr = 0.0; h0 = 0; n = 0
        for m in g:
            ref = load(HERE/"probe"/("%s_ref.sdf" % m["entry"]))
            st  = load(HERE/"probe"/(m["tag"]+".sdf"))
            en  = load(d/(m["tag"]+".sdf"))
            if ref is None or st is None or en is None: continue
            try:
                r0 = rdMolAlign.CalcRMS(st, ref)
                r1 = rdMolAlign.CalcRMS(en, ref)
                mv = rdMolAlign.CalcRMS(en, st)      # how far smina moved it
            except Exception:
                continue
            n += 1; h0 += r0 < HIT; hs += r1 < HIT
            xyz = np.array(st.GetConformer().GetPositions())
            m2 = Chem.Mol(st); c2 = m2.GetConformer()
            cnt = 0
            for _ in range(K):
                p = shove(xyz, mv, rng)
                for i in range(m2.GetNumAtoms()):
                    c2.SetAtomPosition(i, p[i].tolist())
                cnt += rdMolAlign.CalcRMS(m2, ref) < HIT
            hr += cnt/K
        print("%4.1f  %3d  %5.2f    %3d      %3d      %6.1f"
              % (t, n, mv, h0, int(hs), hr))
        tot[0] += h0; tot[1] += int(hs); tot[2] += hr
    print("TOTAL                %3d      %3d      %6.1f" % tuple(tot))
    print("  smina beats the random-direction ablation by %+.1f hits\n"
          % (tot[1]-tot[2]))
