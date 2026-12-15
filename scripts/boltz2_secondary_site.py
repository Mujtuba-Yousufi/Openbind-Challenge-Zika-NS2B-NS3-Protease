"""Where is Boltz-2's 'persistent secondary site' relative to the library's ligand sites?  (PLAN.md F250)

F40-F42 found ten compounds for which Boltz-2 returns the ligand at one off-site location in
every sample (closest pb18 pose 18.8-22.8 A from the catalytic serine).  This places those raw
Boltz-2 poses in the library's common frame and measures them against the library's site-4 and
site-1 centroids and the Ser135 OG.

Frame join: the raw Boltz-2 prediction's receptor CAs are paired to a library aligned receptor
by sequence (crystal_core_check.join_frames, the project's own join) and the ligand centroid is
carried back with the inverse transform.  Reads the raw Boltz-2 outputs, not data/cofold_prod/
submission (which holds the in-site repaired poses).

Reference receptor: data/library/aligned/7IAE.pdb (the aligned receptors share one frame).
"""
import csv
import io
import math
import pathlib
import sys

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from build_template_library import read_complex  # noqa: E402
from crystal_core_check import join_frames  # noqa: E402

P = pathlib.Path(__file__).resolve().parents[1]
RAW = pathlib.Path(r"<WINHOME>/boltz_prod/out/boltz_results_inputs/predictions")
REF = P / "data/library/aligned/7IAE.pdb"
TEN = "118 122 183 217 223 250 266 296 391 400".split()
GATE = 11.83


def og_b135(pdb):
    for line in io.open(pdb, encoding="utf-8", errors="replace"):
        if (line.startswith("ATOM") and line[12:16].strip() == "OG" and line[17:20] == "SER"
                and line[21] == "B" and line[22:26].strip() == "135"):
            return np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])
    raise KeyError("no B135 OG in %s" % pdb)


with io.open(P / "data/library/library.csv", encoding="utf-8") as fh:
    lib = list(csv.DictReader(fh))
cent = lambda site: np.mean([[float(x) for x in r["lig_centroid"].split()] for r in lib if r["site"] == site], axis=0)
c4, c1, og = cent("4"), cent("1"), og_b135(REF)
print("library site-4 centroid is %.1f A from the Ser135 OG; site 1 is %.1f A (n = 7 and 2 entries)" %
      (np.linalg.norm(c4 - og), np.linalg.norm(c1 - og)))
print("\ncompound  fit  | model_0: d(Ser OG)  d(site 4)  d(site 1) | best of 5 models: d(site 4)")
rows = []
for n in TEN:
    name = "blind_challenge_%s" % n
    d = {}
    for m in range(5):
        pdb = RAW / name / ("%s_model_%d.pdb" % (name, m))
        j = join_frames(pdb, REF)
        if j is None:
            raise RuntimeError("frame join failed for %s model %d" % (name, m))
        R, t, fit, npair, _meth, _ident = j
        lig = read_complex(pdb)[2]
        ctr = R.T @ (lig.mean(axis=0) - t)           # ours -> library frame (inverse of apply_rt)
        d[m] = (fit, float(np.linalg.norm(ctr - og)), float(np.linalg.norm(ctr - c4)), float(np.linalg.norm(ctr - c1)))
    rows.append((n, d))
    f, s, a, b = d[0]
    print("  %s   %.2f |          %5.1f      %5.1f      %5.1f   |          %5.1f   %s" % (
        n, f, s, a, b, min(d[m][2] for m in d), "in-site (<= %.2f)" % GATE if s <= GATE else "OFF-SITE"))
off = [(n, d) for n, d in rows if d[0][1] > GATE]
ins = [(n, d) for n, d in rows if d[0][1] <= GATE]
print("\nmodel_0 off-site: %d (%s); in-site: %d (%s)" % (len(off), " ".join(n for n, _ in off), len(ins), " ".join(n for n, _ in ins)))
if off:
    a4 = [d[0][2] for _, d in off]
    a1 = [d[0][3] for _, d in off]
    fits = [d[0][0] for _, d in rows]
    print("off-site model_0: d(site 4) %.1f-%.1f A, d(site 1) %.1f-%.1f A; fit over all ten %.2f-%.2f A" %
          (min(a4), max(a4), min(a1), max(a1), min(fits), max(fits)))
