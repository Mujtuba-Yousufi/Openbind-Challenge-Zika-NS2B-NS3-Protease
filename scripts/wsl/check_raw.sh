#!/bin/bash
# Did the templates actually REACH the model, or were they silently dropped?
# of3 exits 0 on skipped work, so EXIT=0 and a correct pose count prove
# nothing about whether the template features were used.
W=$HOME/of3_work

echo "### the extra directory in the templates-on output:"
find $W/tmpl_onraw -mindepth 1 -maxdepth 1 | sed 's/^/  /'
echo "--- control:"
find $W/tmpl_off -mindepth 1 -maxdepth 1 | sed 's/^/  /'

echo
echo "### template evidence in the logs (on vs off):"
echo "  tmpl_onraw  mentions: $(grep -ic templ $W/tmpl_onraw.log)"
echo "  tmpl_off mentions: $(grep -ic templ $W/tmpl_off.log)"
echo "--- lines from the templates-on log:"
grep -i templ $W/tmpl_onraw.log | head -12 | sed 's/^/    /'

echo
echo "### do the POSES differ?  (ligand heavy atoms, same seed, same sample id)"
$HOME/.local/share/mamba/envs/of3/bin/python - <<'PY'
import glob, os
import numpy as np

def lig(p):
    xyz = []
    for l in open(p):
        if l.startswith(("ATOM", "HETATM")) and (l[21] == "C" or l[17:20].strip() == "LIG"):
            if (l[76:78].strip() or l[12:16].strip()[:1]).upper() != "H":
                xyz.append((float(l[30:38]), float(l[38:46]), float(l[46:54])))
    return np.array(xyz)

W = "<WSLHOME>/of3_work"
off = sorted(glob.glob(f"{W}/tmpl_off/**/*_model.pdb", recursive=True))
on = sorted(glob.glob(f"{W}/tmpl_onraw/**/*_model.pdb", recursive=True))
print("  off poses: %d   on poses: %d" % (len(off), len(on)))
if not off or not on:
    raise SystemExit("  missing poses")

A = [lig(p) for p in off]
B = [lig(p) for p in on]
print("  ligand atoms: off %s  on %s" % (A[0].shape, B[0].shape))

print("\n  sample-by-sample, SAME index (identical => templates ignored):")
for i, (a, b) in enumerate(zip(A, B)):
    if a.shape != b.shape:
        print("    %d: atom count differs %s vs %s" % (i, a.shape, b.shape))
        continue
    d = float(np.sqrt(((a - b) ** 2).sum(axis=1).mean()))
    print("    sample %d: RMSD(off,on) = %7.3f A %s"
          % (i, d, "<-- IDENTICAL" if d < 1e-6 else ""))

# also: protein CA, to see whether the template moved the receptor too
def ca(p):
    return np.array([(float(l[30:38]), float(l[38:46]), float(l[46:54]))
                     for l in open(p)
                     if l.startswith("ATOM") and l[12:16] == " CA " and l[21] != "C"])
pa, pb = ca(off[0]), ca(on[0])
if pa.shape == pb.shape:
    print("\n  protein CA RMSD(off,on), sample 0: %.3f A" %
          float(np.sqrt(((pa - pb) ** 2).sum(axis=1).mean())))
else:
    print("\n  protein CA counts differ: %s vs %s" % (pa.shape, pb.shape))
PY
