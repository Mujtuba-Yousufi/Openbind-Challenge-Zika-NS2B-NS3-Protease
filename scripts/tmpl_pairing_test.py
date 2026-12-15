"""Is sample i of the ON arm PAIRED with sample i of the OFF arm?

This decides how every other number in this arm is read. If the two runs share
a diffusion noise draw per sample index (same seed, deterministic engine), then
off_i vs on_i isolates the template effect at fixed noise, and comparing it to
the within-run sample spread is the WRONG test -- the paired design removes the
very noise the within-run number contains. If they do not share it, the
within-run spread IS the floor and a smaller across number means nothing.

Free, decisive test on data already on disk: same-index vs cross-index.

    same  = median over i of  d(off_i, on_i)
    cross = median over i!=j of d(off_i, on_j)

Pairing carries information iff same << cross. [[reus-rng-streams-comparator-gate]]
warns that seeds do NOT reproduce CUDA runs in general, so this is checked here
rather than assumed from the seed being equal.

  python scripts/tmpl_pairing_test.py <off_root> <on_root> [n_compounds]
"""
from __future__ import annotations

import pathlib
import sys

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent / "tmpl_test"))
from pose_geom import deltas, parse  # noqa: E402


def samples(cdir: pathlib.Path) -> dict:
    out = {}
    for pdb in cdir.rglob("*_sample_*_model.pdb"):
        out[int(pdb.name.rsplit("_sample_", 1)[1].split("_")[0])] = pdb
    return out


def main(off_root: str, on_root: str, n_lim: str = "60") -> int:
    off, on = pathlib.Path(off_root), pathlib.Path(on_root)
    lim = int(n_lim)
    same = {"ca_B": [], "lig": []}
    cross = {"ca_B": [], "lig": []}
    n = 0
    for d in sorted(p for p in off.iterdir() if p.is_dir()):
        twin = on / d.name
        if not twin.is_dir():
            continue
        sa, sb = samples(d), samples(twin)
        ks = sorted(set(sa) & set(sb))
        if len(ks) < 3:
            continue
        pa = {k: parse(sa[k]) for k in ks}
        pb = {k: parse(sb[k]) for k in ks}
        s_acc = {f: [] for f in same}
        c_acc = {f: [] for f in same}
        for i in ks:
            for j in ks:
                r = deltas(pa[i], pb[j])
                if not r:
                    continue
                tgt = s_acc if i == j else c_acc
                for f in same:
                    tgt[f].append(r[f])
        for f in same:
            if s_acc[f] and c_acc[f]:
                same[f].append(float(np.median(s_acc[f])))
                cross[f].append(float(np.median(c_acc[f])))
        n += 1
        if n >= lim:
            break

    print("compounds: %d  (all %d x %d index combinations each)" % (n, 10, 10))
    for f, lab in (("ca_B", "NS3 (chain B) CA"), ("lig", "LIGAND in pocket")):
        s = np.array(same[f])
        c = np.array(cross[f])
        wins = int((s < c).sum())
        print("\n%s:" % lab)
        print("  same-index  off_i vs on_i   median %6.3f A" % np.median(s))
        print("  cross-index off_i vs on_j   median %6.3f A" % np.median(c))
        print("  ratio cross/same %.2fx ; same-index is closer in %d/%d compounds"
              % (np.median(c) / np.median(s), wins, len(s)))
        if wins >= 0.95 * len(s) and np.median(c) > 1.5 * np.median(s):
            print("  => PAIRED: the sample index carries a shared noise draw, so "
                  "off_i vs on_i isolates the template effect.")
        elif wins <= 0.6 * len(s):
            print("  => NOT PAIRED: index means nothing; the within-run spread "
                  "IS the floor.")
        else:
            print("  => AMBIGUOUS: do not read the across number as paired.")
    return 0


raise SystemExit(main(*sys.argv[1:4]))
