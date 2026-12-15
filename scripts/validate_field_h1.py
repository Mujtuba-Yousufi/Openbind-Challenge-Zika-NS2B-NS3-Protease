"""H1/H2: does ensemble consistency rank the TRUE crystal pose above decoys?

Leave-one-out over the 180 site-0 crystals. For each, score its own ligand with
its entry removed from the field, then score decoys made by translating and
rotating that same ligand, and ask whether the true pose wins.

This is the cheap sanity gate, and it is deliberately labelled as such: a
translated ligand drives atoms into protein, so a field that is merely "where
there is room" would pass. Passing H1 is necessary, not sufficient. The real
test is H4 on realistic candidate poses.

H2 repeats it with chemical twins (Tanimoto > cut) also removed, which is what
separates scaffold memory from pocket shape.
"""
from __future__ import annotations

import argparse
import pathlib
import sys

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from rerank_consistency import (CANON_POCKET, cfd_score, cfp_score,  # noqa: E402
                                contact_profile, density_ref, excluded_for,
                                field_arrays, load_field, read_complex,
                                score_pose, size_matched)

# cfd/cfs are PREREG2's H5. They ride the same leave-one-out harness as H1 so
# the sanity line (>= 90 % vs a 2 A translated decoy) is identical, not a new
# one chosen to suit them.
SCORES = ("cov", "occ", "con", "cov_typed", "cfp", "cfd", "cfs")


def rot(axis, deg):
    axis = np.asarray(axis, float)
    axis = axis / np.linalg.norm(axis)
    a = np.radians(deg)
    x, y, z = axis
    c, s, C = np.cos(a), np.sin(a), 1 - np.cos(a)
    return np.array([[x*x*C+c, x*y*C-z*s, x*z*C+y*s],
                     [y*x*C+z*s, y*y*C+c, y*z*C-x*s],
                     [z*x*C-y*s, z*y*C+x*s, z*z*C+c]])


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--npz", required=True)
    ap.add_argument("--library-csv", required=True)
    ap.add_argument("--sdf", required=True)
    ap.add_argument("--aligned-dir", required=True)
    ap.add_argument("--holdout-tanimoto", type=float, default=None)
    ap.add_argument("--shift", type=float, default=2.0)
    ap.add_argument("--entries", default=None,
                    help="file of entry codes: restrict the QUERY loop to "
                         "these. The field is unchanged, so this reports the "
                         "same statistic on a sub-population (PREREG3 H11).")
    args = ap.parse_args()

    field, gen = load_field(args.npz, args.library_csv, args.sdf)
    only = None
    if args.entries:
        only = {l.strip() for l in open(args.entries, encoding="utf-8")
                if l.strip()}
    adir = pathlib.Path(args.aligned_dir)
    rng = np.random.default_rng(11)

    # ensemble contact profiles
    profs, owners = [], []
    for e in field:
        p = adir / f"{e}.pdb"
        if not p.exists():
            continue
        lig, _lc, rec, _ca = read_complex(p)
        if len(lig):
            profs.append(contact_profile(lig, rec))
            owners.append(e)
    P = np.array(profs)

    tag = ("entry only" if args.holdout_tanimoto is None
           else f"entry + Tanimoto > {args.holdout_tanimoto}")
    print(f"H1/H2 holdout: {tag};  decoys: translate {args.shift} A, "
          f"rotate 90 and 180 deg about the centroid")
    print(f"field: {len(field)} ligands; profiles: {P.shape}")
    if only is not None:
        print(f"QUERY SET restricted to {len(only)} entries "
              f"({args.entries}); the field is unchanged")

    wins = {k: {"trans": [0, 0], "rot90": [0, 0], "rot180": [0, 0]}
            for k in SCORES}
    margins = {k: [] for k in SCORES}
    excl_sizes, true_vals = [], {k: [] for k in SCORES}

    for n, e in enumerate(field, 1):
        if only is not None and e not in only:
            continue
        p = adir / f"{e}.pdb"
        if not p.exists():
            continue
        lig, lcls, rec, _ca = read_complex(p)
        if len(lig) < 5:
            continue
        ex = excluded_for(e, field[e]["fp"], field, args.holdout_tanimoto)
        excl_sizes.append(len(ex))
        F, Fcls, kept = field_arrays(field, ex)
        sel = [i for i, o in enumerate(owners) if o not in ex]
        if not sel or not len(F):
            continue
        with np.errstate(all="ignore"):
            med = np.nanmedian(P[sel], axis=0)
            iqr = (np.nanpercentile(P[sel], 75, axis=0)
                   - np.nanpercentile(P[sel], 25, axis=0))

        dref = density_ref(P, sel)
        sref = density_ref(P, size_matched(sel, owners, field, len(lig)))

        def full(L):
            s = score_pose(L, lcls, F, Fcls)
            prof = contact_profile(L, rec)
            s["cfp"] = cfp_score(prof, med, iqr)
            s["cfd"] = cfd_score(prof, dref)
            s["cfs"] = cfd_score(prof, sref)
            return s

        s_true = full(lig)
        for k in SCORES:
            if k in s_true and not np.isnan(s_true[k]):
                true_vals[k].append(s_true[k])

        cen = lig.mean(axis=0)
        d = rng.normal(size=3)
        d /= np.linalg.norm(d)
        variants = {
            "trans": lig + d * args.shift,
            "rot90": (rot(rng.normal(size=3), 90.0) @ (lig - cen).T).T + cen,
            "rot180": (rot(rng.normal(size=3), 180.0) @ (lig - cen).T).T + cen,
        }
        for name, L in variants.items():
            s_d = full(L)
            for k in SCORES:
                if k not in s_true or k not in s_d:
                    continue
                a, b = s_true[k], s_d[k]
                if np.isnan(a) or np.isnan(b):
                    continue
                wins[k][name][1] += 1
                if a > b:
                    wins[k][name][0] += 1
                if name == "trans":
                    margins[k].append(a - b)
        if n % 40 == 0:
            print(f"  {n}/{len(field)}", flush=True)

    print(f"\nfield entries excluded per query: median "
          f"{np.median(excl_sizes):.0f} of {len(field)} "
          f"(max {max(excl_sizes)})")
    print()
    print(f"{'score':>10} {'true median':>12} "
          f"{'vs translate':>13} {'vs rot90':>10} {'vs rot180':>10}  H1")
    verdicts = {}
    for k in SCORES:
        if not wins[k]["trans"][1]:
            continue
        r = {nm: 100.0 * v[0] / v[1] if v[1] else float("nan")
             for nm, v in wins[k].items()}
        tv = np.median(true_vals[k]) if true_vals[k] else float("nan")
        ok = r["trans"] >= 90.0
        verdicts[k] = ok
        print(f"{k:>10} {tv:>12.3f} {r['trans']:>12.1f}% "
              f"{r['rot90']:>9.1f}% {r['rot180']:>9.1f}%  "
              f"{'PASS' if ok else 'FAIL'}  "
              f"(n={wins[k]['trans'][1]})")
    print()
    for k in SCORES:
        if margins[k]:
            m = np.array(margins[k])
            print(f"  {k:>10} true - translated: median {np.median(m):+.3f}, "
                  f"10th {np.percentile(m, 10):+.3f}")
    kept_names = [k for k, v in verdicts.items() if v]
    print(f"\nH1 survivors ({tag}): {kept_names or 'NONE'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
