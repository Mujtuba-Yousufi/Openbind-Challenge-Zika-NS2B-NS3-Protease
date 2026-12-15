"""Do the submitted 400 poses sit where real ZIKV protease ligands actually sit?

An independent read on the submission that needs no blinded reference. 193
aligned holo depositions of this target are on disk, already in one frame
(`data/library/ligand_coords_aligned.npz`). This maps each submitted ligand
centroid into that same frame and compares the two clouds.

What it can and cannot say: overlap with the reference cloud does NOT prove
BiSyRMSD < 1.5 A -- the orientation can still be wrong. But *non*-overlap would
be decisive evidence against the submission, and tight overlap bounds how much
of the loss can be sub-site selection rather than orientation.

Pairing is by MOTIF-anchored offset, never by residue number, and every
superposition is gated on its own fit RMSD
(`residue-number-pairing-blind-to-offset`).

READ-ONLY.

Usage:
  python scripts/submission_vs_references.py
"""
from __future__ import annotations

import csv
import pathlib
import statistics
import sys

import gemmi
import numpy as np

PROJECT = pathlib.Path(__file__).resolve().parent.parent
D = PROJECT / "data/cofold_prod"
SUB = D / "submission"
ALIGNED = PROJECT / "data/library/aligned"
MOTIF, MOTIF_OFF = "GTSGSP", 2
FIT_GATE = 2.0


def motif_chain(st):
    """(residue list, index of the catalytic Ser) for the chain holding NS3."""
    for chain in st[0]:
        res = list(chain)
        seq = gemmi.one_letter_code([r.name for r in res])
        if MOTIF in seq:
            i = seq.index(MOTIF) + MOTIF_OFF
            if res[i].name == "SER":
                return res, i
    return None, None


def read(p: pathlib.Path, lig_names=("LIG",)):
    st = gemmi.read_structure(str(p))
    st.remove_waters()
    st.remove_hydrogens()
    lig = [[a.pos.x, a.pos.y, a.pos.z]
           for ch in st[0] for r in ch if r.name in lig_names for a in r]
    res, ser = motif_chain(st)
    return (np.asarray(lig) if lig else None), res, ser


def ca_by_offset(res, ser, lo=-120, hi=60):
    out = {}
    for off in range(lo, hi):
        i = ser + off
        if not 0 <= i < len(res):
            continue
        a = next((x for x in res[i] if x.name == "CA"), None)
        if a is not None:
            out[off] = (res[i].name, np.array([a.pos.x, a.pos.y, a.pos.z]))
    return out


def kabsch(P, Q):
    pc, qc = P.mean(0), Q.mean(0)
    U, _, Vt = np.linalg.svd((P - pc).T @ (Q - qc))
    R = Vt.T @ np.diag([1, 1, np.sign(np.linalg.det(Vt.T @ U.T))]) @ U.T
    fit = (R @ (P - pc).T).T + qc
    return R, pc, qc, float(np.sqrt(((fit - Q) ** 2).sum(1).mean()))


def main() -> int:
    refs = sorted(ALIGNED.glob("*.pdb"))
    if not refs:
        print(f"ABORT: no aligned references in {ALIGNED}", file=sys.stderr)
        return 1

    # frame anchor: the first reference that has both a ligand and the motif
    anchor = None
    for p in refs:
        lig, res, ser = read(p)
        if lig is not None and res is not None:
            anchor = (p, ca_by_offset(res, ser))
            break
    if anchor is None:
        print("ABORT: no usable frame anchor", file=sys.stderr)
        return 1
    print(f"frame anchor: {anchor[0].name}   {len(anchor[1])} CA offsets")

    # reference ligand centroids, mapped into the anchor frame the same way
    ref_c, ref_fits, skipped = [], [], 0
    for p in refs:
        lig, res, ser = read(p)
        if lig is None or res is None:
            skipped += 1
            continue
        mine = ca_by_offset(res, ser)
        offs = [o for o in sorted(set(mine) & set(anchor[1]))
                if mine[o][0] == anchor[1][o][0]]
        if len(offs) < 50:
            skipped += 1
            continue
        R, pc, qc, fit = kabsch(np.array([mine[o][1] for o in offs]),
                                np.array([anchor[1][o][1] for o in offs]))
        if fit > FIT_GATE:
            skipped += 1
            continue
        ref_fits.append(fit)
        ref_c.append((((R @ (lig - pc).T).T) + qc).mean(0))
    ref_c = np.asarray(ref_c)
    print(f"references mapped: {len(ref_c)}/{len(refs)}  (skipped {skipped})")
    print(f"  reference fit RMSD: median {statistics.median(ref_fits):.2f}  "
          f"max {max(ref_fits):.2f} A")

    # the submitted poses, into the same frame
    sel = {r["name"]: r for r in
           csv.DictReader(open(D / "selected_poses.csv", encoding="utf-8"))}
    sub_c, sub_fit, bad = {}, {}, []
    for p in sorted(SUB.glob("*.pdb")):
        lig, res, ser = read(p)
        if lig is None or res is None:
            bad.append((p.stem, "no ligand or no motif"))
            continue
        mine = ca_by_offset(res, ser)
        offs = [o for o in sorted(set(mine) & set(anchor[1]))
                if mine[o][0] == anchor[1][o][0]]
        if len(offs) < 50:
            bad.append((p.stem, f"only {len(offs)} CA pairs"))
            continue
        R, pc, qc, fit = kabsch(np.array([mine[o][1] for o in offs]),
                                np.array([anchor[1][o][1] for o in offs]))
        if fit > FIT_GATE:
            bad.append((p.stem, f"fit RMSD {fit:.2f} A"))
            continue
        sub_c[p.stem] = (((R @ (lig - pc).T).T) + qc).mean(0)
        sub_fit[p.stem] = fit
    print(f"submitted poses mapped: {len(sub_c)}/400"
          + (f"   UNMAPPED {len(bad)}: {bad[:4]}" if bad else ""))
    print(f"  submission fit RMSD: median "
          f"{statistics.median(sub_fit.values()):.2f}  "
          f"max {max(sub_fit.values()):.2f} A")

    # --- how far is each submitted centroid from the reference cloud? ---
    names = sorted(sub_c)
    dmin = np.array([np.linalg.norm(ref_c - sub_c[n], axis=1).min()
                     for n in names])
    # the reference cloud's own internal scale: leave-one-out nearest neighbour
    rnn = np.array([min(np.linalg.norm(ref_c[j] - ref_c[i])
                        for j in range(len(ref_c)) if j != i)
                    for i in range(len(ref_c))])
    rmed = np.linalg.norm(ref_c - np.median(ref_c, axis=0), axis=1)

    print()
    print("=== reference cloud's own scale (193 real holo ligands) ===")
    print(f"  nearest-neighbour distance : median {np.median(rnn):.2f}  "
          f"p95 {np.percentile(rnn, 95):.2f}  max {rnn.max():.2f} A")
    print(f"  distance to cloud median   : median {np.median(rmed):.2f}  "
          f"p95 {np.percentile(rmed, 95):.2f}  max {rmed.max():.2f} A")
    print()
    print("=== submitted centroid -> nearest REAL ligand centroid ===")
    print(f"  median {np.median(dmin):.2f}   p95 "
          f"{np.percentile(dmin, 95):.2f}   max {dmin.max():.2f} A")
    for t in (1.5, 2.0, 3.0, 5.0, 8.0):
        n = int((dmin <= t).sum())
        print(f"    within {t:4.1f} A of a real ligand centroid: {n:>3}/"
              f"{len(dmin)} ({100*n/len(dmin):5.1f} %)")
    print()
    sm = np.linalg.norm(np.array([sub_c[n] for n in names])
                        - np.median(ref_c, axis=0), axis=1)
    print("=== submitted centroid -> the reference cloud's MEDIAN point ===")
    print(f"  median {np.median(sm):.2f}   p95 {np.percentile(sm, 95):.2f}"
          f"   max {sm.max():.2f} A")
    print(f"  (the references themselves: median {np.median(rmed):.2f}, "
          f"p95 {np.percentile(rmed, 95):.2f})")

    # --- the trivial ablation: does this test have ANY resolution? ---
    # With 192 reference centroids packed into one cleft, "within 1.5 A of the
    # nearest of 192" could be satisfied by almost any in-cleft point. Displace
    # every submitted centroid by a random vector of fixed length and re-ask.
    # A test that a 3 A-displaced pose still passes is measuring nothing.
    rng = np.random.default_rng(0)
    sc = np.array([sub_c[n] for n in names])
    print()
    print("=== ABLATION: the same test on randomly DISPLACED centroids ===")
    print(f"  {'displacement':>13} {'median d_nearest':>18} {'within 1.5 A':>14}")
    for r in (0.0, 1.0, 2.0, 3.0, 5.0, 8.0):
        frs, mds = [], []
        for _ in range(20 if r else 1):
            v = rng.normal(size=sc.shape)
            v /= np.linalg.norm(v, axis=1, keepdims=True)
            dd = np.array([np.linalg.norm(ref_c - x, axis=1).min()
                           for x in sc + r * v])
            frs.append(float((dd <= 1.5).mean()))
            mds.append(float(np.median(dd)))
        print(f"  {r:>10.1f} A {statistics.fmean(mds):>15.2f} A "
              f"{100*statistics.fmean(frs):>12.1f} %")
    print("  ^ the displacement at which this falls apart is the test's"
          " resolution")

    with open(D / "submission_vs_references.csv", "w", newline="",
              encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["name", "fit_rmsd", "d_nearest_ref_centroid",
                    "d_ref_cloud_median", "source"])
        for i, n in enumerate(names):
            w.writerow([n, f"{sub_fit[n]:.2f}", f"{dmin[i]:.2f}",
                        f"{sm[i]:.2f}", sel.get(n, {}).get("source", "")])
    print(f"\nwrote {D / 'submission_vs_references.csv'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
