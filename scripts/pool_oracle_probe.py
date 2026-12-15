"""Arm B: is there a BETTER pose sitting unused in the pool we already have?

The question that bounds every selection idea in this project. We generate ~20
poses per compound and ship 1, and every selector tried so far is null
([[oracle-ceiling-bounds-selection]], [[openbind-confidence-barely-beats-random]]).
Before building another selector, measure whether the pool even contains
something better than what we shipped.

⭐⭐ **The instrument is non-circular, which is the whole point.** `d_core` from
`crystal_core_check.py` scores a pose's shared core against an aligned
EXPERIMENTAL crystal ligand. We have never selected on `d_core`, so asking "does
a pool member sit closer to the crystal core than the shipped pose?" is not a
least-squares fit to our own choice. ⛔ It is still NOT the challenge metric:
BiSyRMSD superposes the site and scores the whole ligand against the true answer,
while this scores the shared core against a DIFFERENT molecule's crystal pose.
Read it as "the pool contains a pose that agrees better with experiment", never
as "the pool contains a scoring pose".

HOW THE FRAMES ARE HANDLED, AND WHY IT IS DONE THIS WAY

A naive implementation joins every pool pose to the crystal frame directly: 4800
cross-frame fits, each needing identity-verified residue pairing. Instead:

  1. ONE crystal join per compound, shipped receptor -> aligned template, via
     `crystal_core_check.join_frames` (identity-verified, gated at 2.5 A).
  2. Move the template ligand into the SHIPPED pose's frame, once.
  3. For each pool pose, superpose its receptor onto the SHIPPED receptor. This
     is the same construct with the same numbering, so it is cheap and nearly
     exact -- and any pose whose receptor fit is poor is reported, not silently
     trusted.
  4. Measure the pool ligand's core against the moved template, in that frame,
     with no further superposition.

⭐ The MCS correspondences are computed ONCE per compound and reused across its
pool poses, because the molecule is the same. ⛔ Guarded by an assertion that the
element sequence matches, since reusing index pairs across differently-ordered
atom records would silently measure a relabelling
([[mcs-single-mapping-misplaces-poses]], [[float32-hides-atom-addressing]]).

⛔ This measures an ORACLE, which is an upper bound and not an achievable score.
Admissibility (`pb22`) of the winning pool poses is deliberately NOT computed
here -- it is only worth paying for if headroom exists at all. That is the
cheap-gate-first ordering this project keeps relearning.

Usage:
  .venv/Scripts/python.exe scripts/pool_oracle_probe.py --limit 60
  .venv/Scripts/python.exe scripts/pool_oracle_probe.py
"""
from __future__ import annotations

import argparse
import csv
import io
import pathlib
import statistics
import sys
import zipfile

import numpy as np
from rdkit import Chem, RDLogger

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import crystal_core_check as CC  # noqa: E402
import mcs_pairing as MP  # noqa: E402
from build_template_library import (  # noqa: E402
    apply_rt, iterative_superpose, pair_residues, read_complex,
)
from stereo_rebuild import split_lig  # noqa: E402

RDLogger.DisableLog("rdApp.*")
PROJECT = pathlib.Path(__file__).resolve().parent.parent
CP = PROJECT / "data/cofold_prod"
SHIPPED = CP / "submission_186"
PX_POOL = pathlib.Path("<WINHOME>/px_prod/pdb400")
OF3 = CP / "submission_of3"
BOLTZ_ZIP = CP / "openbind_bc1_submission.zip"
SAME_FIT_GATE = 1.5       # A; two poses of the SAME construct must fit better
FRAC_MIN = 0.6


def same_frame_rt(src: pathlib.Path, dst_res):
    """Superpose src's receptor onto dst's. Same construct, so pairing is
    trivial -- but still identity-verified, and the fit is returned to be gated."""
    _st, chains, _lig = read_complex(src)
    P, Q, npair = [], [], 0
    for cb, resb in chains.items():
        best = None
        for ca, resa in dst_res.items():
            ri, mi, _m, ident, _nm = pair_residues(resa, resb)
            if len(ri) < 20:
                continue
            if best is None or (ident, len(ri)) > (best[2], len(best[0])):
                best = (ri, mi, ident, ca)
        if best is None:
            continue
        ri, mi, _ident, ca = best
        resa = dst_res[ca]
        for i, j in zip(ri, mi):
            Q.append(resa[i][3])
            P.append(resb[j][3])
        npair += len(ri)
    if npair < CC.MIN_PAIRS:
        return None
    R, t, _a, core_r, _k = iterative_superpose(np.array(P, dtype=float),
                                              np.array(Q, dtype=float))
    return R, t, core_r, npair


def pool_paths(name: str):
    """(label, path) for every pose we could have shipped for this compound."""
    out = []
    d = PX_POOL / name
    if d.is_dir():
        for k in range(10):
            p = d / ("%s_sample_%d_model.pdb" % (name, k))
            if p.is_file():
                out.append(("px_s%d" % k, p))
    p = OF3 / (name + ".pdb")
    if p.is_file():
        out.append(("of3", p))
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--out", default="data/cofold_prod/pool_oracle.csv")
    a = ap.parse_args()

    smiles = {r["Molecule_Name"]: r["SMILES"] for r in csv.DictReader(
        io.open(PROJECT / "data/test_blinded.csv", encoding="utf-8"))}
    cov = {r["Molecule_Name"]: r for r in csv.DictReader(
        io.open(PROJECT / "data/template_coverage.csv", encoding="utf-8"))}
    tmpl = CC.load_templates()
    bz = zipfile.ZipFile(BOLTZ_ZIP) if BOLTZ_ZIP.is_file() else None
    bz_names = set(bz.namelist()) if bz else set()

    names = sorted(cov)
    if a.limit:
        names = names[:a.limit]

    rows = []
    for n_i, name in enumerate(names, 1):
        c = cov[name]
        entry = c["template_entries"].split(";")[0].strip()
        key = "%s_%s" % (entry, c["best_template_lig"])
        tm = tmpl.get(key)
        tpdb = CC.ALIGNED / ("%s.pdb" % entry)
        ours = SHIPPED / ("%s.pdb" % name)
        row = {"name": name, "template": key, "status": ""}
        if tm is None or not tpdb.is_file() or not ours.is_file():
            row["status"] = "missing_input"
            rows.append(row)
            continue

        join = CC.join_frames(ours, tpdb)
        if join is None:
            row["status"] = "fit_failed"
            rows.append(row)
            continue
        R, t, fit, _np, _m, _id = join

        q = Chem.RemoveAllHs(Chem.MolFromSmiles(smiles[name]))
        pose, _ = split_lig(ours, q)
        if pose is None:
            row["status"] = "pose_unreadable"
            rows.append(row)
            continue

        tmoved = Chem.Mol(tm)
        conf = tmoved.GetConformer()
        P = apply_rt(conf.GetPositions(), R, t)
        for i in range(tmoved.GetNumAtoms()):
            conf.SetAtomPosition(i, [float(v) for v in P[i]])

        patt, n_mcs = MP.mcs_pattern(pose, tmoved)
        if patt is None or n_mcs < 6:
            row["status"] = "no_mcs"
            rows.append(row)
            continue
        cands, _meta = MP.correspondences(pose, tmoved, patt)
        frac = n_mcs / pose.GetNumAtoms()
        B = tmoved.GetConformer().GetPositions()
        elem_ref = [at.GetAtomicNum() for at in pose.GetAtoms()]

        def core_d(lig) -> float | None:
            if [at.GetAtomicNum() for at in lig.GetAtoms()] != elem_ref:
                return None          # atom ordering differs -> indices unusable
            A = lig.GetConformer().GetPositions()
            best = None
            for pairs in cands:
                qi = [x for x, _y in pairs]
                ti = [y for _x, y in pairs]
                d = A[qi] - B[ti]
                r = float(np.sqrt((d * d).sum(axis=1).mean()))
                if best is None or r < best:
                    best = r
            return best

        d_ship = core_d(pose)
        row.update({"status": "ok", "frac": round(frac, 3),
                    "fit_rmsd": round(fit, 3),
                    "d_shipped": None if d_ship is None else round(d_ship, 3)})

        _st, dst_chains, _lg = read_complex(ours)
        best_lab, best_d, n_ok, mism = None, None, 0, 0
        for lab, p in pool_paths(name):
            rt = same_frame_rt(p, dst_chains)
            if rt is None:
                continue
            Rp, tp, fr, _npp = rt
            if fr > SAME_FIT_GATE:
                mism += 1
                continue
            lig, _ = split_lig(p, q)
            if lig is None:
                continue
            lc = lig.GetConformer()
            Pp = apply_rt(lc.GetPositions(), Rp, tp)
            for i in range(lig.GetNumAtoms()):
                lc.SetAtomPosition(i, [float(v) for v in Pp[i]])
            d = core_d(lig)
            if d is None:
                mism += 1
                continue
            n_ok += 1
            row["d_" + lab] = round(d, 3)
            if best_d is None or d < best_d:
                best_d, best_lab = d, lab
        row.update({"n_pool": n_ok, "n_unusable": mism,
                    "d_pool_best": None if best_d is None else round(best_d, 3),
                    "pool_best_label": best_lab})
        if d_ship is not None and best_d is not None:
            row["gain"] = round(d_ship - best_d, 3)
        rows.append(row)
        if n_i % 20 == 0:
            print("  %d/%d" % (n_i, len(names)))

    keys = ["name", "template", "status", "frac", "fit_rmsd", "d_shipped",
            "d_pool_best", "pool_best_label", "gain", "n_pool", "n_unusable"]
    keys += ["d_px_s%d" % k for k in range(10)] + ["d_of3"]
    with io.open(PROJECT / a.out, "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=keys, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)

    ok = [r for r in rows if r["status"] == "ok" and r.get("gain") is not None
          and r["frac"] >= FRAC_MIN]
    print()
    print("compounds measured at frac >= %.1f: %d of %d"
          % (FRAC_MIN, len(ok), len(rows)))
    if not ok:
        print("nothing measurable")
        return 1
    print("pool poses usable per compound: median %d  (unusable median %d)"
          % (statistics.median([r["n_pool"] for r in ok]),
             statistics.median([r["n_unusable"] for r in ok])))
    g = sorted(r["gain"] for r in ok)
    print()
    print("ORACLE HEADROOM (shipped d_core minus best pool d_core)")
    print("  median gain %+.3f A   p75 %+.3f   p90 %+.3f   max %+.3f"
          % (statistics.median(g), g[int(.75 * len(g))],
             g[int(.90 * len(g))], g[-1]))
    for cut in (0.5, 1.0, 2.0, 3.0):
        k = sum(1 for x in g if x >= cut)
        print("  a pool pose beats the shipped one by >= %.1f A: %3d (%.1f %%)"
              % (cut, k, 100 * k / len(ok)))
    print()
    cross = sum(1 for r in ok if r.get("pool_best_label") == "of3")
    print("  best pool pose came from of3-ob rather than Protenix: %d (%.1f %%)"
          % (cross, 100 * cross / len(ok)))
    print()
    under2_ship = sum(1 for r in ok if r["d_shipped"] < 2.0)
    under2_pool = sum(1 for r in ok if r["d_pool_best"] < 2.0)
    print("  shipped within 2 A of the crystal core : %d (%.1f %%)"
          % (under2_ship, 100 * under2_ship / len(ok)))
    print("  ORACLE within 2 A                      : %d (%.1f %%)"
          % (under2_pool, 100 * under2_pool / len(ok)))
    print("  -> headroom in the 'agrees with experiment' proxy: %+.1f pp"
          % (100 * (under2_pool - under2_ship) / len(ok)))
    print("-> %s" % (PROJECT / a.out))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
