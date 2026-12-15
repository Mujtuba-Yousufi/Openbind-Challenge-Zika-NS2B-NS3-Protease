"""Primary read for PREREG_gamma0_displacement.md: does `gamma0=0` MOVE poses?

⭐⭐ Measures a **continuous displacement**, not a hit rate. The hit-rate test is
unreadable on this knob (8 of 300 discordant, detection needs a perfect sweep —
[[mcnemar-churn-resolves-worse]]), so every compound here is informative where
97.3 % of them carried no information before.

⛔ **KILL RULE, fixed in the prereg before this ran:** median systematic
displacement **< 0.5 Å ⇒ the arm is dead.** The compounds that could gain need a
median 1.99 Å improvement; a knob that cannot move a pose 0.5 Å cannot deliver
that. Secondaries are read ONLY if the kill rule is passed.

HOW THE DISPLACEMENT IS DEFINED, AND WHY NOT THROUGH THE CRYSTAL FRAME

`ctrl` and `test` are the same construct at the same seed, but each diffusion
trajectory moves the PROTEIN too. Comparing raw ligand coordinates would
conflate global receptor drift with ligand movement. So for each
(compound, sample index) the test receptor is superposed onto the ctrl receptor
— identity-verified, same numbering, fit reported and gated — and only then is
the ligand RMSD taken, symmetry-aware via `CalcRMS`, which does NOT re-align
([[mcs-single-mapping-misplaces-poses]]).

⭐ Samples are paired BY INDEX. At a fixed seed the per-sample initial noise is
the same in both arms, so sample k against sample k is the matched comparison;
pooling them would hide the systematic shift inside the within-arm spread.

Secondary 2 is the mechanism check: `gamma0 = 0` is predicted to **collapse**
the within-arm spread toward 0. If it does not, the knob did not do what the
config says and the run is suspect rather than the hypothesis.

Usage:
  .venv/Scripts/python.exe scripts/gamma0_displacement.py \
      --ctrl <dir> --test <dir>
"""
from __future__ import annotations

import argparse
import csv
import io
import itertools
import json
import pathlib
import statistics
import sys

import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import rdMolAlign

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import crystal_core_check as CC  # noqa: E402
import mcs_pairing as MP  # noqa: E402
from build_template_library import apply_rt, read_complex  # noqa: E402
from pool_oracle_probe import same_frame_rt  # noqa: E402
from stereo_rebuild import split_lig  # noqa: E402

RDLogger.DisableLog("rdApp.*")
PROJECT = pathlib.Path(__file__).resolve().parent.parent
CP = PROJECT / "data/cofold_prod"
KILL = 0.5          # A; prereg kill rule on the median systematic displacement
SAME_FIT_GATE = 1.5
HIT = 2.0


def moved_lig(path: pathlib.Path, dst_chains, q):
    """Ligand from `path`, receptor-superposed into dst's frame."""
    rt = same_frame_rt(path, dst_chains)
    if rt is None:
        return None, None
    R, t, fit, _n = rt
    if fit > SAME_FIT_GATE:
        return None, fit
    lig, _ = split_lig(path, q)
    if lig is None:
        return None, fit
    c = lig.GetConformer()
    P = apply_rt(c.GetPositions(), R, t)
    for i in range(lig.GetNumAtoms()):
        c.SetAtomPosition(i, [float(v) for v in P[i]])
    return lig, fit


def spread(ligs):
    """Median pairwise symmetry-aware RMSD within one arm's samples."""
    if len(ligs) < 2:
        return None
    v = [rdMolAlign.CalcRMS(a, b) for a, b in itertools.combinations(ligs, 2)]
    return statistics.median(v)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--ctrl", required=True)
    ap.add_argument("--test", required=True)
    ap.add_argument("--samples", type=int, default=5)
    ap.add_argument("--out", default="data/cofold_prod/gamma0_displacement.csv")
    a = ap.parse_args()
    ctrl_d, test_d = pathlib.Path(a.ctrl), pathlib.Path(a.test)
    for d in (ctrl_d, test_d):
        if not d.is_dir():
            print("STOP: missing %s" % d)
            return 1

    tgt = {t["name"]: t for t in json.load(
        io.open(CP / "gamma0_targets.json", encoding="utf-8"))}
    smiles = {r["Molecule_Name"]: r["SMILES"] for r in csv.DictReader(
        io.open(PROJECT / "data/test_blinded.csv", encoding="utf-8"))}
    cov = {r["Molecule_Name"]: r for r in csv.DictReader(
        io.open(PROJECT / "data/template_coverage.csv", encoding="utf-8"))}
    tmpl = CC.load_templates()

    rows = []
    for name in sorted(tgt):
        row = {"name": name, "stratum": tgt[name]["stratum"],
               "d_seed42_prior": tgt[name]["d42"], "status": ""}
        q = Chem.RemoveAllHs(Chem.MolFromSmiles(smiles[name]))
        anchor = CP / "submission_186" / ("%s.pdb" % name)
        if not anchor.is_file():
            row["status"] = "no_anchor"
            rows.append(row)
            continue
        # frame for the ctrl<->test comparison is CTRL's own sample 0 receptor
        c0 = ctrl_d / name / ("%s_sample_0_model.pdb" % name)
        if not c0.is_file():
            row["status"] = "ctrl_missing"
            rows.append(row)
            continue
        _s, ctrl_chains, _l = read_complex(c0)

        disp, cl, tl, fits = [], [], [], []
        for k in range(a.samples):
            cp = ctrl_d / name / ("%s_sample_%d_model.pdb" % (name, k))
            tp = test_d / name / ("%s_sample_%d_model.pdb" % (name, k))
            if not (cp.is_file() and tp.is_file()):
                continue
            lc, fc = moved_lig(cp, ctrl_chains, q)
            lt, ft = moved_lig(tp, ctrl_chains, q)
            if lc is None or lt is None:
                continue
            fits += [x for x in (fc, ft) if x is not None]
            cl.append(lc)
            tl.append(lt)
            disp.append(rdMolAlign.CalcRMS(lt, lc))   # paired by sample index
        row["n_pairs"] = len(disp)
        if not disp:
            row["status"] = "no_pairs"
            rows.append(row)
            continue
        row.update(status="ok",
                   disp_median=round(statistics.median(disp), 3),
                   disp_max=round(max(disp), 3),
                   fit_max=round(max(fits), 3) if fits else None,
                   spread_ctrl=None if spread(cl) is None else round(spread(cl), 3),
                   spread_test=None if spread(tl) is None else round(spread(tl), 3))

        # secondary 1: d_core either side (computed now, READ only if kill passes)
        c = cov.get(name)
        if c:
            entry = c["template_entries"].split(";")[0].strip()
            tm = tmpl.get("%s_%s" % (entry, c["best_template_lig"]))
            tp_ = CC.ALIGNED / ("%s.pdb" % entry)
            if tm is not None and tp_.is_file():
                join = CC.join_frames(anchor, tp_)
                if join is not None:
                    R, t, _f, _n, _m, _i = join
                    ref, _ = split_lig(anchor, q)
                    if ref is not None:
                        tmv = Chem.Mol(tm)
                        cf = tmv.GetConformer()
                        P = apply_rt(cf.GetPositions(), R, t)
                        for i in range(tmv.GetNumAtoms()):
                            cf.SetAtomPosition(i, [float(v) for v in P[i]])
                        patt, nm = MP.mcs_pattern(ref, tmv)
                        if patt is not None and nm >= 6:
                            cands, _mt = MP.correspondences(ref, tmv, patt)
                            B = tmv.GetConformer().GetPositions()
                            er = [x.GetAtomicNum() for x in ref.GetAtoms()]
                            _sa, anch_ch, _la = read_complex(anchor)

                            def dcore(lig_in_ctrl_frame, src):
                                lg, _f2 = moved_lig(src, anch_ch, q)
                                if lg is None:
                                    return None
                                if [x.GetAtomicNum() for x in lg.GetAtoms()] != er:
                                    return None
                                A = lg.GetConformer().GetPositions()
                                return min(float(np.sqrt(
                                    ((A[[x for x, _ in pr]]
                                      - B[[y for _, y in pr]]) ** 2)
                                    .sum(axis=1).mean())) for pr in cands)

                            dc = dcore(None, ctrl_d / name / ("%s_sample_0_model.pdb" % name))
                            dt = dcore(None, test_d / name / ("%s_sample_0_model.pdb" % name))
                            row["dcore_ctrl"] = None if dc is None else round(dc, 3)
                            row["dcore_test"] = None if dt is None else round(dt, 3)
                            if dc is not None and dt is not None:
                                row["dcore_delta"] = round(dt - dc, 3)
        rows.append(row)

    keys = ["name", "stratum", "status", "n_pairs", "d_seed42_prior",
            "disp_median", "disp_max", "spread_ctrl", "spread_test",
            "dcore_ctrl", "dcore_test", "dcore_delta", "fit_max"]
    with io.open(PROJECT / a.out, "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=keys, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)

    ok = [r for r in rows if r["status"] == "ok"]
    print("compounds measured: %d of %d" % (len(ok), len(rows)))
    bad = [r for r in rows if r["status"] != "ok"]
    if bad:
        import collections
        print("  not measured: %s" % dict(
            collections.Counter(r["status"] for r in bad)))
    if len(ok) < 30:
        print("STOP: too few compounds to read the prereg")
        return 1
    med = statistics.median([r["disp_median"] for r in ok])
    print()
    print("=== PRIMARY: systematic ligand displacement, gamma0 0.8 -> 0.0 ===")
    d = sorted(r["disp_median"] for r in ok)
    print("  median %.3f A | p25 %.3f | p75 %.3f | p90 %.3f | max %.3f"
          % (med, d[len(d) // 4], d[3 * len(d) // 4],
             d[int(.9 * len(d))], d[-1]))
    print("  receptor fit worst case: %.3f A (gate %.1f)"
          % (max(r["fit_max"] for r in ok if r["fit_max"] is not None),
             SAME_FIT_GATE))
    print()
    print("=== MECHANISM CHECK: within-arm spread (test should COLLAPSE) ===")
    sc = [r["spread_ctrl"] for r in ok if r.get("spread_ctrl") is not None]
    stt = [r["spread_test"] for r in ok if r.get("spread_test") is not None]
    if sc and stt:
        print("  ctrl (gamma0 0.8) median %.3f A" % statistics.median(sc))
        print("  test (gamma0 0.0) median %.3f A" % statistics.median(stt))
        print("  collapsed to %.0f %% of control"
              % (100 * statistics.median(stt) / max(statistics.median(sc), 1e-9)))
    print()
    print("=== PREREG KILL RULE: median displacement < %.1f A ===" % KILL)
    if med < KILL:
        print("  ⛔ FIRED at %.3f A. The knob cannot move a pose far enough to"
              % med)
        print("     matter: stratum A needs a median 1.99 A improvement.")
        print("     ARM DEAD. No further GPU, no submission. Secondaries are")
        print("     NOT read, per the pre-registration.")
    else:
        print("  PASSED at %.3f A -- secondaries below are now readable." % med)
        A = [r for r in ok if r["stratum"] == "A_miss_both"
             and r.get("dcore_delta") is not None]
        if A:
            imp = sum(1 for r in A if r["dcore_delta"] < 0)
            print()
            print("  secondary 1, stratum A (n=%d): d_core improved on %d, "
                  "worsened on %d" % (len(A), imp, len(A) - imp))
            print("    median delta %+.3f A"
                  % statistics.median([r["dcore_delta"] for r in A]))
            gained = sum(1 for r in A if r["dcore_ctrl"] >= HIT
                         and r["dcore_test"] < HIT)
            print("    crossed BELOW %.1f A (a gain): %d" % (HIT, gained))
        B = [r for r in ok if r["stratum"] == "B_fragile_hit"
             and r.get("dcore_delta") is not None]
        if B:
            lost = sum(1 for r in B if r["dcore_ctrl"] < HIT
                       and r["dcore_test"] >= HIT)
            print("  secondary 3, stratum B (n=%d): lost %d" % (len(B), lost))
    print("-> %s" % (PROJECT / a.out))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
