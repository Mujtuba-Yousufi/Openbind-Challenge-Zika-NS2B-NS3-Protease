"""Arm A: does CROSS-ENGINE consensus beat a random family pick?

⭐⭐ **Why this is not a repeat of the closed medoid family.** Every medoid null
in this project (Finding 126, PREREG_second_engine P1,
[[oracle-ceiling-bounds-selection]]) was measured WITHIN one engine's diffusion
pool, and those pools are 81.5 % (of3-ob) to 92.2 % (Protenix) single-cluster --
there was nothing for a consensus rule to vote on. CLAUDE.md records the
cross-seed/cross-ENGINE case as explicitly still open for that reason. Three
engines trained differently fail differently, so their disagreement is real
information in a way that one engine's resampling is not.

THREE INDEPENDENT FAMILIES OF FINAL POSES, ALL ALREADY ON DISK (zero GPU):
  boltz2    openbind_bc1_submission.zip      (Boltz-2)
  of3       submission_of3                   (OpenFold3 / OpenBind-0)
  px        submission_px                    (Protenix, seed 42)
and the pose we actually ship, submission_186, which is a MOSAIC of these plus
repairs -- so it is the incumbent, never a fourth independent vote.

WHAT IS MEASURED, AND AGAINST WHAT

`d_core` from `crystal_core_check.py`: the shared-MCS core of a pose against an
aligned EXPERIMENTAL crystal ligand. ⭐ Non-circular here, because engine
agreement and crystal agreement are independent quantities -- we have never
selected on either. ⛔ Still a proxy, not BiSyRMSD: it scores the shared core
against a DIFFERENT molecule's crystal pose. Read it as "agrees with
experiment", never as "would score".

⭐⭐ **The three numbers that decide this, per
[[oracle-ceiling-bounds-selection]]: a selector is worth ORACLE minus RANDOM,
and it is worth nothing unless it beats RANDOM.** So every run prints:

  random    mean d_core over the three families      (pick blind)
  consensus the family with min summed RMSD to the other two (the medoid vote)
  oracle    min d_core over the three families       (pick with the answer)
  shipped   what submission_186 actually contains    (the incumbent to beat)

⛔ A consensus win over `random` is still not a reason to ship: it must also
beat `shipped`, and it must survive the gate it runs behind
(`pb22 + d_cat`), which is where physics rescoring died.

Frames: one crystal join per compound off the SHIPPED pose; every engine pose is
brought into that frame by superposing its receptor on the shipped receptor
(same construct, identity-verified, fit reported and gated). Pairwise ligand
RMSD uses `CalcRMS`, which is symmetry-aware and does NOT re-align -- never an
index-wise compare ([[mcs-single-mapping-misplaces-poses]]).

Usage:
  .venv/Scripts/python.exe scripts/cross_engine_consensus.py --boltz <dir>
"""
from __future__ import annotations

import argparse
import csv
import io
import itertools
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
FAMS = ("boltz2", "of3", "px")
SAME_FIT_GATE = 1.5
FRAC_MIN = 0.6
SPLIT = 2.0          # A; two ligand poses this far apart are different answers
HIT = 2.0            # A; d_core "agrees with experiment" threshold


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--boltz", required=True,
                    help="directory of extracted Boltz-2 final poses")
    ap.add_argument("--out", default="data/cofold_prod/cross_engine_consensus.csv")
    ap.add_argument("--limit", type=int, default=0)
    a = ap.parse_args()

    src = {"boltz2": pathlib.Path(a.boltz), "of3": CP / "submission_of3",
           "px": CP / "submission_px"}
    for k, d in src.items():
        if not d.is_dir():
            print("STOP: %s family missing at %s" % (k, d))
            return 1

    smiles = {r["Molecule_Name"]: r["SMILES"] for r in csv.DictReader(
        io.open(PROJECT / "data/test_blinded.csv", encoding="utf-8"))}
    cov = {r["Molecule_Name"]: r for r in csv.DictReader(
        io.open(PROJECT / "data/template_coverage.csv", encoding="utf-8"))}
    tmpl = CC.load_templates()

    names = sorted(cov)
    if a.limit:
        names = names[:a.limit]

    rows = []
    for n_i, name in enumerate(names, 1):
        c = cov[name]
        entry = c["template_entries"].split(";")[0].strip()
        tm = tmpl.get("%s_%s" % (entry, c["best_template_lig"]))
        tpdb = CC.ALIGNED / ("%s.pdb" % entry)
        ours = CP / "submission_186" / ("%s.pdb" % name)
        row = {"name": name, "status": ""}
        if tm is None or not tpdb.is_file() or not ours.is_file():
            row["status"] = "missing_input"
            rows.append(row)
            continue
        join = CC.join_frames(ours, tpdb)
        if join is None:
            row["status"] = "fit_failed"
            rows.append(row)
            continue
        R, t, _fit, _np, _m, _id = join
        q = Chem.RemoveAllHs(Chem.MolFromSmiles(smiles[name]))
        pose, _ = split_lig(ours, q)
        if pose is None:
            row["status"] = "pose_unreadable"
            rows.append(row)
            continue

        tmoved = Chem.Mol(tm)
        cf = tmoved.GetConformer()
        P = apply_rt(cf.GetPositions(), R, t)
        for i in range(tmoved.GetNumAtoms()):
            cf.SetAtomPosition(i, [float(v) for v in P[i]])
        patt, n_mcs = MP.mcs_pattern(pose, tmoved)
        if patt is None or n_mcs < 6:
            row["status"] = "no_mcs"
            rows.append(row)
            continue
        cands, _meta = MP.correspondences(pose, tmoved, patt)
        B = tmoved.GetConformer().GetPositions()
        elem_ref = [at.GetAtomicNum() for at in pose.GetAtoms()]

        def core_d(lig):
            if [at.GetAtomicNum() for at in lig.GetAtoms()] != elem_ref:
                return None
            A = lig.GetConformer().GetPositions()
            return min(float(np.sqrt(((A[[x for x, _ in pr]]
                                      - B[[y for _, y in pr]]) ** 2)
                                     .sum(axis=1).mean())) for pr in cands)

        row.update({"status": "ok", "frac": round(n_mcs / pose.GetNumAtoms(), 3),
                    "d_shipped": None if core_d(pose) is None
                    else round(core_d(pose), 3)})

        _st, dst_chains, _lg = read_complex(ours)
        ligs, ds = {}, {}
        for fam in FAMS:
            p = src[fam] / ("%s.pdb" % name)
            if not p.is_file():
                continue
            rt = same_frame_rt(p, dst_chains)
            if rt is None:
                continue
            Rp, tp, fr, _n = rt
            row["fit_" + fam] = round(fr, 3)
            if fr > SAME_FIT_GATE:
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
                continue
            ligs[fam] = lig
            ds[fam] = d
            row["d_" + fam] = round(d, 3)
        row["n_fam"] = len(ligs)
        if len(ligs) == 3:
            pw = {}
            for x, y in itertools.combinations(FAMS, 2):
                r = rdMolAlign.CalcRMS(ligs[x], ligs[y])   # symmetry-aware
                pw[(x, y)] = r
                row["rms_%s_%s" % (x, y)] = round(r, 3)
            summed = {f: sum(v for k, v in pw.items() if f in k) for f in FAMS}
            win = min(summed, key=summed.get)
            row["consensus_pick"] = win
            row["d_consensus"] = round(ds[win], 3)
            row["d_random"] = round(statistics.mean(ds.values()), 3)
            row["d_oracle"] = round(min(ds.values()), 3)
            row["oracle_pick"] = min(ds, key=ds.get)
            row["max_pairwise"] = round(max(pw.values()), 3)
            row["split"] = int(max(pw.values()) > SPLIT)
        rows.append(row)
        if n_i % 50 == 0:
            print("  %d/%d" % (n_i, len(names)))

    keys = ["name", "status", "frac", "n_fam", "d_shipped", "d_boltz2", "d_of3",
            "d_px", "fit_boltz2", "fit_of3", "fit_px", "rms_boltz2_of3",
            "rms_boltz2_px", "rms_of3_px", "max_pairwise", "split",
            "consensus_pick", "d_consensus", "d_random", "d_oracle",
            "oracle_pick"]
    with io.open(PROJECT / a.out, "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=keys, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)

    ok = [r for r in rows if r.get("n_fam") == 3 and r.get("frac", 0) >= FRAC_MIN
          and r.get("d_shipped") is not None]
    print()
    print("compounds with all 3 engine families usable, frac >= %.1f: %d of %d"
          % (FRAC_MIN, len(ok), len(rows)))
    if len(ok) < 30:
        print("STOP: too few to read")
        return 1

    nsplit = sum(r["split"] for r in ok)
    print("engines give materially DIFFERENT answers (max pairwise > %.1f A): "
          "%d (%.1f %%)" % (SPLIT, nsplit, 100 * nsplit / len(ok)))
    print("  median max-pairwise %.3f A" % statistics.median(
        [r["max_pairwise"] for r in ok]))
    print()
    print("MEAN d_core (lower is better) -- the full decomposition")
    for lab in ("d_random", "d_consensus", "d_oracle", "d_shipped"):
        print("  %-12s %.3f A" % (lab[2:], statistics.mean(
            [r[lab] for r in ok])))
    print()
    print("WITHIN %.1f A OF THE CRYSTAL CORE  (n = %d)" % (HIT, len(ok)))
    hits = {}
    for lab in ("d_random", "d_consensus", "d_oracle", "d_shipped"):
        k = sum(1 for r in ok if r[lab] < HIT)
        hits[lab] = k
        print("  %-12s %3d  (%.1f %%)" % (lab[2:], k, 100 * k / len(ok)))
    # ⭐⭐ The production rule is NOT "pick a family at random" -- it is
    # effectively "always ship the strongest engine". A consensus vote has to
    # beat THAT, so the constant-family rules are the real comparators and
    # `d_random` is only the floor. Omitting them would credit the selector for
    # beating a baseline nobody runs ([[direction-test-passed-by-trivial-ablation]]).
    print()
    print("CONSTANT-FAMILY RULES (ship one engine always) -- the real comparator")
    const = {}
    for f in FAMS:
        k = sum(1 for r in ok if r["d_" + f] < HIT)
        const[f] = k
        print("  always %-7s %3d  (%.1f %%)" % (f, k, 100 * k / len(ok)))
    bestf = max(const, key=const.get)
    print("  -> best single engine is %s at %d; consensus %+d against it"
          % (bestf, const[bestf], hits["d_consensus"] - const[bestf]))
    print()
    print("  consensus - random  %+d  (this is what the SELECTOR is worth)"
          % (hits["d_consensus"] - hits["d_random"]))
    print("  oracle    - random  %+d  (the CEILING on every selector)"
          % (hits["d_oracle"] - hits["d_random"]))
    print("  consensus - shipped %+d  (what SWAPPING to it would do)"
          % (hits["d_consensus"] - hits["d_shipped"]))
    cap = hits["d_oracle"] - hits["d_random"]
    got = hits["d_consensus"] - hits["d_random"]
    if cap > 0:
        print("  -> consensus captures %.0f %% of the available headroom"
              % (100.0 * got / cap))
    print()
    print("picks (consensus / oracle):")
    for f in FAMS:
        print("  %-7s %3d / %3d" % (f,
              sum(1 for r in ok if r["consensus_pick"] == f),
              sum(1 for r in ok if r["oracle_pick"] == f)))
    print()
    sp = [r for r in ok if r["split"]]
    if len(sp) >= 10:
        print("ON THE %d SPLIT COMPOUNDS ONLY (where a vote can act):" % len(sp))
        for lab in ("d_random", "d_consensus", "d_oracle", "d_shipped"):
            k = sum(1 for r in sp if r[lab] < HIT)
            print("  %-12s %3d  (%.1f %%)" % (lab[2:], k, 100 * k / len(sp)))
    print("-> %s" % (PROJECT / a.out))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
