"""Are the crystal-transplant clash failures SIDECHAIN clashes (relaxable) or
BACKBONE clashes (not)?

⭐⭐ WHY THIS QUESTION DECIDES AN ARM. §8ag built 14 crystal-corroborated
binding-mode replacements and **7 of 7 failures were on one PoseBusters check,
`minimum_distance_to_protein`** -- because our receptor co-folded around the
pose being replaced. That is a RECEPTOR defect, and the receptor is the one
stage of this pipeline that has never been varied: we submit a *complex*, and
have been treating half of it as immutable.

If the overlaps are against sidechain atoms, a restrained induced-fit
relaxation (ligand fixed, sidechains free, backbone restrained) can clear them
and the compounds become admissible. If they are against backbone, the pose is
genuinely incompatible with our fold and the arm stays dead.

⛔ This probe only CLASSIFIES. It changes nothing and ships nothing.

The criterion mirrors PoseBusters' own: a pair is a clash when
    d < clash_cutoff * (vdw_i + vdw_j),  clash_cutoff = 0.75
Bondi radii, same as `posebusters`. We report, per compound, every clashing
pair, the protein atom's role, and the **relief distance** -- how far the
protein atom must move to clear the criterion. A sub-angstrom relief on a distal
sidechain atom is an easy rotamer adjustment; a backbone relief is not.

Usage:
  .venv/Scripts/python.exe scripts/induced_fit_probe.py
"""
from __future__ import annotations

import collections
import io
import pathlib

import numpy as np

PROJECT = pathlib.Path(__file__).resolve().parent.parent
POSES = PROJECT / "data/cofold_prod/crystal_work/pdb"
# the 7 that failed pb22, from crystal_work/gate.csv
FAILED = ["blind_challenge_091", "blind_challenge_095", "blind_challenge_096",
          "blind_challenge_146", "blind_challenge_322", "blind_challenge_350",
          "blind_challenge_352"]
# the 7 that passed -- the control: a clean build should show no clashes at all
PASSED = ["blind_challenge_039", "blind_challenge_248", "blind_challenge_336",
          "blind_challenge_345", "blind_challenge_349", "blind_challenge_353",
          "blind_challenge_360"]

VDW = {"C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80, "F": 1.47,
       "CL": 1.75, "BR": 1.85, "I": 1.98, "P": 1.80, "H": 1.20}
CUT = 0.75
BACKBONE = {"N", "CA", "C", "O", "OXT"}
# atoms at or before CB cannot be moved by a rotamer change
NEAR_BB = BACKBONE | {"CB"}


def parse(path: pathlib.Path):
    prot, lig = [], []
    for ln in io.open(path, encoding="utf-8"):
        rec = ln[:6].strip()
        if rec not in ("ATOM", "HETATM"):
            continue
        name = ln[12:16].strip()
        resn = ln[17:20].strip()
        ch = ln[21]
        resi = ln[22:26].strip()
        xyz = (float(ln[30:38]), float(ln[38:46]), float(ln[46:54]))
        el = (ln[76:78].strip() or name[0]).upper()
        rec_t = (name, resn, ch, resi, xyz, el)
        if resn == "LIG":
            lig.append(rec_t)
        else:
            prot.append(rec_t)
    return prot, lig


def clashes(path: pathlib.Path):
    prot, lig = parse(path)
    if not lig or not prot:
        return None
    P = np.array([r[4] for r in prot])
    L = np.array([r[4] for r in lig])
    rp = np.array([VDW.get(r[5], 1.70) for r in prot])
    rl = np.array([VDW.get(r[5], 1.70) for r in lig])
    D = np.linalg.norm(P[:, None, :] - L[None, :, :], axis=2)
    thr = CUT * (rp[:, None] + rl[None, :])
    ii, jj = np.where(D < thr)
    out = []
    for i, j in zip(ii, jj):
        out.append({
            "p_name": prot[i][0], "p_res": "%s%s/%s" % (
                prot[i][1], prot[i][3], prot[i][2]),
            "l_name": lig[j][0],
            "d": float(D[i, j]), "thr": float(thr[i, j]),
            "relief": float(thr[i, j] - D[i, j]),
            "role": "BACKBONE" if prot[i][0] in BACKBONE else "sidechain",
            "movable": prot[i][0] not in NEAR_BB,
        })
    return out, len(lig), len(prot)


def report(names, label):
    print("=" * 72)
    print("%s  (n = %d)" % (label, len(names)))
    print("=" * 72)
    tot = collections.Counter()
    per = {}
    for nm in names:
        p = POSES / ("%s.pdb" % nm)
        if not p.is_file():
            print("%-22s MISSING" % nm)
            continue
        res = clashes(p)
        if res is None:
            print("%-22s unparsable" % nm)
            continue
        cl, nl, npr = res
        bb = [c for c in cl if c["role"] == "BACKBONE"]
        sc = [c for c in cl if c["role"] == "sidechain"]
        mov = [c for c in cl if c["movable"]]
        per[nm] = (len(cl), len(bb), len(sc), len(mov))
        tot["pairs"] += len(cl)
        tot["bb"] += len(bb)
        tot["sc"] += len(sc)
        tot["movable"] += len(mov)
        if bb:
            tot["cpd_with_bb"] += 1
        if cl and not bb:
            tot["cpd_sc_only"] += 1
        if not cl:
            tot["cpd_clean"] += 1
        worst = max((c["relief"] for c in cl), default=0.0)
        print("%-22s lig %2d atoms | pairs %2d (backbone %d, sidechain %d, "
              "rotamer-movable %d) | worst relief %.2f A"
              % (nm, nl, len(cl), len(bb), len(sc), len(mov), worst))
        for c in sorted(cl, key=lambda c: -c["relief"]):
            print("      %-10s %-12s vs LIG %-5s  d %.2f / thr %.2f  "
                  "relief %.2f  %s%s"
                  % (c["p_name"], c["p_res"], c["l_name"], c["d"], c["thr"],
                     c["relief"], c["role"],
                     "" if c["movable"] else "  [AT/BEFORE CB - not movable]"))
    print()
    print("TOTALS %s: pairs %d | backbone %d | sidechain %d | movable %d"
          % (label, tot["pairs"], tot["bb"], tot["sc"], tot["movable"]))
    print("  compounds with ANY backbone clash : %d" % tot["cpd_with_bb"])
    print("  compounds sidechain-only          : %d" % tot["cpd_sc_only"])
    print("  compounds with no clash at all    : %d" % tot["cpd_clean"])
    print()
    return per, tot


def main() -> int:
    print("Clash criterion: d < %.2f x (vdw_i + vdw_j), Bondi radii "
          "(PoseBusters' own rule)\n" % CUT)
    _pf, tf = report(FAILED, "FAILED pb22 -- the candidates")
    _pp, tp = report(PASSED, "PASSED pb22 -- CONTROL (expect ~0 pairs)")

    print("=" * 72)
    print("VERDICT")
    print("=" * 72)
    if tp["pairs"] > 0:
        print("⚠️  the control is not clean (%d pairs). The criterion here is "
              "stricter than\n    the backend's, so treat the pair counts as "
              "relative, not absolute." % tp["pairs"])
    else:
        print("✅ control clean: 0 clashing pairs across 7 admissible poses, so "
              "this\n   criterion reproduces the pb22 split and the pair counts "
              "below are real.")
    print()
    if tf["cpd_with_bb"] == 0:
        print("✅ ARM IS LIVE: every failing overlap is against a SIDECHAIN, and")
        print("   %d of %d pairs are on atoms distal to CB -- reachable by a"
              % (tf["movable"], tf["pairs"]))
        print("   rotamer change. A restrained induced-fit relaxation (ligand")
        print("   fixed, sidechains free, backbone restrained) is the right")
        print("   instrument and cannot move the ligand pose at all.")
    else:
        print("⛔ %d of %d candidates have BACKBONE overlaps. Those poses are"
              % (tf["cpd_with_bb"], len(FAILED)))
        print("   incompatible with our fold and sidechain relaxation cannot")
        print("   save them. Route only the sidechain-only compounds (%d)."
              % tf["cpd_sc_only"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
