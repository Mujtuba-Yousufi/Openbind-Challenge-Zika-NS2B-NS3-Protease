"""Does the DONOR CRYSTAL's own rotamer accommodate the transplanted pose?

⭐⭐⭐ THE IDEA. §8ag transplanted a ligand core from a holo crystal onto our
cofolded receptor and 7 of 7 failures were `minimum_distance_to_protein` --
because our receptor folded around the pose being replaced. But the donor
crystal contains BOTH halves of the answer: the ligand pose we copied *and* the
pocket conformation that holds it. Copying only the ligand and keeping our
pocket is what creates the clash. So the question is not "can we relax our
sidechain into some rotamer that fits" (a guess) but "does the experimentally
observed rotamer fit" (external evidence).

⛔ THIS PROBE CHANGES NOTHING AND SHIPS NOTHING. It only measures, per
offending residue:
  1. is the residue IDENTICAL in our construct and the donor crystal (if not,
     no transfer is possible);
  2. how far our sidechain sits from the crystal's, once the crystal is joined
     to our frame by the identity-verified pairing;
  3. whether substituting the crystal sidechain CLEARS the clash, and whether
     it creates any NEW clash elsewhere in the ligand.

⚠️ Backbone overlaps are reported but are NOT candidates: a sidechain
substitution cannot move a backbone carbonyl.

Usage:
  .venv/Scripts/python.exe scripts/induced_fit_premise.py
"""
from __future__ import annotations

import csv
import io
import pathlib
import sys

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from build_template_library import pair_residues, read_complex  # noqa: E402
from crystal_core_check import join_frames  # noqa: E402
from induced_fit_probe import BACKBONE, CUT, NEAR_BB, VDW  # noqa: E402

PROJECT = pathlib.Path(__file__).resolve().parent.parent
CP = PROJECT / "data/cofold_prod"
POSES = CP / "crystal_work/pdb"
ALIGNED = PROJECT / "data/library/aligned"
FAILED = ["blind_challenge_091", "blind_challenge_095", "blind_challenge_096",
          "blind_challenge_146", "blind_challenge_322", "blind_challenge_350",
          "blind_challenge_352"]


def atoms_by_res(path: pathlib.Path):
    """{(chain, resnum): (resname, {atom_name: xyz})} plus the ligand atoms."""
    res: dict = {}
    lig = []
    for ln in io.open(path, encoding="utf-8"):
        if ln[:6].strip() not in ("ATOM", "HETATM"):
            continue
        name = ln[12:16].strip()
        resn = ln[17:20].strip()
        ch = ln[21]
        el = (ln[76:78].strip() or name[0]).upper()
        if el == "H":
            continue
        xyz = np.array([float(ln[30:38]), float(ln[38:46]), float(ln[46:54])])
        if resn == "LIG":
            lig.append((name, xyz, el))
            continue
        try:
            num = int(ln[22:26])
        except ValueError:
            continue
        k = (ch, num)
        if k not in res:
            res[k] = (resn, {})
        res[k][1][name] = (xyz, el)
    return res, lig


def number_map(ours: pathlib.Path, tmpl: pathlib.Path):
    """our (chain,resnum) -> template (chain,resnum), identity-verified."""
    _a, ca_a, _la = read_complex(ours)
    _b, ca_b, _lb = read_complex(tmpl)
    out = {}
    for cb, resb in ca_b.items():
        best = None
        for ca_, resa in ca_a.items():
            ri, mi, m, ident, _nm = pair_residues(resa, resb)
            if len(ri) < 20:
                continue
            if best is None or (ident, len(ri)) > (best[3], len(best[0])):
                best = (ri, mi, ca_, ident, m)
        if best is None:
            continue
        ri, mi, ca_, ident, _m = best
        resa = ca_a[ca_]
        for i, j in zip(ri, mi):
            # only keep pairs whose residue identity actually agrees
            if resa[i][2] == resb[j][2]:
                out[(ca_, resa[i][0])] = (cb, resb[j][0], resa[i][1])
    return out


def clash_pairs(prot_atoms, lig):
    """prot_atoms: list of (label, name, xyz, el). Returns clashing pairs."""
    if not prot_atoms or not lig:
        return []
    P = np.array([a[2] for a in prot_atoms])
    L = np.array([a[1] for a in lig])
    rp = np.array([VDW.get(a[3], 1.70) for a in prot_atoms])
    rl = np.array([VDW.get(a[2], 1.70) for a in lig])
    D = np.linalg.norm(P[:, None, :] - L[None, :, :], axis=2)
    thr = CUT * (rp[:, None] + rl[None, :])
    ii, jj = np.where(D < thr)
    return [(prot_atoms[i][0], prot_atoms[i][1], lig[j][0],
             float(D[i, j]), float(thr[i, j])) for i, j in zip(ii, jj)]


def flatten(res):
    out = []
    for (ch, num), (resn, ats) in res.items():
        for nm, (xyz, el) in ats.items():
            out.append(("%s%d/%s" % (resn, num, ch), nm, xyz, el))
    return out


def main() -> int:
    tmpl_of = {}
    for r in csv.DictReader(io.open(CP / "crystal_transplant.csv",
                                    encoding="utf-8")):
        tmpl_of[r["name"]] = r["template"]

    print("Clash rule: d < %.2f x (vdw_i+vdw_j).  Sidechain substitution is "
          "taken from the\nDONOR CRYSTAL, joined to our frame by the "
          "identity-verified CA pairing.\n" % CUT)

    summary = []
    for name in FAILED:
        ours = POSES / ("%s.pdb" % name)
        ent = tmpl_of.get(name, "")
        pdb_id = ent.split("_")[0]
        tp = ALIGNED / ("%s.pdb" % pdb_id)
        print("=" * 72)
        print("%s   donor %s" % (name, ent))
        print("=" * 72)
        if not ours.is_file() or not tp.is_file():
            print("  missing input (%s / %s)" % (ours.is_file(), tp.is_file()))
            continue
        jf = join_frames(ours, tp)
        if jf is None:
            print("  ⛔ crystal cannot be joined to our frame -- skip")
            continue
        R, t, fit, npair, _meth, ident = jf
        print("  join: fit %.3f A over %d CA pairs, identity %.3f"
              % (fit, npair, ident))

        our_res, lig = atoms_by_res(ours)
        tm_res, _tl = atoms_by_res(tp)
        nmap = number_map(ours, tp)

        base = flatten(our_res)
        before = clash_pairs(base, lig)
        offend = sorted({(c[0], c[1]) for c in before})
        bad_res = sorted({c[0] for c in before})
        print("  clashing pairs BEFORE: %d, on residues %s"
              % (len(before), ", ".join(bad_res)))

        # which of the offending residues are sidechain-only problems?
        sc_res, bb_res = [], []
        for rlabel in bad_res:
            names = [c[1] for c in before if c[0] == rlabel]
            if any(n in BACKBONE for n in names):
                bb_res.append(rlabel)
            else:
                sc_res.append(rlabel)
        if bb_res:
            print("  ⚠️ BACKBONE-involving residues (not substitutable): %s"
                  % ", ".join(bb_res))

        # build the substituted protein: crystal sidechain for each sc residue
        newres = {k: (v[0], dict(v[1])) for k, v in our_res.items()}
        done, failed_sub = [], []
        for (ch, num), (resn, ats) in our_res.items():
            lbl = "%s%d/%s" % (resn, num, ch)
            if lbl not in sc_res:
                continue
            tgt = nmap.get((ch, num))
            if tgt is None:
                failed_sub.append((lbl, "no identity-verified pair"))
                continue
            tch, tnum, tresn = tgt
            if tresn != resn:
                failed_sub.append((lbl, "donor has %s" % tresn))
                continue
            tdata = tm_res.get((tch, tnum))
            if tdata is None or tdata[0] != resn:
                failed_sub.append((lbl, "donor residue absent"))
                continue
            sub = {}
            moved = []
            for nm_, (xyz, el) in ats.items():
                if nm_ in NEAR_BB:
                    sub[nm_] = (xyz, el)          # keep backbone + CB frame
                    continue
                tx = tdata[1].get(nm_)
                if tx is None:
                    sub[nm_] = (xyz, el)
                    continue
                newxyz = tx[0] @ R.T + t
                sub[nm_] = (newxyz, el)
                moved.append(float(np.linalg.norm(newxyz - xyz)))
            newres[(ch, num)] = (resn, sub)
            done.append((lbl, max(moved) if moved else 0.0,
                         float(np.mean(moved)) if moved else 0.0))
        for lbl, mx, mean in done:
            print("  substituted %-12s crystal rotamer moves sidechain "
                  "max %.2f A (mean %.2f)" % (lbl, mx, mean))
        for lbl, why in failed_sub:
            print("  ⛔ cannot substitute %-12s (%s)" % (lbl, why))

        after = clash_pairs(flatten(newres), lig)
        print("  clashing pairs AFTER : %d" % len(after))
        for c in sorted(after, key=lambda c: c[4] - c[3], reverse=True)[:4]:
            tag = "BACKBONE" if c[1] in BACKBONE else "sidechain"
            print("      %-10s %-12s vs LIG %-5s d %.2f / thr %.2f  (%s)"
                  % (c[1], c[0], c[2], c[3], c[4], tag))
        verdict = ("CLEARED" if not after else
                   "backbone-only residual" if all(
                       c[1] in BACKBONE for c in after) else "still clashing")
        print("  -> %s" % verdict)
        summary.append((name, len(before), len(after), verdict))
        print()

    print("=" * 72)
    print("SUMMARY")
    print("=" * 72)
    print("%-22s %-9s %-9s %s" % ("compound", "before", "after", "verdict"))
    for nm, b, a, v in summary:
        print("%-22s %-9d %-9d %s" % (nm, b, a, v))
    cleared = [s for s in summary if s[3] == "CLEARED"]
    print()
    print("fully cleared by the crystal's own rotamers: %d of %d"
          % (len(cleared), len(summary)))
    if cleared:
        print("  " + ", ".join(s[0] for s in cleared))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
