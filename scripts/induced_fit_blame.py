"""Which half of the transplant is to blame for each clash: the CRYSTAL-placed
core, or the EMBEDDED periphery?

⭐⭐⭐ WHY. `induced_fit_premise.py` showed that for `095` and `096` our ASN143
already sits within 0.16-0.22 A of the donor crystal's own rotamer -- the
sidechain was never wrong -- yet the transplanted ligand still overlaps it. A
receptor fix cannot help there. `crystal_transplant.py` pins the MCS core onto
the donor ligand and then EMBEDS the remaining atoms, so a clash on an embedded
atom is a ligand-conformer defect, fixable by torsion search with the core
pinned, touching the receptor not at all.

⭐ THE DISCRIMINATOR NEEDS NO MCS RECOMPUTATION. Core atoms were fitted onto
donor-ligand atoms, so each sits ~0 A from a donor heavy atom. Embedded
peripheral atoms are not constrained that way. So: distance from each clashing
ligand atom to the nearest donor-ligand heavy atom, with the donor joined to our
frame by the identity-verified CA pairing.

  d_donor < 0.5 A  -> CRYSTAL-PLACED (core). The crystal itself puts the atom
                      here, so the overlap is a receptor/pocket disagreement.
  d_donor > 1.0 A  -> EMBEDDED (periphery). Our conformer put it here; a
                      core-pinned torsion search can move it.

⛔ Measures only. Ships nothing.

Usage:
  .venv/Scripts/python.exe scripts/induced_fit_blame.py
"""
from __future__ import annotations

import csv
import io
import pathlib
import sys

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from crystal_core_check import join_frames, load_templates  # noqa: E402
from induced_fit_premise import atoms_by_res, clash_pairs, flatten  # noqa: E402
from induced_fit_probe import BACKBONE  # noqa: E402

PROJECT = pathlib.Path(__file__).resolve().parent.parent
CP = PROJECT / "data/cofold_prod"
POSES = CP / "crystal_work/pdb"
ALIGNED = PROJECT / "data/library/aligned"
FAILED = ["blind_challenge_091", "blind_challenge_095", "blind_challenge_096",
          "blind_challenge_146", "blind_challenge_322", "blind_challenge_350",
          "blind_challenge_352"]
CORE_D = 0.5
EMB_D = 1.0


def main() -> int:
    tmpl_of = {r["name"]: r["template"] for r in csv.DictReader(
        io.open(CP / "crystal_transplant.csv", encoding="utf-8"))}
    tmpls = load_templates()

    print("Blame rule: distance from the clashing LIGAND atom to the nearest")
    print("donor-crystal heavy atom. < %.1f A = crystal-placed core; > %.1f A ="
          % (CORE_D, EMB_D))
    print("embedded periphery.\n")

    tally = {"core": 0, "embedded": 0, "middle": 0}
    rows = []
    for name in FAILED:
        ours = POSES / ("%s.pdb" % name)
        ent = tmpl_of.get(name, "")
        tp = ALIGNED / ("%s.pdb" % ent.split("_")[0])
        tm = tmpls.get(ent)
        if not ours.is_file() or not tp.is_file() or tm is None:
            print("%-22s missing input (tmpl mol %s)" % (name, tm is not None))
            continue
        jf = join_frames(ours, tp)
        if jf is None:
            print("%-22s cannot join" % name)
            continue
        R, t, fit, _np_, _m, _id = jf
        D = tm.GetConformer().GetPositions() @ R.T + t   # donor lig, our frame

        our_res, lig = atoms_by_res(ours)
        pairs = clash_pairs(flatten(our_res), lig)
        ligpos = {a[0]: a[1] for a in lig}

        print("=" * 72)
        print("%s   donor %s   (join fit %.3f A)" % (name, ent, fit))
        print("=" * 72)
        seen = {}
        for plabel, pname, lname, d, thr in pairs:
            if lname in seen:
                seen[lname][0].append((plabel, pname, d, thr))
                continue
            dd = float(np.min(np.linalg.norm(D - ligpos[lname], axis=1)))
            seen[lname] = ([(plabel, pname, d, thr)], dd)
        for lname, (plist, dd) in sorted(seen.items(), key=lambda kv: -kv[1][1]):
            cls = ("CRYSTAL-PLACED core" if dd < CORE_D else
                   "EMBEDDED periphery" if dd > EMB_D else "ambiguous")
            tally["core" if dd < CORE_D else
                  "embedded" if dd > EMB_D else "middle"] += 1
            bb = any(p[1] in BACKBONE for p in plist)
            print("  LIG %-5s d_donor %5.2f A  -> %-20s  vs %s%s"
                  % (lname, dd, cls,
                     ", ".join("%s %s" % (p[1], p[0]) for p in plist),
                     "   [backbone]" if bb else ""))
            rows.append((name, lname, dd, cls, bb))
        print()

    print("=" * 72)
    print("VERDICT")
    print("=" * 72)
    print("clashing ligand atoms: crystal-placed %d | embedded %d | ambiguous %d"
          % (tally["core"], tally["embedded"], tally["middle"]))
    emb = [r for r in rows if r[3].startswith("EMBEDDED")]
    emb_nobb = [r for r in emb if not r[4]]
    print()
    if emb:
        cps = sorted({r[0] for r in emb_nobb})
        print("⭐ %d clashing atoms are EMBEDDED periphery, on %d compounds "
              "with no\n   backbone involvement: %s"
              % (len(emb_nobb), len(cps), ", ".join(c[-3:] for c in cps)))
        print("   Those are fixable WITHOUT touching the receptor: pin the")
        print("   crystal-derived core and re-search the peripheral torsions")
        print("   against the protein. No lDDT-LP risk, no rotamer guessing.")
    core = [r for r in rows if r[3].endswith("core")]
    if core:
        cps = sorted({r[0] for r in core})
        print()
        print("⚠️ %d clashing atoms are CRYSTAL-PLACED, on %d compounds: %s"
              % (len(core), len(cps), ", ".join(c[-3:] for c in cps)))
        print("   There the crystal and our fold genuinely disagree: only a")
        print("   receptor change (or abandoning the compound) can help.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
