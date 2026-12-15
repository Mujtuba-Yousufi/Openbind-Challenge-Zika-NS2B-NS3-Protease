"""How far is each shipped pose's MCS core from its aligned crystal template's?

⭐⭐ This is the instrument `check_disc_mcs.py` was supposed to be. That script
does not exist anywhere in the project (PLAN.md Finding 177), so a block of
specific, actionable per-compound distances quoted in CLAUDE.md Idea 3 has been
unreproducible. Everything here is saved before any number is quoted from it.

It answers one question per compound, using only public crystal structures and
our own shipped pose:

    does our pose put the shared core where an EXPERIMENTAL structure puts it?

That is **external** evidence, which is exactly what the series-consensus arm
lacks: [[series-consensus-is-an-outlier-detector]] showed that arm's acceptance
signal is self-consistency, so it cannot tell "my pose is a series outlier"
apart from "my pose is wrong". A crystal can.

HOW THE FRAMES ARE JOINED, AND THE TRAP THAT LIVES THERE

`data/library/aligned/*.pdb` and `data/library/ligands/template_ligands.sdf`
are already in ONE frame, built by `build_template_library.py`. Our shipped
complexes are each in their own co-folding frame. So one cross-frame fit is
needed per compound, and it is done with that script's own hardened helpers
rather than a fresh implementation:

  * `pair_residues` pairs CAs by residue NUMBER and then VERIFIES the pairing
    against residue IDENTITY, falling back to a real sequence alignment when
    the numbering disagrees. ⛔ This is not optional. A uniform offset shares
    residue numbers while meaning different residues by them -- 7HP3's chain B
    is numbered +6 -- and no shared-numbering check can detect that. It once
    cost a 14.7 A fit ([[residue-number-pairing-blind-to-offset]]).
  * `iterative_superpose` trims outliers, and the fit is gated on the RMSD it
    produces, because a pairing that merely looks plausible is not a pairing
    that is right.

A compound whose fit does not pass the gate is reported as `fit_failed` and
contributes no distance. Silence is not a small number.

WHAT IT REPORTS, AND WHAT IT DOES NOT

  d_core      core RMSD, our pose vs the crystal ligand, over the MCS atoms,
              IN the joined frame and with NO further superposition --
              symmetry-aware via the enumerated correspondences of
              `mcs_pairing`, minimum over them ([[mcs-single-mapping-misplaces-poses]])
  mcs_frac    fraction of OUR compound's heavy atoms the MCS covers
  fit_rmsd    the receptor fit that joined the frames; the gate

⛔ `d_core` is NOT the challenge metric. BiSyRMSD superposes the binding site
and scores the whole ligand; this scores the shared core only, against a
DIFFERENT molecule's crystal pose. A large `d_core` on a high `mcs_frac` is
evidence our pose disagrees with experiment; a small one is evidence it agrees.
Neither is a score.

⚠️ Gate on `mcs_frac`, not on `mcs_atoms`: a 12-atom core at `mcs_frac = 0.43`
is a weak positional judge even though 12 sounds like plenty.

Usage:
  .venv/Scripts/python.exe scripts/crystal_core_check.py
  .venv/Scripts/python.exe scripts/crystal_core_check.py --sub submission_series
"""
from __future__ import annotations

import argparse
import csv
import io
import pathlib
import statistics
import sys

import numpy as np
from rdkit import Chem, RDLogger

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import mcs_pairing as MP  # noqa: E402
from build_template_library import (  # noqa: E402
    apply_rt, iterative_superpose, pair_residues, read_complex,
)
from stereo_rebuild import split_lig  # noqa: E402

RDLogger.DisableLog("rdApp.*")
PROJECT = pathlib.Path(__file__).resolve().parent.parent
ALIGNED = PROJECT / "data/library/aligned"
FIT_GATE = 2.5            # A; receptor fit RMSD above this is not a frame join
MIN_PAIRS = 60            # CA pairs required before a fit is believed


def load_templates():
    out = {}
    sup = Chem.SDMolSupplier(
        str(PROJECT / "data/library/ligands/template_ligands.sdf"),
        removeHs=True, sanitize=True)
    for m in sup:
        if m is None:
            continue
        out["%s_%s" % (m.GetProp("entry"), m.GetProp("lig_code"))] = m
    return out


def join_frames(ours: pathlib.Path, tmpl_pdb: pathlib.Path):
    """(R, t, fit_rmsd, n_pairs, method, identity) taking the TEMPLATE frame
    onto ours. Returns None where the join cannot be trusted."""
    _st_a, chains_a, _lig_a = read_complex(ours)
    _st_b, chains_b, _lig_b = read_complex(tmpl_pdb)

    P, Q, meth, idents, npair = [], [], [], [], 0
    for cb, resb in chains_b.items():
        best = None
        for ca, resa in chains_a.items():
            ri, mi, m, ident, _nm = pair_residues(resa, resb)
            if len(ri) < 20:
                continue
            if best is None or (ident, len(ri)) > (best[3], len(best[0])):
                best = (ri, mi, ca, ident, m)
        if best is None:
            continue
        ri, mi, ca, ident, m = best
        resa = chains_a[ca]
        for i, j in zip(ri, mi):
            Q.append(resa[i][3])
            P.append(resb[j][3])
        npair += len(ri)
        meth.append("%s->%s:%s" % (cb, ca, m))
        idents.append(ident)
    if npair < MIN_PAIRS:
        return None
    P = np.array(P, dtype=float)
    Q = np.array(Q, dtype=float)
    R, t, _all_r, core_r, _kept = iterative_superpose(P, Q)
    if core_r > FIT_GATE:
        return None
    return R, t, core_r, npair, ";".join(meth), min(idents)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--sub", default="submission_186",
                    help="archive under data/cofold_prod to measure")
    ap.add_argument("--out", default="")
    # [STOP] Defaults to the ORIGINAL table so no existing reading changes
    # silently. data/template_coverage_protease.csv is the same file with the
    # helicase mis-matches re-matched (sec 8az, Finding 239).
    ap.add_argument("--coverage", default="data/template_coverage.csv",
                    help="coverage table to take the best template from")
    a = ap.parse_args()

    sub = PROJECT / "data/cofold_prod" / a.sub
    assert sub.is_dir(), "no such archive: %s" % sub
    out_path = PROJECT / (a.out or
                          "data/cofold_prod/crystal_core_%s.csv" % a.sub)

    smiles = {r["Molecule_Name"]: r["SMILES"] for r in csv.DictReader(
        io.open(PROJECT / "data/test_blinded.csv", encoding="utf-8"))}
    cov = {r["Molecule_Name"]: r for r in csv.DictReader(
        io.open(PROJECT / a.coverage, encoding="utf-8"))}
    print("coverage table : %s" % a.coverage)
    tmpl = load_templates()

    rows = []
    for n, (name, c) in enumerate(sorted(cov.items()), 1):
        entry = c["template_entries"].split(";")[0].strip()
        key = "%s_%s" % (entry, c["best_template_lig"])
        row = {"name": name, "template": key,
               "mcs_atoms": c["mcs_atoms"], "mcs_frac": c["mcs_frac"],
               "tanimoto": c["tanimoto"], "status": ""}
        tm = tmpl.get(key)
        tpdb = ALIGNED / ("%s.pdb" % entry)
        ours = sub / ("%s.pdb" % name)
        if tm is None or not tpdb.is_file() or not ours.is_file():
            row["status"] = "missing_input"
            rows.append(row)
            continue

        join = join_frames(ours, tpdb)
        if join is None:
            row["status"] = "fit_failed"
            rows.append(row)
            continue
        R, t, fit, npair, meth, ident = join
        row.update({"fit_rmsd": round(fit, 3), "n_pairs": npair,
                    "pair_method": meth, "pair_identity": round(ident, 3)})

        q = Chem.RemoveAllHs(Chem.MolFromSmiles(smiles[name]))
        pose, _ = split_lig(ours, q)
        if pose is None:
            row["status"] = "pose_unreadable"
            rows.append(row)
            continue

        # move the TEMPLATE ligand into our frame, then compare in place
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
        A = pose.GetConformer().GetPositions()
        B = tmoved.GetConformer().GetPositions()
        best = None
        for pairs in cands:
            qi = [x for x, _y in pairs]
            ti = [y for _x, y in pairs]
            d = A[qi] - B[ti]
            r = float(np.sqrt((d * d).sum(axis=1).mean()))
            if best is None or r < best:
                best = r
        row.update({"status": "ok", "n_mcs_measured": n_mcs,
                    "frac_measured": round(n_mcs / pose.GetNumAtoms(), 3),
                    "d_core": round(best, 3)})
        rows.append(row)
        if n % 50 == 0:
            print("  %d/%d" % (n, len(cov)))

    keys = ["name", "template", "status", "mcs_atoms", "mcs_frac", "tanimoto",
            "n_mcs_measured", "frac_measured", "d_core", "fit_rmsd",
            "n_pairs", "pair_identity", "pair_method"]
    with io.open(out_path, "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=keys, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)

    ok = [r for r in rows if r["status"] == "ok"]
    print()
    print("archive %s: %d compounds, %d measured" % (a.sub, len(rows), len(ok)))
    for st in sorted({r["status"] for r in rows} - {"ok"}):
        print("  %-16s %d" % (st, sum(1 for r in rows if r["status"] == st)))
    if ok:
        fr = sorted(r["fit_rmsd"] for r in ok)
        print("  receptor fit RMSD: median %.2f  max %.2f A (gate %.1f)"
              % (statistics.median(fr), fr[-1], FIT_GATE))
        for cut in (0.5, 0.7):
            S = [r for r in ok if r["frac_measured"] >= cut]
            if not S:
                continue
            d = sorted(r["d_core"] for r in S)
            print("  at frac >= %.1f  (n=%d): d_core median %.2f  "
                  "<2 A %d (%.1f %%)  >=3 A %d"
                  % (cut, len(S), statistics.median(d),
                     sum(1 for x in d if x < 2.0),
                     100 * sum(1 for x in d if x < 2.0) / len(d),
                     sum(1 for x in d if x >= 3.0)))
    print("-> %s" % out_path)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
