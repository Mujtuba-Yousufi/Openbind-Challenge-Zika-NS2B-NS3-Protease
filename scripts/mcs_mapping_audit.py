"""Regression test for the MCS-pairing fix, and the record of what it cost.

THE DEFECT (Finding 176). `transplant.py::mcs_map` used to do:

    mq = q.GetSubstructMatch(patt)      # ONE mapping on the query
    mt = t.GetSubstructMatch(patt)      # ONE mapping on the template
    return r.numAtoms, list(zip(mq, mt))

Two independent single matches zipped, so a symmetric MCS could be paired as a
rotation or reflection of the right correspondence. a competing team report the same
failure on this target: "using only the first mapping returned by the matcher
displaced poses by 4-5 A; enumerating mappings reduced the MCS RMSD to 0.17 A".

⭐ This script now does two jobs at once, and the second is the reason it
exists:

  1. it still measures the OLD defect, so the numbers that were quoted from it
     stay reproducible (`firstzip` columns);
  2. it CHECKS THE SHIPPED FIX with a second instrument. `scripts/mcs_pairing.py`
     scores pairings with a numpy Kabsch over a fixed-head enumeration; this
     script re-scores them with `rdMolAlign.AlignMol` over the FULL product
     enumeration, under the same scoring rule and the same probe conformers.
     Two things therefore get checked rather than argued:

       same_mapping == 1   the shipped pairing IS the optimum under an
                           independent RMSD implementation
       corr_full == corr_fixed
                           fixing one query match loses no correspondence --
                           the completeness argument in `mcs_pairing`'s
                           docstring, tested per compound instead of trusted

⛔ The test is `same_mapping == 1` for every compound AND no completeness
mismatch. `d_pose_used` must be ~0; `d_pose_firstzip` is the displacement the
old code injected and is expected to stay large.

Usage:
  .venv/Scripts/python.exe scripts/mcs_mapping_audit.py
  .venv/Scripts/python.exe scripts/mcs_mapping_audit.py --min-mcs 20 --cov 0.75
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
from rdkit.Chem import rdMolAlign

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import mcs_pairing as MP  # noqa: E402

RDLogger.DisableLog("rdApp.*")
PROJECT = pathlib.Path(__file__).resolve().parent.parent


def load_templates():
    out = {}
    sup = Chem.SDMolSupplier(
        str(PROJECT / "data/library/ligands/template_ligands.sdf"),
        removeHs=True, sanitize=True)
    for m in sup:
        if m is None:
            continue
        out[m.GetProp("_Name")] = m
        key = "%s_%s" % (m.GetProp("entry"), m.GetProp("lig_code"))
        out[key] = m
    return out


def placed(q_conf: Chem.Mol, tmol: Chem.Mol, pairs):
    """A copy of the query rigidly aligned onto the template by `pairs`."""
    cand = Chem.Mol(q_conf)
    rms = rdMolAlign.AlignMol(cand, tmol, atomMap=list(pairs))
    return float(rms), cand


def audit_one(qsmi, tmol):
    q0 = Chem.MolFromSmiles(qsmi)
    if q0 is None:
        return None
    q0 = Chem.RemoveAllHs(q0)
    patt, n_mcs = MP.mcs_pattern(q0, tmol)
    if patt is None:
        return None

    # ONE set of probe conformers, shared by both instruments, so the only
    # things that can differ are the RMSD implementation and the enumeration.
    confs = MP.probe_conformers(q0)
    if not confs:
        return None

    fixed, meta = MP.correspondences(q0, tmol, patt)
    full, _ = MP.correspondences(q0, tmol, patt, full=True)
    if not fixed or not full:
        return None

    # --- the shipped choice ------------------------------------------------
    det = MP.mcs_map_detail(q0, tmol, probe=confs)
    if not det["pairs"] or not det["scored"]:
        return None
    used = tuple(sorted((a, b) for a, b in det["pairs"]))

    # --- the independent choice: AlignMol, full product, same rule ---------
    qp = Chem.Mol(q0)
    qp.RemoveAllConformers()
    conf = Chem.Conformer(q0.GetNumAtoms())
    for i, xyz in enumerate(confs[0]):
        conf.SetAtomPosition(i, [float(v) for v in xyz])
    qp.AddConformer(conf, assignId=True)

    probes = []
    for P in confs:
        m = Chem.Mol(qp)
        c = m.GetConformer()
        for i, xyz in enumerate(P):
            c.SetAtomPosition(i, [float(v) for v in xyz])
        probes.append(m)

    scored = []
    for pairs in full:
        vals = []
        for m in probes:
            try:
                r, _ = placed(m, tmol, pairs)
            except Exception:  # noqa: BLE001
                vals = []
                break
            vals.append(r)
        if vals:
            scored.append((float(statistics.median(vals)), pairs))
    if not scored:
        return None
    scored.sort(key=lambda x: (x[0], x[1]))
    best_rms, best = scored[0]

    # --- what the OLD code shipped ----------------------------------------
    mq0 = q0.GetSubstructMatch(patt)
    mt0 = tmol.GetSubstructMatch(patt)
    firstzip = tuple(sorted(zip(mq0, mt0))) if mq0 and mt0 else None
    rms_fz = next((s for s, p in scored if p == firstzip), float("nan"))

    # --- displacements, symmetry-aware and WITHOUT re-superposing ----------
    # CalcRMS finds the best atom correspondence but does not superpose, so a
    # mere relabelling of symmetry-equivalent atoms reads 0 rather than several
    # A. Comparing coordinates index-by-index instead measures the relabelling,
    # and that error alone once reported a median 1.05 A where the truth was
    # 0.22 A.
    def disp(p_a, p_b):
        if p_a is None or p_b is None:
            return float("nan")
        try:
            _r, ma = placed(probes[0], tmol, p_a)
            _r, mb = placed(probes[0], tmol, p_b)
            return float(rdMolAlign.CalcRMS(ma, mb))
        except Exception:  # noqa: BLE001
            return float("nan")

    rms_used = next((s for s, p in scored if p == used), float("nan"))
    return {
        "n_mcs": n_mcs,
        "corr_fixed": len(fixed),
        "corr_full": len(full),
        "complete": int(set(fixed) == set(full)),
        "capped": int(meta["capped"]),
        "n_tied": det["n_tied"],
        "rms_used": round(rms_used, 3),
        "rms_best": round(best_rms, 3),
        "rms_firstzip": round(rms_fz, 3),
        "d_pose_used": round(disp(used, best), 3),
        "d_pose_firstzip": round(disp(firstzip, best), 3),
        "same_mapping": int(used == best),
        "firstzip_was_best": int(firstzip == best),
    }


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--min-mcs", type=int, default=0)
    ap.add_argument("--cov", type=float, default=0.0)
    ap.add_argument("--out", default="data/cofold_prod/mcs_mapping_audit.csv")
    ap.add_argument("--limit", type=int, default=0)
    a = ap.parse_args()

    smiles = {r["Molecule_Name"]: r["SMILES"] for r in csv.DictReader(
        io.open(PROJECT / "data/test_blinded.csv", encoding="utf-8"))}
    cov = list(csv.DictReader(
        io.open(PROJECT / "data/template_coverage.csv", encoding="utf-8")))
    tmpl = load_templates()

    rows, skipped = [], 0
    for r in cov:
        if int(r["mcs_atoms"]) < a.min_mcs or float(r["mcs_frac"]) < a.cov:
            continue
        key = "%s_%s" % (r["template_entries"].split(";")[0].strip(),
                         r["best_template_lig"])
        t = tmpl.get(key)
        if t is None:
            skipped += 1
            continue
        got = audit_one(smiles[r["Molecule_Name"]], t)
        if got is None:
            skipped += 1
            continue
        got.update(name=r["Molecule_Name"], template=key)
        rows.append(got)
        if a.limit and len(rows) >= a.limit:
            break

    if not rows:
        print("no rows audited (skipped %d)" % skipped)
        return 1

    with io.open(PROJECT / a.out, "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=[
            "name", "template", "n_mcs", "corr_fixed", "corr_full",
            "complete", "capped", "n_tied", "rms_used", "rms_best",
            "rms_firstzip", "d_pose_used", "d_pose_firstzip",
            "same_mapping", "firstzip_was_best"])
        w.writeheader()
        w.writerows(rows)

    amb = [r for r in rows if r["corr_full"] > 1]
    fz_wrong = [r for r in rows if not r["firstzip_was_best"]]
    bad = [r for r in rows if not r["same_mapping"]]
    incomplete = [r for r in rows if not r["complete"]]
    print("audited %d compounds (skipped %d)" % (len(rows), skipped))
    print("  MCS admits >1 correspondence: %d of %d (%.1f %%)"
          % (len(amb), len(rows), 100 * len(amb) / len(rows)))
    print()
    print("THE OLD DEFECT, still measured here:")
    print("  firstzip pairing != best:     %d of %d (%.1f %%)"
          % (len(fz_wrong), len(rows), 100 * len(fz_wrong) / len(rows)))
    if fz_wrong:
        dp = sorted(r["d_pose_firstzip"] for r in fz_wrong
                    if r["d_pose_firstzip"] == r["d_pose_firstzip"])
        ex = sorted(r["rms_firstzip"] - r["rms_best"] for r in fz_wrong
                    if r["rms_firstzip"] == r["rms_firstzip"])
        if dp:
            print("  its pose displacement: median %.2f  p90 %.2f  max %.2f A"
                  % (statistics.median(dp), dp[int(0.9 * (len(dp) - 1))],
                     dp[-1]))
            print("     >= 1.5 A: %d    >= 3.0 A: %d"
                  % (sum(1 for x in dp if x >= 1.5),
                     sum(1 for x in dp if x >= 3.0)))
        if ex:
            print("  excess MCS RMSD paid: median %.2f  max %.2f A"
                  % (statistics.median(ex), ex[-1]))
    print()
    print("THE FIX, checked against an independent instrument:")
    print("  shipped pairing != optimum:   %d of %d   <- MUST be 0"
          % (len(bad), len(rows)))
    print("  completeness mismatches:      %d of %d   <- MUST be 0"
          % (len(incomplete), len(rows)))
    print("  compounds hitting the match cap: %d"
          % sum(1 for r in rows if r["capped"]))
    tie = [r["n_tied"] for r in rows]
    print("  tie-set size: median %d  max %d   (%d compounds > 1)"
          % (statistics.median(tie), max(tie),
             sum(1 for x in tie if x > 1)))
    du = [r["d_pose_used"] for r in rows
          if r["d_pose_used"] == r["d_pose_used"]]
    if du:
        print("  residual d_pose_used: max %.3f A" % max(du))
    print("-> %s" % a.out)
    return 0 if (not bad and not incomplete) else 1


if __name__ == "__main__":
    raise SystemExit(main())
