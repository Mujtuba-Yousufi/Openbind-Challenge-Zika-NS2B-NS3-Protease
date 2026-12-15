"""Series-consensus reconstruction: fix a compound's MCS core onto a congeneric
partner's pose from inside the 400, and rebuild the rest.

Stage 2 of CLAUDE.md Idea 6. Both top link-carriers do this; the mechanism has
also worked twice here (the stereo rebuild, 9/10 scored; the anchored rebuild,
admissible where nothing else was).

⭐⭐ **THE ACCEPTANCE TEST MUST NOT BE MEASURED AGAINST THE DONOR.** The obvious
rule -- "keep it if series consistency improves" -- is circular if consistency
is computed against the partner whose pose we just fitted onto: the
reconstruction is a least-squares fit to that partner, so it is guaranteed to
look more consistent with it. The donor and the evaluators are therefore
disjoint by construction:

    donor D      the single best-supported partner; its pose fixes the core
    evaluators E = (supported partners) \\ {D}; consistency is measured ONLY
                   against these, before and after

so a compound needs **at least two** supported partners to be testable at all,
and a reconstruction can fail its own test.

⛔ **A reconstructed pose may never donate.** Donors are read only from the
shipped archive, which this script never writes to; outputs go to a separate
tree. Their own report names the failure mode: series-consensus reconstruction
"can lock onto a self-consistent but incorrect mode when the partner poses
themselves are wrong", and our poses are 71.5 % right, so ~28 % of donors are
wrong donors.

Donor support is **cross-engine agreement** (`rmsd_px_vs_of3`): two independent
engines placing the same compound in the same place is evidence from outside
this arm. ⚠️ The stronger signal -- agreement of the shipped pose with an
aligned crystal template core -- needs a cross-frame instrument that does not
exist yet (CLAUDE.md Idea 3, blocker 1) and is NOT used here.

Geometry: all 400 shipped complexes carry the same 214 CA atoms in the same
order (mutual CA fit 0.637 A), so partners superpose onto the target's frame
directly. The reconstructed ligand is written by the project's own validated
writer (`stereo_write_pdb.py`), which changes only the LIG coordinate columns
and asserts the element mapping.

Usage:
  .venv/Scripts/python.exe scripts/series_reconstruct.py --min-frac 0.7 \
      --max-cross 1.5 --out-json data/cofold_prod/series_recon.json
"""
from __future__ import annotations

import argparse
import csv
import io
import json
import pathlib
import statistics
import sys

import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import mcs_pairing as MP  # noqa: E402
from pose_spread import kabsch, parse  # noqa: E402
from stereo_rebuild import split_lig  # noqa: E402
import transplant as tp  # noqa: E402

RDLogger.DisableLog("rdApp.*")
PROJECT = pathlib.Path(__file__).resolve().parent.parent
SHIPPED = PROJECT / "data/cofold_prod/submission_186"


def load_smiles():
    return {r["Molecule_Name"]: r["SMILES"] for r in csv.DictReader(
        io.open(PROJECT / "data/test_blinded.csv", encoding="utf-8"))}


def lig_mol(name: str, smi: str):
    """The shipped pose of `name` as a bonded mol, in its own frame."""
    t = Chem.RemoveAllHs(Chem.MolFromSmiles(smi))
    pose, _ = split_lig(SHIPPED / ("%s.pdb" % name), t)
    return t, pose


def frame_of(name: str):
    ca, _n, _lig = parse(SHIPPED / ("%s.pdb" % name))
    return ca


def transform(mol: Chem.Mol, R, t):
    """A copy of `mol` with its conformer moved by (R, t)."""
    out = Chem.Mol(mol)
    c = out.GetConformer()
    P = c.GetPositions() @ R.T + t
    for i in range(out.GetNumAtoms()):
        c.SetAtomPosition(i, [float(v) for v in P[i]])
    return out


def core_corr(mol_a: Chem.Mol, mol_b: Chem.Mol):
    """Every MCS correspondence between two molecules, with the MCS size.

    ⛔ Deliberately NOT `mcs_map_detail`. That scores pairings by superposing a
    FREE conformer onto a template, which is the right criterion when building
    a pose and the wrong one here: both molecules are already posed in ONE
    frame, so the correspondence has to be judged on the in-frame distance.
    Cached per pair by the caller, because the MCS is identical for the
    `before` and `after` reads.
    """
    patt, n = MP.mcs_pattern(mol_a, mol_b)
    if patt is None:
        return [], 0
    cands, _meta = MP.correspondences(mol_a, mol_b, patt)
    return cands, n


def core_rmsd_corr(mol_a: Chem.Mol, mol_b: Chem.Mol, cands):
    """Best in-frame RMSD over `cands`: symmetry-aware, NO superposition.

    Taking the minimum over correspondences is what makes this a distance
    between two POSES rather than between two labellings -- the same reason
    `rdMolAlign.CalcRMS` is the right instrument elsewhere
    ([[mcs-single-mapping-misplaces-poses]]). A fixed arbitrary correspondence
    would inflate the distance for any symmetric core.
    """
    if not cands:
        return None
    A = mol_a.GetConformer().GetPositions()
    B = mol_b.GetConformer().GetPositions()
    best = None
    for pairs in cands:
        qi = [x for x, _y in pairs]
        ti = [y for _x, y in pairs]
        d = A[qi] - B[ti]
        r = float(np.sqrt((d * d).sum(axis=1).mean()))
        if best is None or r < best:
            best = r
    return best


def core_rmsd(mol_a: Chem.Mol, mol_b: Chem.Mol):
    """Convenience wrapper for one-off comparisons."""
    cands, n = core_corr(mol_a, mol_b)
    return core_rmsd_corr(mol_a, mol_b, cands), n


def consistency(target_pose: Chem.Mol, evaluators, cache):
    """Median in-frame core RMSD of `target_pose` against each evaluator.

    `cache` maps evaluator name -> (correspondences, n_mcs) and is built ONCE
    against the target molecule, so `before` and `after` are measured over the
    identical atom sets. Measuring them over different correspondences would
    make the delta partly an artefact of the matcher.
    """
    vals = []
    for nm, pose in evaluators:
        cands, n = cache[nm]
        if n < 6:
            continue
        r = core_rmsd_corr(target_pose, pose, cands)
        if r is not None:
            vals.append(r)
    if not vals:
        return None, 0
    return float(statistics.median(vals)), len(vals)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--min-frac", type=float, default=0.7,
                    help="MCS must cover this fraction of the TARGET")
    ap.add_argument("--max-cross", type=float, default=1.5,
                    help="donor support: px-vs-of3 RMSD at or below this")
    ap.add_argument("--graph", default="data/cofold_prod/series_graph.csv")
    ap.add_argument("--out-json", default="data/cofold_prod/series_recon.json")
    ap.add_argument("--out-csv", default="data/cofold_prod/series_recon.csv")
    ap.add_argument("--limit", type=int, default=0)
    a = ap.parse_args()

    smiles = load_smiles()
    cross = {}
    for r in csv.DictReader(io.open(
            PROJECT / "data/cofold_prod/cross_engine_rmsd.csv",
            encoding="utf-8")):
        try:
            cross[r["name"]] = float(r["rmsd_px_vs_of3"])
        except (TypeError, ValueError):
            pass

    # directional adjacency: partners whose MCS covers >= min_frac of ME
    adj: dict[str, list[tuple[str, float, int]]] = {}
    for e in csv.DictReader(io.open(PROJECT / a.graph, encoding="utf-8")):
        n_mcs = int(e["mcs_atoms"])
        for me, other, frac in ((e["a"], e["b"], float(e["frac_a"])),
                                (e["b"], e["a"], float(e["frac_b"]))):
            if frac >= a.min_frac:
                adj.setdefault(me, []).append((other, frac, n_mcs))

    # supported partners only; a donor with no cross-engine read is unsupported
    def supported(lst):
        out = [(o, f, n) for o, f, n in lst
               if o in cross and cross[o] <= a.max_cross]
        # best support first: tighter cross-engine agreement, then more core
        out.sort(key=lambda x: (cross[x[0]], -x[1]))
        return out

    eligible = {k: supported(v) for k, v in adj.items()}
    eligible = {k: v for k, v in eligible.items() if len(v) >= 2}
    names = sorted(eligible)
    print("compounds with >= 2 supported partners at frac >= %.2f, "
          "cross <= %.2f : %d" % (a.min_frac, a.max_cross, len(names)))
    if a.limit:
        names = names[:a.limit]

    records, rows = [], []
    for k, name in enumerate(names, 1):
        parts = eligible[name]
        donor, d_frac, d_nmcs = parts[0]
        evals = parts[1:]

        try:
            t_tmpl, t_pose = lig_mol(name, smiles[name])
            if t_pose is None:
                raise ValueError("target pose unreadable")
            ca_t = frame_of(name)
        except Exception as exc:  # noqa: BLE001
            rows.append({"name": name, "status": "target_unreadable",
                         "why": str(exc)[:60]})
            continue

        # evaluators, moved into the target's frame
        ev_posed = []
        for o, _f, _n in evals:
            try:
                _tm, p = lig_mol(o, smiles[o])
                if p is None:
                    continue
                R, t = kabsch(frame_of(o), ca_t)
                ev_posed.append((o, transform(p, R, t)))
            except Exception:  # noqa: BLE001
                continue
        if len(ev_posed) < 1:
            rows.append({"name": name, "status": "no_evaluator"})
            continue

        # one correspondence set per evaluator, shared by before and after
        cache = {nm: core_corr(t_pose, pose) for nm, pose in ev_posed}
        before, n_ev = consistency(t_pose, ev_posed, cache)
        if before is None:
            rows.append({"name": name, "status": "no_evaluator_mcs"})
            continue

        # the donor's pose, moved into the target's frame, is the core template
        try:
            _dm, d_pose = lig_mol(donor, smiles[donor])
            if d_pose is None:
                raise ValueError("donor pose unreadable")
            R, t = kabsch(frame_of(donor), ca_t)
            d_posed = transform(d_pose, R, t)
        except Exception as exc:  # noqa: BLE001
            rows.append({"name": name, "status": "donor_unreadable",
                         "why": str(exc)[:60]})
            continue

        # reconstruct: the target's OWN receptor stays, only the ligand moves
        prot = tp.receptor_cloud(SHIPPED / ("%s.pdb" % name))
        g = tp.graft(smiles[name], d_posed, prot)
        if not g["ok"]:
            rows.append({"name": name, "status": "graft_" + g["why"],
                         "donor": donor, "d_frac": d_frac})
            continue

        after, _n = consistency(g["mol"], ev_posed, cache)
        moved, _n2 = core_rmsd(g["mol"], t_pose)
        row = {"name": name, "status": "built", "donor": donor,
               "d_frac": round(d_frac, 3), "d_nmcs": d_nmcs,
               "donor_cross": round(cross[donor], 3),
               "n_eval": n_ev,
               "cons_before": round(before, 3),
               "cons_after": None if after is None else round(after, 3),
               "cons_delta": None if after is None else round(after - before, 3),
               "moved": None if moved is None else round(moved, 3),
               "n_clash": g["n_clash"], "core_rmsd": g["core_rmsd"],
               "n_tied": g["n_tied"]}
        rows.append(row)
        # `stereo_write_pdb.py` needs match[ti] = index of the rebuilt atom ti
        # in the ligand SUB-MOL, whose atoms `split_lig` adds in PDB file
        # order. Both the rebuilt mol and `t_tmpl` are built as
        # RemoveAllHs(MolFromSmiles(smi)) from the same string, so they share
        # an atom order and this is a plain isomorphism onto the shipped
        # ligand. Any automorphism-equivalent match is equally valid -- it
        # permutes symmetry-equivalent atoms only -- and the writer asserts
        # element agreement atom by atom regardless.
        match = t_pose.GetSubstructMatch(t_tmpl)
        if len(match) != g["mol"].GetNumAtoms():
            rows[-1]["status"] = "no_write_match"
            continue
        records.append({"name": name, "source": str(SHIPPED / ("%s.pdb" % name)),
                        "sdf": Chem.MolToMolBlock(g["mol"]),
                        "match": list(match),
                        "rmsd": row["moved"] or 0.0,
                        "method": "series_recon_donor_%s" % donor,
                        "donor": donor,
                        "cons_before": row["cons_before"],
                        "cons_after": row["cons_after"],
                        "cons_delta": row["cons_delta"]})
        if k % 10 == 0 or k == len(names):
            print("  [%d/%d] %s <- %s  frac %.2f  cons %.2f -> %s  moved %s"
                  % (k, len(names), name, donor, d_frac, before,
                     row["cons_after"], row["moved"]))

    io.open(PROJECT / a.out_json, "w", encoding="utf-8").write(
        json.dumps(records, indent=1))
    keys = ["name", "status", "donor", "d_frac", "d_nmcs", "donor_cross",
            "n_eval", "cons_before", "cons_after", "cons_delta", "moved",
            "n_clash", "core_rmsd", "n_tied", "why"]
    with io.open(PROJECT / a.out_csv, "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=keys, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)

    built = [r for r in rows if r["status"] == "built"
             and r.get("cons_delta") is not None]
    print()
    print("attempted %d, built %d" % (len(rows), len(built)))
    if built:
        imp = [r for r in built if r["cons_delta"] < 0]
        mv = sorted(r["moved"] for r in built if r["moved"] is not None)
        print("  consistency IMPROVED (delta < 0): %d of %d"
              % (len(imp), len(built)))
        print("  delta: median %+.3f  best %+.3f  worst %+.3f A"
              % (statistics.median(r["cons_delta"] for r in built),
                 min(r["cons_delta"] for r in built),
                 max(r["cons_delta"] for r in built)))
        if mv:
            print("  displacement from the shipped pose: median %.2f  max %.2f A"
                  % (statistics.median(mv), mv[-1]))
    print("-> %s / %s" % (a.out_json, a.out_csv))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
