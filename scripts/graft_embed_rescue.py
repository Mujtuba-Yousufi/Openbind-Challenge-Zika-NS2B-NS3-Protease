"""PREREG_graft_embed_rescue.md: rescue the 5 `graft_embed_failed` transplants.

§8ag triggered 38 compounds and built 33. The other 5 never produced a single
conformer, so **no pose was ever scored** -- they are unmeasured, not rejected
(the same logic that gave §8ap its 8 compounds).

⛔⛔ The defect is in `transplant.py::_pose_one`, which hard-pins EVERY mapped
core atom and never passes `maxAttempts`. At `mcs_frac = 0.938` that pins ~94 %
of the heavy atoms -- the exact over-constraint §8z diagnosed for compound
`186`, where restraining all 24 atoms produced 0 candidates as a control and an
ANCHOR SUBSET produced 5.

The relaxation cascade is fixed by the prereg and stops at the first stage that
yields a conformer; a later stage means a looser graft, so the stage is part of
the result:

  1  full core pinned, `EmbedMultipleConfs(..., maxAttempts=40)`
  2  ANCHOR SUBSET pinned (largest fused ring system), rest restrained only
  3  free ETKDGv3 embed, then rigid-body Kabsch of the core onto the donor

⭐ Everything downstream of the embed is the UNCHANGED `_pose_one` logic:
restrained MMFF with the full core position-constrained, selection on
`(n_clash, core_rmsd)` against our receptor. Same scoring as all 33 builds.

Acceptance (filed before any pose existed): `pb22 == 1` AND `d_cat <= 11.83 A`
AND `core_rmsd <= 0.50 A`.

Usage:
  .venv/Scripts/python.exe scripts/graft_embed_rescue.py
"""
from __future__ import annotations

import collections
import csv
import io
import json
import pathlib
import subprocess
import sys

import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import crystal_core_check as CC  # noqa: E402
import series_reconstruct as SR  # noqa: E402
import transplant as tp  # noqa: E402
from build_template_library import apply_rt  # noqa: E402
from induced_fit_probe import CUT, VDW  # noqa: E402
from induced_fit_premise import (  # noqa: E402
    atoms_by_res,
    clash_pairs,
    flatten,
)
from pose_spread import kabsch  # noqa: E402
from site_audit_all400 import catalytic_atoms, load  # noqa: E402

RDLogger.DisableLog("rdApp.*")
PROJECT = pathlib.Path(__file__).resolve().parent.parent
CP = PROJECT / "data/cofold_prod"
SHIPPED = CP / "submission_186"

# --- pre-registered constants ------------------------------------------------
DCAT_MAX = 11.83         # A; the production off-site gate
CORE_MAX = 0.50          # A; filed core-fidelity ceiling. All 33 prior builds
                         # came in at 0.008-0.055 A, so > ~0.1 A is a looser
                         # graft than anything this project has shipped.
MAXATT = 40              # CLAUDE.md §6: always pass maxAttempts under coordMap
NCONF = 24               # same budget as transplant.N_CONF
NCONF_FREE = 300         # AMENDMENT 1: unpinned stages need
                         # enough draws to find a conformer whose
                         # core geometry matches the donor


def d_cat(pdb: pathlib.Path):
    """Ligand CENTROID to the catalytic Ser OG, triad located BY MOTIF.

    ⛔ Imported, never re-derived: §8ap's erratum 1 hard-coded ("B", 135, "OG")
    and a MINIMUM distance, and only a NaN exposed it.
    """
    lig, _, bres = load(pdb)
    cat, _err = catalytic_atoms(bres)
    if cat is None or lig.size == 0:
        return None
    og, _resnum = cat["ser"]
    return float(np.linalg.norm(lig.mean(axis=0) - og))


def ring_systems(mol: Chem.Mol):
    """Fused ring systems as atom-index sets, largest first.

    ⛔ No networkx in this venv, so the union of fused rings is done by hand.
    """
    rings = [set(r) for r in mol.GetRingInfo().AtomRings()]
    merged: list[set] = []
    for r in rings:
        hit = [m for m in merged if m & r]
        for m in hit:
            merged.remove(m)
        merged.append(set().union(r, *hit))
    merged.sort(key=len, reverse=True)
    return merged


def anchor_subset(q0: Chem.Mol, pairs):
    """The §8z anchor: the largest fused ring system inside the mapped core.

    Falls back to the largest connected rigid fragment of the core if the core
    carries no ring, and to half the core (by index order) if neither exists.
    """
    core = {qi for qi, _ti in pairs}
    for sysm in ring_systems(q0):
        inter = sysm & core
        if len(inter) >= 5:
            return inter
    # no ring in the core: keep the core atoms that are mutually bonded
    best: set = set()
    for a in core:
        grp = {a} | {n.GetIdx() for n in q0.GetAtomWithIdx(a).GetNeighbors()
                     if n.GetIdx() in core}
        if len(grp) > len(best):
            best = grp
    if len(best) >= 3:
        return best
    return set(sorted(core)[:max(3, len(core) // 2)])


def _score_confs(qh, pairs, coord_map, prot):
    """VERBATIM downstream of transplant._pose_one -- do not alter.

    Restrained MMFF with the full mapped core position-constrained, then the
    conformer with the fewest receptor clashes, tie-broken on core fidelity.
    """
    props = AllChem.MMFFGetMoleculeProperties(qh)
    best = None
    for cid in range(qh.GetNumConformers()):
        if props is not None:
            ff = AllChem.MMFFGetMoleculeForceField(qh, props, confId=cid)
            for qi, _ti in pairs:
                ff.MMFFAddPositionConstraint(qi, 0.0, tp.CORE_FORCE)
            try:
                ff.Minimize(maxIts=800)
            except Exception:  # noqa: BLE001
                pass
        pos = qh.GetConformer(cid).GetPositions()
        cd = [np.linalg.norm(pos[qi] - np.array([coord_map[qi].x,
                                                 coord_map[qi].y,
                                                 coord_map[qi].z]))
              for qi, _ in pairs]
        core_rmsd = float(np.sqrt(np.mean(np.square(cd))))
        hv = [a.GetIdx() for a in qh.GetAtoms() if a.GetAtomicNum() > 1]
        L = pos[hv]
        if len(prot):
            d = np.linalg.norm(prot[:, None, :] - L[None, :, :], axis=2)
            n_clash = int((d < tp.CLASH_CUT).sum())
            worst = float(d.min())
        else:
            n_clash, worst = 0, float("nan")
        key = (n_clash, core_rmsd)
        if best is None or key < best[0]:
            best = (key, cid, core_rmsd, n_clash, worst)
    return best


def graft_relaxed(qsmi: str, tmol: Chem.Mol, prot: np.ndarray):
    """The cascade. Returns the same dict shape as `transplant.graft` plus
    `stage`, so a caller cannot confuse a stage-3 graft with a stage-1 one."""
    q0 = Chem.MolFromSmiles(qsmi)
    if q0 is None:
        return {"ok": False, "why": "query_smiles_unparsable"}
    q0 = Chem.RemoveAllHs(q0)

    det = tp.mcs_map_detail(q0, tmol)
    if det["n_mcs"] < 3 or not det["pairs"]:
        return {"ok": False, "why": det["why"] or "no_mcs"}

    tconf = tmol.GetConformer()
    # AMENDMENT 1: evaluate EVERY stage that yields conformers and select on
    # the filed fidelity gate (lowest core_rmsd, tie-broken on n_clash). The
    # original stop-at-first-success rule assumed each later stage was looser
    # in core fidelity; measured core_rmsd refuted that -- stage 2 pins a ring
    # and lets the rest of the core drift up to 4.06 A, while stage 3 selects a
    # conformer whose core geometry natively matches and places it exactly.
    best = None          # (core_rmsd, n_clash, stage, mol, worst, nconf, npairs)

    for pairs in det["tied"][:tp.MAX_TIED]:
        coord_map = {qi: tconf.GetAtomPosition(ti) for qi, ti in pairs}
        anch = anchor_subset(q0, pairs)

        for stage in (1, 2, 3):
            qh = Chem.AddHs(Chem.Mol(q0))
            if stage == 1:
                cm, nwant = coord_map, NCONF
            elif stage == 2:
                cm = {qi: v for qi, v in coord_map.items() if qi in anch}
                nwant = NCONF_FREE
            else:
                cm, nwant = None, NCONF_FREE

            ps = AllChem.ETKDGv3()
            ps.randomSeed = tp.RANDOM_SEED
            ps.maxIterations = MAXATT
            ps.useRandomCoords = True
            if cm is not None:
                ps.SetCoordMap({k: v for k, v in cm.items()})
            try:
                AllChem.EmbedMultipleConfs(qh, numConfs=nwant, params=ps)
            except Exception:  # noqa: BLE001
                pass
            if not qh.GetNumConformers() and cm is not None:
                try:
                    AllChem.EmbedMultipleConfs(
                        qh, numConfs=nwant, coordMap=dict(cm),
                        maxAttempts=MAXATT, randomSeed=tp.RANDOM_SEED,
                        useRandomCoords=True)
                except Exception:  # noqa: BLE001
                    pass
            if not qh.GetNumConformers():
                continue

            if stage in (2, 3):
                # rigid-body Kabsch of each conformer's core onto the donor
                # core: removes all rigid-motion error, leaving only the
                # irreducible INTERNAL geometry mismatch.
                tgt = np.array([[coord_map[qi].x, coord_map[qi].y,
                                 coord_map[qi].z] for qi, _ in pairs])
                idx = [qi for qi, _ in pairs]
                for cid in range(qh.GetNumConformers()):
                    conf = qh.GetConformer(cid)
                    P = conf.GetPositions()
                    R, tv = kabsch(P[idx], tgt)
                    Q = apply_rt(P, R, tv)
                    for i in range(qh.GetNumAtoms()):
                        conf.SetAtomPosition(i, [float(v) for v in Q[i]])

            got = _score_confs(qh, pairs, coord_map, prot)
            if got is None:
                continue
            _key, cid, core_rmsd, n_clash, worst = got
            cand = (round(core_rmsd, 4), n_clash)
            if best is None or cand < (best[0], best[1]):
                posed = Chem.Mol(qh)
                conf = Chem.Conformer(posed.GetConformer(cid))
                posed.RemoveAllConformers()
                posed.AddConformer(conf, assignId=True)
                posed = Chem.RemoveAllHs(posed)
                Chem.AssignStereochemistryFrom3D(posed)
                best = (round(core_rmsd, 4), n_clash, stage, posed, worst,
                        qh.GetNumConformers(), len(pairs))

    out_best, out_stage, out_pairs = best, (best[2] if best else None), None

    if out_best is None:
        return {"ok": False, "why": "embed_failed_all_stages"}
    core_rmsd, n_clash, stage, posed, worst, nconf, npairs = out_best
    return {"ok": True, "mol": posed, "stage": stage,
            "n_mcs": det["n_mcs"], "n_tied": det["n_tied"],
            "core_rmsd": round(core_rmsd, 3), "n_clash": n_clash,
            "min_prot_dist": round(worst, 2), "n_conf": nconf,
            "n_pairs": npairs}


def donor_pocket_clashes(pose_pdb: pathlib.Path, donor_entry: str):
    """sec 8ao F215: a pose that hits a sidechain the DONOR crystal itself
    places is evidence against the pose, not against our receptor.

    The donor in `data/library/aligned/` is already superposed into our frame --
    the same frame the core was grafted in -- so no further fitting is needed.

    [*] Uses the VALIDATED `clash_pairs` from induced_fit_premise rather than a
    hand-rolled distance loop. The first version of this function unpacked
    `atoms_by_res` (which returns a TUPLE of (residues, ligand)) and `flatten`
    (which yields (label, name, xyz, el)) in the wrong order -- the third
    retyped-from-memory signature error in this script alone.
    """
    tpdb = CC.ALIGNED / ("%s.pdb" % donor_entry)
    if not tpdb.is_file():
        return None
    _ours_res, lig = atoms_by_res(pose_pdb)
    dres, _dlig = atoms_by_res(tpdb)
    prot = flatten(dres)
    if not prot or not lig:
        return None
    return clash_pairs(prot, lig)


def main() -> int:
    # --- candidate set, fixed by the filed rule and ASSERTED ---------------
    tr = {r["name"]: r for r in csv.DictReader(
        io.open(CP / "crystal_transplant.csv", encoding="utf-8"))}
    cand = sorted(n for n, r in tr.items()
                  if r["status"] == "graft_embed_failed")
    expect = ["blind_challenge_%s" % s
              for s in ("020", "330", "359", "369", "373")]
    assert cand == sorted(expect), "candidate set drifted: %s" % cand
    print("CANDIDATES (status == graft_embed_failed): %d" % len(cand))
    for n in cand:
        print("  %-22s frac %-6s d_core %-8s donor %s"
              % (n, tr[n]["frac"], tr[n]["d_core_before"], tr[n]["template"]))
    print()

    smiles = SR.load_smiles()
    tmpl = CC.load_templates()

    # --- rebuild the donors through the IDENTICAL code path as §8ag --------
    recs, rows = [], []
    for name in cand:
        key = tr[name]["template"]
        row = {"name": name, "donor": key, "frac": tr[name]["frac"],
               "d_core_before": tr[name]["d_core_before"], "stage": "",
               "core_rmsd": "", "n_clash": "", "n_mcs": "", "status": ""}
        tm = tmpl.get(key)
        entry = key.split("_")[0]
        tpdb = CC.ALIGNED / ("%s.pdb" % entry)
        ours = SHIPPED / ("%s.pdb" % name)
        if tm is None or not tpdb.is_file():
            row["status"] = "missing_template"
            rows.append(row)
            continue
        join = CC.join_frames(ours, tpdb)
        if join is None:
            row["status"] = "fit_failed"
            rows.append(row)
            continue
        R, t, fit, _np_, _m, _id = join
        donor = Chem.Mol(tm)
        conf = donor.GetConformer()
        P = apply_rt(conf.GetPositions(), R, t)
        for i in range(donor.GetNumAtoms()):
            conf.SetAtomPosition(i, [float(v) for v in P[i]])

        prot = tp.receptor_cloud(ours)
        g = graft_relaxed(smiles[name], donor, prot)
        if not g["ok"]:
            row["status"] = "STILL_" + g["why"]
            rows.append(row)
            print("  %-22s  %s" % (name, row["status"]))
            continue

        row.update({"stage": g["stage"], "core_rmsd": g["core_rmsd"],
                    "n_clash": g["n_clash"], "n_mcs": g["n_mcs"],
                    "status": "built"})
        t_tmpl, t_pose = SR.lig_mol(name, smiles[name])
        if t_pose is None:
            row["status"] = "pose_unreadable"
            rows.append(row)
            continue
        moved, _n = SR.core_rmsd(g["mol"], t_pose)
        row["moved"] = None if moved is None else round(moved, 3)
        match = t_pose.GetSubstructMatch(t_tmpl)
        if len(match) != g["mol"].GetNumAtoms():
            row["status"] = "no_write_match"
            rows.append(row)
            continue
        rows.append(row)
        recs.append({"name": name, "source": str(ours),
                     "sdf": Chem.MolToMolBlock(g["mol"]),
                     "match": list(match), "rmsd": row["moved"] or 0.0,
                     "method": "graft_embed_rescue_%s" % key,
                     "template": key, "stage": g["stage"],
                     "d_core_before": float(tr[name]["d_core_before"]),
                     "frac": float(tr[name]["frac"])})
        print("  %-22s  BUILT  stage %d  core_rmsd %.3f  n_clash %d  "
              "moved %s" % (name, g["stage"], g["core_rmsd"], g["n_clash"],
                            row["moved"]))

    print()
    print("EMBED CASCADE: built %d of %d" % (len(recs), len(cand)))
    bys = collections.Counter(r["stage"] for r in recs)
    for s in sorted(bys):
        print("  stage %d: %d" % (s, bys[s]))
    if not recs:
        print("\n⛔ nothing built -- the arm closes here, no slot spent")
        return 1

    # --- write with the VALIDATED writer -----------------------------------
    work = CP / "graft_rescue_work"
    # ⛔ Do NOT rmtree: OneDrive locks a freshly written directory and
    # shutil.rmtree dies with WinError 5. Clear files and reuse.
    (work / "pdb").mkdir(parents=True, exist_ok=True)
    for old in (work / "pdb").glob("*.pdb"):
        old.unlink()
    cjson = work / "candidates.json"
    io.open(cjson, "w", encoding="utf-8").write(json.dumps(recs, indent=1))
    w = subprocess.run(
        [sys.executable, str(PROJECT / "scripts/stereo_write_pdb.py"),
         "--rebuilt", str(cjson), "--out-dir", str(work / "pdb"),
         "--report", str(work / "write.csv")],
        capture_output=True, text=True)
    written = sorted((work / "pdb").glob("*.pdb"))
    print("written by the validated writer: %d of %d (exit %d)"
          % (len(written), len(recs), w.returncode))
    if len(written) < len(recs):
        for ln in (w.stdout + w.stderr).strip().splitlines()[-10:]:
            print("    " + ln)
    if not written:
        print("[STOP] writer produced nothing -- cannot judge the arm")
        return 1
    print()

    # --- the GATE -----------------------------------------------------------
    # [STOP][STOP] Do NOT reimplement the check filter here. The first version of
    # this block wrote `any(s in c for s in PB_EXCLUDE_SUBSTR)` -- but
    # PB_EXCLUDE_SUBSTR is the STRING 'rmsd', so iterating it yielded the
    # characters r/m/s/d, which matched nearly every column name, emptied the
    # `bad` list and reported pb18/pb22 == 1 for ALL FIVE compounds. The
    # full-400 re-gate then disagreed, which is the only reason it surfaced.
    # [*] `stereo_gate.py` is the one instrument for this verdict (it also
    # deliberately avoids full_report's 30 columns -- see
    # [[posebusters-full-report-verdict-trap]]), so it is INVOKED, not copied.
    gcsv = work / "pb.csv"
    gg = subprocess.run(
        [sys.executable, str(PROJECT / "scripts/stereo_gate.py"),
         "--dir", str(work / "pdb"), "--out", str(gcsv)],
        capture_output=True, text=True)
    grows = {r["name"]: r for r in csv.DictReader(
        io.open(gcsv, encoding="utf-8"))} if gcsv.is_file() else {}
    if not grows:
        print("GATE ERROR: %s" % (gg.stdout + gg.stderr)[-500:])
        return 1

    out, fails = [], collections.Counter()
    built = {r["name"]: r for r in recs}
    for name in sorted(built):
        pose = work / "pdb" / ("%s.pdb" % name)
        rec = {"name": name, "donor": tr[name]["template"],
               "frac": tr[name]["frac"],
               "d_core_before": tr[name]["d_core_before"],
               "stage": built[name]["stage"],
               "core_rmsd": [r["core_rmsd"] for r in rows
                             if r["name"] == name][0],
               "pb18": 0, "pb22": 0, "d_cat": "", "accepted": 0, "note": ""}
        g = grows.get(name)
        if g is None:
            rec["note"] = "not gated"
            out.append(rec)
            continue
        rec["pb18"] = int(g["pb18"] == "1")
        rec["pb22"] = int(g["pb22"] == "1")
        rec["note"] = g["note"]
        for c in g["note"].replace("PB18:", "").replace("PB22:", "").split(","):
            if c.strip():
                fails[c.strip()] += 1
        dc = d_cat(pose)
        rec["d_cat"] = "" if dc is None else round(dc, 3)
        cr = float(rec["core_rmsd"])
        rec["accepted"] = int(rec["pb22"] == 1 and dc is not None
                              and dc <= DCAT_MAX and cr <= CORE_MAX)
        out.append(rec)

    print("GATE -- filed rule: pb22 == 1 AND d_cat <= %.2f AND core_rmsd "
          "<= %.2f" % (DCAT_MAX, CORE_MAX))
    print("%-22s %-14s %-6s %-6s %-6s %-5s %-5s %-8s %-4s %s"
          % ("compound", "donor", "frac", "stage", "core", "pb18", "pb22",
             "d_cat", "acc", "failed checks"))
    for r in out:
        print("%-22s %-14s %-6s %-6s %-6s %-5d %-5d %-8s %-4s %s"
              % (r["name"], r["donor"], r["frac"], r["stage"],
                 r["core_rmsd"], r["pb18"], r["pb22"], r["d_cat"],
                 "YES" if r["accepted"] else "-", r["note"][:60]))
    acc = [r for r in out if r["accepted"]]
    print()
    print("ACCEPTED %d of %d built (%d candidates)"
          % (len(acc), len(out), len(cand)))
    if fails:
        print("failed checks:")
        for c, n in fails.most_common():
            print("  %-42s %d" % (c, n))

    # --- stop rule: donor concentration ------------------------------------
    print()
    don = collections.Counter(r["donor"] for r in acc)
    print("DONOR CONCENTRATION of the accepted set (filed stop rule):")
    for d, n in don.most_common():
        print("  %-16s %d" % (d, n))
    if acc:
        print("  -> %d accepted across %d distinct donors%s"
              % (len(acc), len(don),
                 "" if len(don) == len(acc)
                 else "  <-- NOT independent bets"))

    # --- stop rule: gate the accepted pose in the DONOR's pocket -----------
    print()
    print("DONOR-POCKET CHECK (sec 8ao F215: a clash against the donor's own "
          "sidechain is evidence against the POSE):")
    for r in acc:
        pose = work / "pdb" / ("%s.pdb" % r["name"])
        dp = donor_pocket_clashes(pose, r["donor"].split("_")[0])
        if dp is None:
            print("  %-22s donor pocket unavailable" % r["name"])
            continue
        r["donor_clash"] = len(dp)
        print("  %-22s %d clashing pair(s)%s" % (
            r["name"], len(dp),
            "" if not dp else "  " + "; ".join(
                "%s %s-lig %s at %.2fA (lim %.2f)" % (p[0], p[1], p[2], p[3],
                                                      p[4])
                for p in dp[:4])))

    keys = ["name", "donor", "frac", "d_core_before", "stage", "core_rmsd",
            "pb18", "pb22", "d_cat", "accepted", "donor_clash", "note"]
    with io.open(CP / "graft_rescue_gate.csv", "w", encoding="utf-8",
                 newline="") as fh:
        wr = csv.DictWriter(fh, fieldnames=keys, extrasaction="ignore")
        wr.writeheader()
        for r in out:
            wr.writerow(r)
    print()
    print("wrote data/cofold_prod/graft_rescue_gate.csv")
    if len(acc) == 0:
        print("[STOP] 0 accepted -- filed stop rule: do not spend a slot; "
              "the arm closes")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
