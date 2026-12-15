"""UPPER BOUND on a 'hedge between two modes' pose, on held-out references.

The success gate is a 1.5 A ball in pose space. If two engines disagree by
1.5-3.0 A, a pose BETWEEN them is within 0.75-1.5 A of each, so it can pass when
either engine is right -- while shipping one engine's pose passes only if that
engine is right. 15 % of the blinded compounds sit in that disagreement zone
(px vs of3-ob, data/cofold_prod/cross_engine_rmsd.csv), so the question is worth
one cheap, reference-based measurement before anything is built.

THIS IS AN UPPER BOUND, deliberately: the midpoint is the raw atom-wise average
(no clash relief, no geometry repair), so it ignores PoseBusters and ignores
lDDT-PLI > 0.8. If even the raw bound shows nothing, the idea is dead and no
repair is worth writing. If it shows something, repair is the next question.

Instrument: bench150 (all site 0, references in data/library/aligned), two
HELD-OUT engines (Protenix v0.5.0-constraint arms B0/B2 and Boltz-2 arm A), pose
RMSD by `px_verify_independent` (sequence-aligned all-CA superposition, then
RDKit CalcRMS, symmetry-corrected, no re-alignment). NOT BiSyRMSD, which
superposes on the binding site; read thresholds as approximate.

Wiring check: every pose's CalcRMS to the crystal is compared with
`px_verify_independent.rmsd_one` on the same inputs and must agree to 1e-6.

Usage: python scripts/hedge_bound.py
"""
from __future__ import annotations

import collections
import csv
import io
import math
import pathlib
import sys

import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import rdMolAlign

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import px_verify_independent as V  # noqa: E402

RDLogger.DisableLog("rdApp.*")
P = pathlib.Path(__file__).resolve().parent.parent
BENCH = P / "data/cofold_prod/bench150.csv"
ALIGNED = P / "data/library/aligned"
PXB = pathlib.Path("<WINHOME>/px_constraint_bench")
BOLTZ = pathlib.Path("<WINHOME>/boltz_bench")
THRESH = (1.5, 1.25, 1.0)
ZONE = (1.5, 3.0)


def mcnemar_exact(b, c):
    n = b + c
    if n == 0:
        return 1.0
    k = min(b, c)
    return min(1.0, 2 * sum(math.comb(n, i) for i in range(0, k + 1)) / 2 ** n)


def pose_in_ref(model_pdb, ref_prot, smiles):
    """Ligand mol of a pose, in the reference frame, bond orders from SMILES."""
    mp, mh = V.chains(model_pdb)
    Pm, Q = V.correspond(mp, ref_prot)
    if len(Pm) < 50:
        return None, "only %d CA pairs" % len(Pm)
    R, t = V.kabsch(Pm, Q)
    fit = float(np.sqrt((((R @ Pm.T).T + t - Q) ** 2).sum(1).mean()))
    if fit > V.FIT_GATE:
        return None, "fit %.2f" % fit
    mlig = [r for _c, r in mh if r.name == "LIG"]
    if len(mlig) != 1:
        return None, "%d LIG" % len(mlig)
    mm = V.lig_mol(mlig[0], smiles)
    if mm is None:
        return None, "mol build failed"
    conf = mm.GetConformer()
    for i in range(mm.GetNumAtoms()):
        p = conf.GetAtomPosition(i)
        v = R @ np.array([p.x, p.y, p.z]) + t
        conf.SetAtomPosition(i, Chem.rdGeometry.Point3D(*map(float, v)))
    return mm, None


def best_map(a, b):
    """(rmsd, mapping a->b indices) minimising RMSD over automorphisms, no realign."""
    ms = b.GetSubstructMatches(a, uniquify=False, useChirality=False, maxMatches=20000)
    A = a.GetConformer().GetPositions()
    B = b.GetConformer().GetPositions()
    best = None
    for m in ms:
        d = float(np.sqrt(((A - B[list(m)]) ** 2).sum(1).mean()))
        if best is None or d < best[0]:
            best = (d, list(m))
    return best


def midpoint(a, b, mapping, w=0.5):
    out = Chem.Mol(a)
    A = a.GetConformer().GetPositions()
    B = b.GetConformer().GetPositions()
    M = (1 - w) * A + w * B[mapping]
    conf = out.GetConformer()
    for i in range(out.GetNumAtoms()):
        conf.SetAtomPosition(i, Chem.rdGeometry.Point3D(*map(float, M[i])))
    return out


def main():
    bench = list(csv.DictReader(io.open(BENCH, encoding="utf-8")))
    # argmax sample per Protenix-constraint arm, from the scored sample tables
    pick = {}
    for arm in ("B0", "B1", "B2"):
        best = {}
        for r in csv.DictReader(io.open(P / ("data/cofold_prod/bench_armPX%s_samples.csv" % arm), encoding="utf-8")):
            n = r["name"]
            if n not in best or float(r["confidence"]) > float(best[n]["confidence"]):
                best[n] = r
        pick[arm] = best
    engines = collections.defaultdict(dict)   # engine -> name -> mol (ref frame)
    refm, skipped = {}, collections.Counter()
    check_n = 0
    for b in bench:
        name = "%s_%s" % (b["entry"], b["lig_code"])
        ref_pdb = ALIGNED / (b["entry"] + ".pdb")
        rp, rh = V.chains(ref_pdb)
        cand = [r for _c, r in rh if r.name not in ("HOH", "DOD") and len(r) >= 6]
        if not cand:
            skipped["no crystal ligand"] += 1
            continue
        rm = V.lig_mol(max(cand, key=len), b["smiles"])
        if rm is None:
            skipped["ref mol"] += 1
            continue
        refm[name] = rm
        paths = {}
        for arm in ("B0", "B2"):
            if name in pick[arm]:
                s = int(pick[arm][name]["sample"])
                paths["PX-" + arm] = PXB / ("pdb_" + arm) / name / ("%s_sample_%d_model.pdb" % (name, s))
        for sfx in ("", "2"):
            c = BOLTZ / ("armA" + sfx) / "out/boltz_results_inputs/predictions" / name / ("%s_model_0.pdb" % name)
            if c.exists():
                paths["BOLTZ2"] = c
                break
        for eng, pth in paths.items():
            if not pth.exists():
                skipped["missing " + eng] += 1
                continue
            mm, err = pose_in_ref(pth, rp, b["smiles"])
            if mm is None or mm.GetNumAtoms() != rm.GetNumAtoms():
                skipped["%s: %s" % (eng, err or "atom count")] += 1
                continue
            engines[eng][name] = mm
            if check_n < 6:                                   # wiring check against the original
                ref_v, _fit, e2 = V.rmsd_one(pth, ref_pdb, b["smiles"])
                mine = float(rdMolAlign.CalcRMS(mm, rm))
                assert ref_v is not None and abs(ref_v - mine) < 1e-6, (name, eng, ref_v, mine)
                check_n += 1
    print("poses built:", {k: len(v) for k, v in engines.items()}, "| skipped:", dict(skipped))
    print("wiring check passed on %d poses (identical to px_verify_independent.rmsd_one)\n" % check_n)

    def rm_to_ref(name, mol):
        return float(rdMolAlign.CalcRMS(mol, refm[name]))

    for X, Y in (("PX-B0", "PX-B2"), ("PX-B0", "BOLTZ2"), ("PX-B2", "BOLTZ2")):
        names = sorted(set(engines[X]) & set(engines[Y]))
        rows = []
        for n in names:
            a, bm = engines[X][n], engines[Y][n]
            d, mp_ = best_map(a, bm)
            m = midpoint(a, bm, mp_)
            rows.append(dict(n=n, d=d, rx=rm_to_ref(n, a), ry=rm_to_ref(n, bm), rm=rm_to_ref(n, m)))
        zone = [r for r in rows if ZONE[0] <= r["d"] < ZONE[1]]
        print("=== %s vs %s: %d compounds with both poses | pose-pose RMSD: <1.5 %d | zone [%.1f,%.1f) %d | >=3 %d" % (
            X, Y, len(rows), sum(1 for r in rows if r["d"] < ZONE[0]), ZONE[0], ZONE[1], len(zone),
            sum(1 for r in rows if r["d"] >= ZONE[1])))
        for th in THRESH:
            sx = sum(r["rx"] < th for r in rows)
            sy = sum(r["ry"] < th for r in rows)
            sx_z = sum(r["rx"] < th for r in zone)
            sy_z = sum(r["ry"] < th for r in zone)
            sm_z = sum(r["rm"] < th for r in zone)
            orc_z = sum(min(r["rx"], r["ry"]) < th for r in zone)
            # policy: ship X, but in the zone ship the midpoint
            b_ = sum(1 for r in zone if r["rx"] < th and not r["rm"] < th)      # hedge loses
            c_ = sum(1 for r in zone if not r["rx"] < th and r["rm"] < th)      # hedge wins
            b2 = sum(1 for r in zone if r["ry"] < th and not r["rm"] < th)
            c2 = sum(1 for r in zone if not r["ry"] < th and r["rm"] < th)
            print("  thr %.2f | all: X %d/%d Y %d/%d | zone n=%d: X %d, Y %d, MID %d, oracle(X,Y) %d | "
                  "MID vs X: +%d/-%d p=%.3f | MID vs Y: +%d/-%d p=%.3f" % (
                      th, sx, len(rows), sy, len(rows), len(zone), sx_z, sy_z, sm_z, orc_z,
                      c_, b_, mcnemar_exact(b_, c_), c2, b2, mcnemar_exact(b2, c2)))
        print()
    print("Reading: MID is a raw atom-wise average (no repair). 'MID vs X +w/-l' counts zone compounds where the")
    print("hedge flips a miss to a pass (+) or a pass to a miss (-).")


if __name__ == "__main__":
    sys.exit(main())
