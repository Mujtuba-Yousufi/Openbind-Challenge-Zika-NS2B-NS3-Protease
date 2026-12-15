"""Build Protenix v0.5.0-constraint arm-B2 inputs for the BLINDED Stage 2 group test.

Pre-registered in data/cofold_prod/PREREG_px_constraint_stage2.md, filed before any
constrained pose for a blinded compound exists.

Stage 1 (PREREG_px_constraint_probe.md, PLAN.md F247) measured arm B2 on bench150.
This script applies the SAME recipe to blinded compounds and changes nothing but the
query set. Nothing about the recipe is retyped from memory:

  * every constant and every helper (`analogue_residues`, `canon`, `load_library`,
    `ser_position`) is IMPORTED from px_constraint_inputs.py;
  * the per-query block in `b2_residues` is a verbatim copy of that file's main()
    loop body (the part that is inline there and cannot be imported), and
  * `--selftest N` regenerates the B2 constraint for N bench queries with THIS code
    and demands it equals the stored Stage 1 input, byte for byte in content. A
    copy that drifts fails here before it can touch a blinded compound
    ([[never-retype-a-call-you-can-copy]]).

The target set is DERIVED from the instruments at run time, never hard-coded
([[printed-number-is-not-a-computed-number]]): the 85 compounds of F252/F253 (<= 15
heavy atoms, or best analogue deposited 2025-02-26 / 2025-03-05) whose shipped
`arb3` pose has d_core >= 2 A, and the script ABORTS unless that is 85 and 52.

Usage:
  .venv/Scripts/python.exe scripts/px_constraint_blinded_inputs.py --selftest 20
  .venv/Scripts/python.exe scripts/px_constraint_blinded_inputs.py --blinded
"""
from __future__ import annotations

import argparse
import csv
import io
import json
import pathlib
import sys

import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, DataStructs

RDLogger.DisableLog("rdApp.*")
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from of3_build_inputs import BENCH, BLINDED, CHAIN_A, CHAIN_B  # noqa: E402
from px_build_inputs import _job  # noqa: E402
from mcs_pairing import mcs_pattern  # noqa: E402
from px_constraint_inputs import (  # noqa: E402
    MAX_RESIDUES, MIN_MCS, MIN_MCS_FRAC, N_ANALOGUES, POCKET_MAX_D,
    TOPK_TANIMOTO, analogue_residues, canon, load_library, ser_position)

PROJECT = pathlib.Path(__file__).resolve().parent.parent
CP = PROJECT / "data/cofold_prod"
OUT = PROJECT / "data/px_constraint"
BASE = "submission_arb3"      # the live final archive the payload would sit on
CONDEMNED = 2.0               # shipped d_core >= this: the F252/F253 'condemned' set
TIER1_CUT = 3.0               # T1 = shipped d_core >= this (build_arbitration.SHIPPED_BAD, F240)
MIN_FRAC = 0.6                # the core must be measurable to this (build_arbitration.py)


def library_state():
    """Verbatim from px_constraint_inputs.main(): the library handles."""
    ser = ser_position()
    lib, tmols = load_library()
    usable = [e for e, r in lib.items() if r["site"] == "0" and e in tmols]
    lfp = {e: AllChem.GetMorganFingerprintAsBitVect(tmols[e], 2, 2048)
           for e in usable}
    lcan = {e: canon(Chem.MolToSmiles(tmols[e])) for e in usable}
    return usable, tmols, lfp, lcan, ser


def b2_residues(state, smiles, exclude):
    """Verbatim copy of px_constraint_inputs.main()'s per-query block.

    `exclude` replaces the bench-only `e != r["entry"] and e != r["loo_exclude"]`
    (a blinded compound has no library entry of its own, so it is empty there).
    """
    usable, tmols, lfp, lcan, ser = state
    q = Chem.MolFromSmiles(smiles)
    qc = canon(smiles)
    nq = q.GetNumHeavyAtoms()
    qfp = AllChem.GetMorganFingerprintAsBitVect(q, 2, 2048)
    cands = [e for e in usable if e not in exclude and lcan[e] != qc]
    cands.sort(key=lambda e: -DataStructs.TanimotoSimilarity(qfp, lfp[e]))
    chosen, skips = [], []
    for e in cands[:TOPK_TANIMOTO]:
        patt, n = mcs_pattern(q, tmols[e])
        if patt is None or n < MIN_MCS or n / nq < MIN_MCS_FRAC:
            continue
        try:
            res = analogue_residues(e, tmols[e], patt)
        except RuntimeError as ex:
            skips.append((e, str(ex)))
            continue
        chosen.append((e, n, res))
        if len(chosen) == N_ANALOGUES:
            break

    # vote: residues contacted in >= 2 analogues if we have >= 2, else all
    votes = {}
    for _e, _n, res in chosen:
        for k, d in res.items():
            votes.setdefault(k, []).append(d)
    need = 2 if len(chosen) >= 2 else 1
    keep = sorted(((np.mean(v), k) for k, v in votes.items()
                   if len(v) >= need))[:MAX_RESIDUES]
    extra = [k for _d, k in keep if not (k[0] == 2 and k[1] == ser)]
    return chosen, skips, extra


def pocket(res_keys):
    """Verbatim from px_constraint_inputs.main()."""
    return {"pocket": {
        "binder_chain": {"entity": 3, "copy": 1},
        "contact_residues": [{"entity": e, "copy": 1, "position": p}
                             for e, p in res_keys],
        "max_distance": POCKET_MAX_D}}


def selftest(n: int) -> int:
    state = library_state()
    ser = state[4]
    stored = {j["name"]: j for j in json.loads(
        (OUT / "px_bench_B2.json").read_text(encoding="utf-8"))}
    rows = list(csv.DictReader(open(BENCH, encoding="utf-8")))
    step = max(1, len(rows) // n)
    pick = rows[::step][:n]
    bad, with_extra = 0, 0
    for r in pick:
        name = f"{r['entry']}_{r['lig_code']}"
        _chosen, _skips, extra = b2_residues(
            state, r["smiles"], {r["entry"], r["loo_exclude"]})
        mine = pocket([(2, ser)] + extra)
        same = mine == stored[name]["constraint"]
        with_extra += bool(extra)
        bad += (not same)
        print("  %-16s extra residues %d  %s"
              % (name, len(extra), "== Stage 1 input" if same else "** DIFFERS **"))
    print("selftest: %d queries, %d carry analogue residues, %d differ from Stage 1"
          % (len(pick), with_extra, bad))
    if bad or with_extra == 0:
        print("ABORT: the copy does not reproduce Stage 1 (or the test never "
              "exercised an analogue-bearing query)")
        return 1
    print("PASS: this builder reproduces the stored Stage 1 B2 constraint exactly")
    return 0


def derive_targets():
    part = list(csv.DictReader(io.open(
        PROJECT / "data/anchor/analogue_size_partition.csv", encoding="utf-8")))
    g85 = {r["name"] for r in part
           if int(r["ha"]) <= 15 or r["group"] in ("2025-02-26", "2025-03-05")}
    core = {r["name"]: r for r in csv.DictReader(io.open(
        CP / ("crystal_core_%s_site0.csv" % BASE), encoding="utf-8"))}
    cond = {n for n, r in core.items()
            if r["status"] == "ok" and float(r["d_core"]) >= CONDEMNED}
    tg = sorted(g85 & cond)
    if len(g85) != 85 or len(tg) != 52:
        raise SystemExit("ABORT: derived group %d (want 85) and targets %d (want 52); "
                         "an instrument or archive changed" % (len(g85), len(tg)))
    return tg, core, {r["name"]: r for r in part}


def blinded() -> int:
    if len(CHAIN_A) != 46 or len(CHAIN_B) != 168:
        raise SystemExit("ABORT: construct is not the official 46+168")
    targets, core, part = derive_targets()
    smi = {r["Molecule_Name"]: r["SMILES"]
           for r in csv.DictReader(open(BLINDED, encoding="utf-8"))}
    state = library_state()
    ser = state[4]
    print("catalytic Ser = chain B position %d; %d targets" % (ser, len(targets)))
    jobs, rows = [], []
    for name in targets:
        chosen, skips, extra = b2_residues(state, smi[name], set())
        c = core[name]
        frac = float(c["frac_measured"])
        eligible = bool(extra) and frac >= MIN_FRAC
        why = ("ok" if eligible else
               ("no analogue residue beyond the Ser (B2 == B1)" if not extra
                else "shipped frac_measured %.3f < %.1f" % (frac, MIN_FRAC)))
        tier = ("" if not eligible else
                ("T1" if float(c["d_core"]) >= TIER1_CUT else "T2"))
        rows.append({
            "name": name, "ha": part[name]["ha"], "group": part[name]["group"],
            "shipped_d_core": c["d_core"], "shipped_frac": c["frac_measured"],
            "template": c["template"],
            "analogues": ";".join(e for e, _n, _r in chosen),
            "n_extra": len(extra),
            "extra": ";".join("%d:%d" % k for k in extra),
            "eligible": int(eligible), "tier": tier, "why": why})
        if eligible:
            b2 = _job(name, smi[name])
            b2["constraint"] = pocket([(2, ser)] + extra)
            jobs.append(b2)
    OUT.mkdir(parents=True, exist_ok=True)
    pj = OUT / "px_stage2_B2.json"
    pj.write_text(json.dumps(jobs, indent=1), encoding="utf-8")
    back = json.loads(pj.read_text(encoding="utf-8"))
    if len(back) != len(jobs):
        raise SystemExit("ABORT: %s round-tripped %d of %d" % (pj, len(back), len(jobs)))
    for o, b in zip(jobs, back):
        if o["sequences"][2]["ligand"]["ligand"] != b["sequences"][2]["ligand"]["ligand"]:
            raise SystemExit("ABORT: SMILES changed on round trip %s" % o["name"])
    # B0 = the SAME jobs with the constraint block removed: the null for the constraint
    # model on these compounds, run as a wiring control only (PREREG section 3). It is
    # derived from the B2 jobs so the two can differ in nothing else.
    b0 = [{k: v for k, v in j.items() if k != "constraint"} for j in jobs]
    p0 = OUT / "px_stage2_B0.json"
    p0.write_text(json.dumps(b0, indent=1), encoding="utf-8")
    back0 = json.loads(p0.read_text(encoding="utf-8"))
    if len(back0) != len(jobs) or any(
            {k: v for k, v in o.items() if k != "constraint"} != b
            for o, b in zip(jobs, back0)):
        raise SystemExit("ABORT: B0 control differs from B2 in more than the constraint")
    pc = OUT / "px_stage2_targets.csv"
    with open(pc, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    n_el = sum(r["eligible"] for r in rows)
    n_t1 = sum(1 for r in rows if r["tier"] == "T1")
    n_t2 = sum(1 for r in rows if r["tier"] == "T2")
    print("targets %d  eligible %d  (no analogue residue %d, low frac %d)"
          % (len(rows), n_el,
             sum(1 for r in rows if r["n_extra"] == 0),
             sum(1 for r in rows if r["n_extra"] > 0 and not r["eligible"])))
    print("tiers: T1 (shipped d_core >= %.1f) %d, T2 ([%.1f, %.1f)) %d"
          % (TIER1_CUT, n_t1, CONDEMNED, TIER1_CUT, n_t2))
    print("wrote %s (%d jobs) and %s" % (pj, len(jobs), pc))
    # the filed counts (PREREG_px_b2_group_swap.md): a changed instrument or
    # archive must stop here, not slip a different set into the run
    if (len(rows), n_el, n_t1, n_t2) != (52, 33, 21, 12):
        raise SystemExit("ABORT: derived (targets, eligible, T1, T2) = %s but the "
                         "prereg files (52, 33, 21, 12)"
                         % ((len(rows), n_el, n_t1, n_t2),))
    return 0


def main() -> int:
    ap = argparse.ArgumentParser()
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--selftest", type=int, metavar="N")
    g.add_argument("--blinded", action="store_true")
    a = ap.parse_args()
    return selftest(a.selftest) if a.selftest else blinded()


if __name__ == "__main__":
    sys.exit(main())
