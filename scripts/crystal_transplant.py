"""Transplant onto the crystal, but ONLY where the crystal says we are wrong.

`data/cofold_prod/PREREG_crystal_gated_transplant.md` fixes the rule. In short:

  TRIGGER   d_core >= 3.0 A at frac >= 0.6 in crystal_core_submission_186.csv
            -- an EXPERIMENTAL structure says our shipped core is misplaced
  BUILD     graft the compound's core onto its aligned crystal template ligand,
            in our frame, keeping OUR receptor
  ACCEPT    admissibility + an independent check that is NOT the crystal

⛔⛔ **`d_core` cannot be the acceptance test in this arm.** The pose is built
by fitting onto the crystal core, so scoring agreement with that same core is
circular and passes by construction. The independent check is **series
consistency** against congeneric partners inside the 400 -- the exact role
reversal of the series arm, where the crystal was the independent judge
([[series-consensus-is-an-outlier-detector]]). Each signal is non-circular for
the other's donor source, which is the only reason either is worth reading.

⭐ Why this is not the closed §8w transplant arm: that one routed on "is there a
big shared core?" and found 88.4 % of poses already agreed, leaving ~4
compounds. It never asked whether our pose DISAGREES with experiment, because
no instrument existed. This routes on exactly that, so it addresses §8w's
complement.

Three pre-registered strata are reported separately:

  A  admissible and series consistency does not worsen by > 0.5 A     -> ship
  B  admissible, NO series partner to check, frac >= 0.8              -> ship
  C  admissible but series consistency worsens by > 0.5 A             -> keep

Usage:
  .venv/Scripts/python.exe scripts/crystal_transplant.py
  .venv/Scripts/python.exe scripts/crystal_transplant.py --d-trig 3.0 --frac 0.6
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

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import crystal_core_check as CC  # noqa: E402
import mcs_pairing as MP  # noqa: E402
import series_reconstruct as SR  # noqa: E402
import transplant as tp  # noqa: E402
from build_template_library import apply_rt  # noqa: E402
from pose_spread import kabsch  # noqa: E402

RDLogger.DisableLog("rdApp.*")
PROJECT = pathlib.Path(__file__).resolve().parent.parent
SHIPPED = PROJECT / "data/cofold_prod/submission_186"


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--d-trig", type=float, default=3.0)
    ap.add_argument("--frac", type=float, default=0.6)
    ap.add_argument("--check-frac", type=float, default=0.5,
                    help="partner coverage used for the consistency CHECK")
    ap.add_argument("--b-frac", type=float, default=0.8,
                    help="coverage required for stratum B (no check available)")
    ap.add_argument("--graph", default="data/cofold_prod/series_graph.csv")
    ap.add_argument("--out-json",
                    default="data/cofold_prod/crystal_transplant.json")
    ap.add_argument("--out-csv",
                    default="data/cofold_prod/crystal_transplant.csv")
    a = ap.parse_args()

    smiles = SR.load_smiles()
    tmpl = CC.load_templates()

    trig = []
    for r in csv.DictReader(io.open(
            PROJECT / "data/cofold_prod/crystal_core_submission_186.csv",
            encoding="utf-8")):
        if (r["status"] == "ok" and float(r["d_core"]) >= a.d_trig
                and float(r["frac_measured"]) >= a.frac):
            trig.append((float(r["d_core"]), float(r["frac_measured"]),
                         r["name"], r["template"]))
    trig.sort(reverse=True)
    print("TRIGGER: d_core >= %.1f A at frac >= %.1f -> %d compounds"
          % (a.d_trig, a.frac, len(trig)))

    # partners for the consistency CHECK (any partner, support not required)
    adj: dict[str, list[str]] = {}
    for e in csv.DictReader(io.open(PROJECT / a.graph, encoding="utf-8")):
        for me, other, frac in ((e["a"], e["b"], float(e["frac_a"])),
                                (e["b"], e["a"], float(e["frac_b"]))):
            if frac >= a.check_frac:
                adj.setdefault(me, []).append(other)

    rows, records = [], []
    for k, (d_core, fr, name, key) in enumerate(trig, 1):
        row = {"name": name, "template": key, "d_core_before": d_core,
               "frac": fr, "status": ""}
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
        R, t, fit, _npair, _m, _ident = join
        row["fit_rmsd"] = round(fit, 3)

        # the crystal ligand, moved into OUR frame -> the core donor
        donor = Chem.Mol(tm)
        conf = donor.GetConformer()
        P = apply_rt(conf.GetPositions(), R, t)
        for i in range(donor.GetNumAtoms()):
            conf.SetAtomPosition(i, [float(v) for v in P[i]])

        prot = tp.receptor_cloud(ours)
        g = tp.graft(smiles[name], donor, prot)
        if not g["ok"]:
            row["status"] = "graft_" + g["why"]
            rows.append(row)
            continue
        row.update({"n_mcs": g["n_mcs"], "n_tied": g["n_tied"],
                    "core_rmsd": g["core_rmsd"], "n_clash": g["n_clash"]})

        t_tmpl, t_pose = SR.lig_mol(name, smiles[name])
        if t_pose is None:
            row["status"] = "pose_unreadable"
            rows.append(row)
            continue
        moved, _n = SR.core_rmsd(g["mol"], t_pose)
        row["moved"] = None if moved is None else round(moved, 3)

        # --- the INDEPENDENT check: series consistency, before vs after ------
        ca_t = SR.frame_of(name)
        ev = []
        for o in dict.fromkeys(adj.get(name, [])):
            if o == name:
                continue
            try:
                _tm2, p = SR.lig_mol(o, smiles[o])
                if p is None:
                    continue
                Ro, to = kabsch(SR.frame_of(o), ca_t)
                ev.append((o, SR.transform(p, Ro, to)))
            except Exception:  # noqa: BLE001
                continue
        if ev:
            cache = {nm: SR.core_corr(t_pose, pose) for nm, pose in ev}
            before, n_ev = SR.consistency(t_pose, ev, cache)
            after, _ = SR.consistency(g["mol"], ev, cache)
        else:
            before = after = None
            n_ev = 0
        row.update({"n_eval": n_ev,
                    "cons_before": None if before is None else round(before, 3),
                    "cons_after": None if after is None else round(after, 3),
                    "cons_delta": None if (before is None or after is None)
                    else round(after - before, 3)})

        if row["cons_delta"] is None:
            row["stratum"] = "B" if fr >= a.b_frac else "none"
        elif row["cons_delta"] <= 0.5:
            row["stratum"] = "A"
        else:
            row["stratum"] = "C"
        row["status"] = "built"

        match = t_pose.GetSubstructMatch(t_tmpl)
        if len(match) != g["mol"].GetNumAtoms():
            row["status"] = "no_write_match"
            rows.append(row)
            continue
        rows.append(row)
        records.append({
            "name": name, "source": str(ours),
            "sdf": Chem.MolToMolBlock(g["mol"]),
            "match": list(match),
            "rmsd": row["moved"] or 0.0,
            "method": "crystal_transplant_%s" % key,
            "template": key, "stratum": row["stratum"],
            "d_core_before": d_core, "frac": fr,
            "cons_before": row["cons_before"],
            "cons_after": row["cons_after"],
            "cons_delta": row["cons_delta"]})
        print("  [%2d/%d] %-22s %-14s d_core %6.2f frac %.2f  moved %6s  "
              "cons %s->%s  stratum %s"
              % (k, len(trig), name, key, d_core, fr, row["moved"],
                 row["cons_before"], row["cons_after"], row["stratum"]))

    keys = ["name", "template", "status", "stratum", "d_core_before", "frac",
            "fit_rmsd", "n_mcs", "n_tied", "core_rmsd", "n_clash", "moved",
            "n_eval", "cons_before", "cons_after", "cons_delta"]
    with io.open(PROJECT / a.out_csv, "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=keys, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    io.open(PROJECT / a.out_json, "w", encoding="utf-8").write(
        json.dumps(records, indent=1))

    print()
    built = [r for r in rows if r["status"] == "built"]
    print("triggered %d, built %d" % (len(rows), len(built)))
    for st in sorted({r["status"] for r in rows} - {"built"}):
        print("  %-20s %d" % (st, sum(1 for r in rows if r["status"] == st)))
    for s in ("A", "B", "C", "none"):
        S = [r for r in built if r.get("stratum") == s]
        if not S:
            continue
        mv = sorted(r["moved"] for r in S if r.get("moved") is not None)
        print("  stratum %-4s %2d  displacement median %s"
              % (s, len(S), "%.2f A" % statistics.median(mv) if mv else "-"))
    ship = [r for r in built if r.get("stratum") in ("A", "B")]
    print()
    print("CANDIDATES TO SHIP (A u B): %d  (stop rule: >= 10)" % len(ship))
    print("-> %s / %s" % (a.out_json, a.out_csv))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
