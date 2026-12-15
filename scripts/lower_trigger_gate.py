"""sec 8at: gate the never-gated transplants (group A) and the lower trigger (group B).

PREREG_lower_trigger.md. The two groups are built, relieved and gated through
ONE code path and reported SEPARATELY -- pooling them would let group A's
conversions launder group B's risk, and they rest on opposite evidence.

  group A  11 compounds no rule ever gated: stratum C outside sec 8ap's
           `n_clash == 0 AND frac >= 0.70` rule, plus stratum `none`, where the
           consistency check had 0 partners and so never RAN. Poses already
           exist in `crystal_transplant.json`; nothing is rebuilt.
  group B  13 compounds at `2.0 <= d_core < 3.0 A`, frac >= 0.6, untreated.
           Admitted only by the resolution rule filed in sec 2 of the prereg:
           `d_core >= s_periph + 1.0`, with s_periph from
           `trigger_resolution.py`.

[*][*][*] `clash_relief.py`'s operator runs on BOTH groups BEFORE pb22 is read.
That is the standing instruction sec 8as produced and the single change that makes
this arm worth running: every transplant arm has lost ~half its builds to
`minimum_distance_to_protein` (sec 8ag 7 of 14, sec 8ar 3 of 5) and relief
recovers half of those. Its ceilings are imported UNCHANGED -- a pose needing
more than MAX_ATOM_DISPL is a new prediction, not a relief. `096` was refused
over 0.004 A and that ceiling does not move for this arm either.

[STOP][STOP] Everything that produces a verdict is INVOKED or IMPORTED, never
retyped: `stereo_gate.py` for pb22, `stratum_c_gate.d_cat` for d_cat,
`stereo_write_pdb.py` for the poses, `graft_embed_rescue.graft_relaxed` for the
cascade, `clash_relief.relieve` for the relief. sec 8ar put three retyped
signatures in one script, each available correct 50 lines away, and one of them
(`PB_EXCLUDE_SUBSTR` iterating the characters of the string 'rmsd') passed all
five compounds.

Usage:
  .venv/Scripts/python.exe scripts/lower_trigger_gate.py
"""
from __future__ import annotations

import argparse
import collections
import csv
import io
import json
import pathlib
import statistics
import subprocess
import sys

import numpy as np
from rdkit import Chem, RDLogger

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import crystal_core_check as CC  # noqa: E402
import series_reconstruct as SR  # noqa: E402
import transplant as tp  # noqa: E402
from build_template_library import apply_rt  # noqa: E402
from clash_relief import (CLASH_ONLY, MAX_ATOM_DISPL, MAX_RMSD,  # noqa: E402
                          cips, protein_atoms, relieve, violations,
                          write_relieved)
from induced_fit_probe import VDW  # noqa: E402
from stereo_write_pdb import read_lig  # noqa: E402
from graft_embed_rescue import graft_relaxed  # noqa: E402
from stratum_c_gate import DCAT_MAX, d_cat  # noqa: E402
from trigger_resolution import automorphisms, sym_rmsd  # noqa: E402
import mcs_pairing as MP  # noqa: E402

RDLogger.DisableLog("rdApp.*")
PROJECT = pathlib.Path(__file__).resolve().parent.parent
CP = PROJECT / "data/cofold_prod"

CORE_MAX = 0.50          # A; filed core-fidelity ceiling (same as sec 8ar)
MARGIN_MIN = 1.0         # A; filed resolution rule: d_core >= s_periph + 1.0
N_SPREAD = 8             # builds per unmeasured compound, same as sec 8at's test

# group A, fixed by rule in the prereg and asserted below
A_EXPECT = ["247", "239", "089", "090", "100",          # stratum C leftovers
            "111", "346", "333", "026", "112", "319"]   # stratum none
B_EXPECT = ["354", "362", "027", "030", "357", "331", "335",
            "045", "244", "087", "025", "137", "147"]


def donor_setup(name: str, key: str, base: pathlib.Path, tmpl, smiles):
    """The sec 8ag/sec 8ar frame join: crystal ligand moved into OUR frame."""
    tm = tmpl.get(key)
    tpdb = CC.ALIGNED / ("%s.pdb" % key.split("_")[0])
    ours = base / ("%s.pdb" % name)
    if tm is None or not tpdb.is_file() or not ours.is_file():
        return None, None, "missing_template"
    join = CC.join_frames(ours, tpdb)
    if join is None:
        return None, None, "fit_failed"
    R, t, _fit, _n, _m, _i = join
    donor = Chem.Mol(tm)
    conf = donor.GetConformer()
    P = apply_rt(conf.GetPositions(), R, t)
    for i in range(donor.GetNumAtoms()):
        conf.SetAtomPosition(i, [float(v) for v in P[i]])
    return donor, tp.receptor_cloud(ours), ""


def measure_spread(qsmi, donor, prot, n: int):
    """s_periph for a compound the OLD cascade could not build.

    Same instrument as `trigger_resolution.py` -- min-over-automorphism RMSD on
    the peripheral heavy atoms, no superposition -- but driven by the sec 8ar
    cascade, which is what will actually build the shipped pose.
    """
    q0 = Chem.RemoveAllHs(Chem.MolFromSmiles(qsmi))
    det = MP.mcs_map_detail(q0, donor)
    if not det["pairs"]:
        return None, None, None, "no_mcs"
    builds = []
    seed0 = tp.RANDOM_SEED
    for b in range(n):
        tp.RANDOM_SEED = seed0 + 100003 * (b + 1)
        try:
            g = graft_relaxed(qsmi, donor, prot)
        except Exception as e:  # noqa: BLE001
            g = {"ok": False, "why": type(e).__name__}
        if g.get("ok"):
            builds.append(g)
    tp.RANDOM_SEED = seed0
    if len(builds) < 2:
        return None, None, len(builds), "cascade built %d" % len(builds)
    mol0 = builds[0]["mol"]
    core = {qi for qi, _ti in det["pairs"]}
    heavy = [i for i in range(mol0.GetNumAtoms())
             if mol0.GetAtomWithIdx(i).GetAtomicNum() > 1]
    sel = np.array([i for i in heavy if i not in core], dtype=int)
    if sel.size == 0:
        return 0.0, 0, len(builds), "no peripheral heavy atoms"
    autos = automorphisms(mol0)
    pos = [g["mol"].GetConformer().GetPositions() for g in builds]
    import itertools
    dp = [sym_rmsd(pos[i], pos[j], autos, sel)
          for i, j in itertools.combinations(range(len(pos)), 2)]
    return statistics.median(dp), int(sel.size), len(builds), ""


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--base", default="data/cofold_prod/submission_relief")
    ap.add_argument("--out", default="data/cofold_prod/lower_trigger_gate.csv")
    ap.add_argument("--reuse-poses", action="store_true",
                    help="gate+relieve the poses already in the work dir; the "
                         "build and the 8-build spread runs are not repeated")
    a = ap.parse_args()
    base = PROJECT / a.base
    work = CP / "lower_trigger_work"
    (work / "pdb").mkdir(parents=True, exist_ok=True)
    if a.reuse_poses:
        # restore the PRE-relief snapshot so a re-run starts from the same
        # geometry every time and relief is never applied twice
        snap = work / "pdb_before"
        assert snap.is_dir(), "no pre-relief snapshot to reuse"
        import shutil
        for q in sorted(snap.glob("*.pdb")):
            shutil.copyfile(q, work / "pdb" / q.name)
        print("REUSE: restored %d pre-relief poses from %s"
              % (len(list(snap.glob("*.pdb"))), snap.name))
        print()
    else:
        # [STOP] never rmtree here: OneDrive locks a fresh directory and rmtree
        # dies with WinError 5. Clear files and reuse, then assert the count.
        for old in (work / "pdb").glob("*.pdb"):
            old.unlink()

    tr = {r["name"]: r for r in csv.DictReader(
        io.open(CP / "crystal_transplant.csv", encoding="utf-8"))}
    res = {r["name"]: r for r in csv.DictReader(
        io.open(CP / "trigger_resolution.csv", encoding="utf-8"))}
    smiles = SR.load_smiles()
    tmpl = CC.load_templates()
    recs, rows = [], []

    # ---------------- GROUP A: no build, the poses already exist ------------
    candA = sorted("blind_challenge_%s" % s for s in A_EXPECT)
    gated = set()
    for f, col in (("stratum_c_gate.csv", "name"),
                   ("graft_rescue_gate.csv", "name"),
                   ("induced_fit_gate.csv", "name"),
                   ("clash_relief.csv", "name")):
        p = CP / f
        if p.is_file():
            gated |= {r[col] for r in csv.DictReader(
                io.open(p, encoding="utf-8"))}
    overlap = sorted(set(candA) & gated)
    assert not overlap, "group A is not ungated: %s" % overlap
    print("GROUP A: %d compounds no rule ever gated (pb22 never read)"
          % len(candA))
    allrec = json.loads(io.open(CP / "crystal_transplant.json",
                                encoding="utf-8").read())
    byname = {r["name"]: r for r in allrec}
    for n in candA:
        r = tr[n]
        rec = dict(byname[n])
        rec["method"] = "lower_trigger_groupA_%s" % r["template"]
        recs.append(rec)
        rows.append({"name": n, "group": "A", "donor": r["template"],
                     "d_core": r["d_core_before"], "frac": r["frac"],
                     "stratum": r["stratum"], "n_clash_build": r["n_clash"],
                     "core_rmsd": r["core_rmsd"], "s_periph": "",
                     "margin": "", "relieved": 0, "displ": "", "rmsd": "",
                     "pb18": 0, "pb22": 0, "d_cat": "", "cip": "",
                     "accepted": 0, "note": ""})
        print("  %-22s %-8s d_core %-8s frac %-6s n_clash %-3s core %s"
              % (n, r["stratum"], r["d_core_before"], r["frac"],
                 r["n_clash"], r["core_rmsd"]))
    print("  [*] n_clash == 0 has been 14/14 predictive of pb22: predicted")
    print("      passers %s; relief candidates %s"
          % (", ".join(n[-3:] for n in candA if tr[n]["n_clash"] == "0"),
             ", ".join(n[-3:] for n in candA
                       if tr[n]["n_clash"] in ("1", "2", "3"))))
    print()

    # ---------------- GROUP B: the lower trigger ----------------------------
    candB = ["blind_challenge_%s" % s for s in B_EXPECT]
    assert sorted(res) == sorted(candB), "group B drifted vs the resolution run"
    print("GROUP B: %d candidates at 2.0-3.0 A; admitted by the FILED rule"
          % len(candB))
    print("  d_core >= s_periph + %.1f A  (PREREG_lower_trigger.md sec 2)" % MARGIN_MIN)
    for n in candB:
        rr = res[n]
        key = rr["donor"]
        d_core = float(rr["d_core"])
        row = {"name": n, "group": "B", "donor": key, "d_core": rr["d_core"],
               "frac": rr["frac"], "stratum": "", "n_clash_build": "",
               "core_rmsd": "", "s_periph": rr["s_periph"],
               "margin": rr["margin"], "relieved": 0, "displ": "", "rmsd": "",
               "pb18": 0, "pb22": 0, "d_cat": "", "cip": "", "accepted": 0,
               "note": ""}
        donor, prot, why = donor_setup(n, key, base, tmpl, smiles)
        if donor is None:
            row["note"] = why
            rows.append(row)
            print("  %-22s SKIP %s" % (n, why))
            continue

        sp = rr["s_periph"]
        if sp == "":
            # the OLD cascade could not build it, so its spread is UNMEASURED.
            # [STOP] the filed rule needs s_periph; it is MEASURED here with the
            # same instrument, driven by the cascade that will build the pose.
            # Admitting on an unmeasured quantity would be the rule in name only.
            print("  %-22s s_periph unmeasured -> measuring with the "
                  "sec 8ar cascade (%d builds)..." % (n, N_SPREAD), flush=True)
            sp_v, n_per, n_ok, note = measure_spread(
                smiles[n], donor, prot, N_SPREAD)
            if sp_v is None:
                row["note"] = "spread unmeasurable: %s" % note
                rows.append(row)
                print("      -> %s" % row["note"])
                continue
            row["s_periph"] = round(sp_v, 3)
            row["margin"] = round(d_core - sp_v, 3)
            row["note"] = "spread measured here (periph %s, builds %s)" % (
                n_per, n_ok)
            print("      -> s_periph %.3f over %d periph atoms, margin %+.3f"
                  % (sp_v, n_per or 0, row["margin"]))
        elif rr["n_periph"] in ("0", ""):
            # frac 1.0: the whole molecule is core, so there is NO embed
            # freedom and the pose is fixed entirely by the crystal.
            # [*] This is the STRONGEST case in group B, not the weakest.
            row["s_periph"] = 0.0
            row["margin"] = round(d_core, 3)
            row["note"] = "rigid crystal placement, 0 peripheral atoms"

        if float(row["margin"]) < MARGIN_MIN:
            row["note"] = ("REJECTED by the filed resolution rule: margin "
                           "%+.3f < %.1f" % (float(row["margin"]), MARGIN_MIN))
            rows.append(row)
            print("  %-22s [STOP] %s" % (n, row["note"]))
            continue

        g = graft_relaxed(smiles[n], donor, prot)
        if not g["ok"]:
            row["note"] = "build failed: %s" % g["why"]
            rows.append(row)
            print("  %-22s BUILD FAILED %s" % (n, g["why"]))
            continue
        row["core_rmsd"] = g["core_rmsd"]
        row["n_clash_build"] = g["n_clash"]
        if g["core_rmsd"] > CORE_MAX:
            row["note"] = "core_rmsd %.3f > %.2f" % (g["core_rmsd"], CORE_MAX)
            rows.append(row)
            print("  %-22s [STOP] %s" % (n, row["note"]))
            continue
        t_tmpl, t_pose = SR.lig_mol(n, smiles[n])
        if t_pose is None:
            row["note"] = "pose_unreadable"
            rows.append(row)
            continue
        moved, _ = SR.core_rmsd(g["mol"], t_pose)
        match = t_pose.GetSubstructMatch(t_tmpl)
        if len(match) != g["mol"].GetNumAtoms():
            row["note"] = "no_write_match"
            rows.append(row)
            print("  %-22s [STOP] no_write_match" % n)
            continue
        recs.append({"name": n, "source": str(base / ("%s.pdb" % n)),
                     "sdf": Chem.MolToMolBlock(g["mol"]),
                     "match": list(match), "rmsd": moved or 0.0,
                     "method": "lower_trigger_groupB_%s" % key,
                     "template": key, "stage": g["stage"],
                     "d_core_before": d_core, "frac": float(rr["frac"])})
        rows.append(row)
        print("  %-22s BUILT stage %d core %.3f n_clash %-3d margin %+.3f"
              % (n, g["stage"], g["core_rmsd"], g["n_clash"],
                 float(row["margin"])))

    if a.reuse_poses:
        prev = {r["name"]: r for r in csv.DictReader(
            io.open(PROJECT / a.out, encoding="utf-8"))}
        for row in rows:
            old_r = prev.get(row["name"])
            if old_r:
                for k in ("core_rmsd", "n_clash_build", "s_periph", "margin"):
                    if not row.get(k) and old_r.get(k):
                        row[k] = old_r[k]
    print()
    print("to write: %d poses (A %d, B %d)"
          % (len(recs), len(candA),
             len(recs) - len(candA)))
    if not recs:
        print("[STOP] nothing to write -- the arm closes here, no slot spent")
        return 1

    # ---------------- write with the VALIDATED writer -----------------------
    cjson = work / "candidates.json"
    if a.reuse_poses:
        written = sorted((work / "pdb").glob("*.pdb"))
        print("reusing %d poses already on disk (no rebuild)" % len(written))
        print()
    else:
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

    def run_gate(d: pathlib.Path, out: pathlib.Path):
        g = subprocess.run(
            [sys.executable, str(PROJECT / "scripts/stereo_gate.py"),
             "--dir", str(d), "--out", str(out)],
            capture_output=True, text=True)
        if not out.is_file():
            print("GATE ERROR: %s" % (g.stdout + g.stderr)[-500:])
            return {}
        return {r["name"]: r for r in csv.DictReader(
            io.open(out, encoding="utf-8"))}

    print("PASS 1 -- pb22 before relief")
    g1 = run_gate(work / "pdb", work / "pb_before.csv")
    if not g1:
        return 1
    p22a = [n for n, r in g1.items() if r["pb22"] == "1"]
    print("  pb22 %d of %d" % (len(p22a), len(g1)))

    # ---------------- RELIEF, before the verdict is taken -------------------
    print()
    print("RELIEF (sec 8as operator, ceilings imported UNCHANGED: displ <= %.2f, "
          "rmsd <= %.2f)" % (MAX_ATOM_DISPL, MAX_RMSD))
    relieved = {}
    for n, r in sorted(g1.items()):
        if r["pb22"] == "1":
            continue
        note = r.get("note", "")
        bad = {c.strip() for c in note.replace("PB18:", "")
               .replace("PB22:", "").split(",") if c.strip()}
        if not bad or not bad <= CLASH_ONLY:
            print("  %-22s not a clash-only failure (%s) -- relief N/A"
                  % (n, ", ".join(sorted(bad)) or "?"))
            continue
        src = work / "pdb" / ("%s.pdb" % n)
        # [STOP][STOP][STOP] This sequence is COPIED from clash_relief.py's own
        # call site, not retyped. The first version of this block retyped it and
        # got four signatures wrong at once -- `read_lig` takes a MOL TEMPLATE
        # not a SMILES string, `protein_atoms` returns (P, ELEMENTS) not radii,
        # `relieve` returns FOUR values (out, hist, dmax, drms), and
        # `MolFromMolFile` on a .pdb returns None. Relief silently never ran on
        # any of the 14 clash failures and the arm reported "relief contributed
        # nothing" -- the exact sec 8ar failure, in the same project, by me.
        tmpl_mol = Chem.MolFromSmiles(smiles[n])
        mol = read_lig(src, tmpl_mol)
        if mol is None:
            print("  %-22s ligand unreadable" % n)
            continue
        P, el = protein_atoms(src)
        rp = np.array([VDW.get(e, 1.70) for e in el])
        cip0 = cips(mol)
        out, hist, displ, rms = relieve(mol, P, rp)
        if out is None:
            print("  %-22s relief produced nothing" % n)
            continue
        nrnd = len(hist)
        pairs_in = hist[0][1] if hist else 0
        worst_in = hist[0][2] if hist else 0.0
        rl = np.array([VDW.get(at.GetSymbol().upper(), 1.70)
                       for at in out.GetAtoms()])
        ii, _jj, _D, _t = violations(
            P, rp, np.array(out.GetConformer().GetPositions()), rl)
        cip1 = cips(out)
        ok = (displ <= MAX_ATOM_DISPL and rms <= MAX_RMSD and cip1 == cip0)
        print("  %-22s pairs_in %-3d worst_def %-7.3f pairs_out %-3d "
              "rounds %-3d displ %.3f rmsd %.3f cip %s -> %s"
              % (n, pairs_in, worst_in, len(ii), nrnd, displ, rms,
                 "same" if cip1 == cip0 else "** CHANGED **",
                 "within ceilings" if ok else "OVER CEILING, rejected"))
        if not ok:
            for row in rows:
                if row["name"] == n:
                    row["displ"], row["rmsd"] = round(displ, 3), round(rms, 3)
                    row["note"] = ("relief over the filed ceiling "
                                   "(displ %.3f)" % displ)
            continue
        if write_relieved(src, out, src):
            relieved[n] = (displ, rms)
            for row in rows:
                if row["name"] == n:
                    row["relieved"] = 1
                    row["displ"], row["rmsd"] = round(displ, 3), round(rms, 3)
    print("  relieved in place: %d" % len(relieved))

    print()
    print("PASS 2 -- pb22 after relief (the AUTHORITATIVE read)")
    g2 = run_gate(work / "pdb", work / "pb_after.csv")
    if not g2:
        return 1

    # ---------------- acceptance, per the filed rule ------------------------
    for row in rows:
        n = row["name"]
        if n not in g2:
            continue
        r = g2[n]
        row["pb18"], row["pb22"] = int(r["pb18"]), int(r["pb22"])
        if not row["note"]:
            row["note"] = r.get("note", "")
        if row["pb22"] != 1:
            continue
        pose = work / "pdb" / ("%s.pdb" % n)
        dc = d_cat(pose)
        row["d_cat"] = "" if dc is None else round(dc, 3)
        cr = row["core_rmsd"]
        core_ok = (cr == "" or float(cr) <= CORE_MAX)
        row["accepted"] = int(dc is not None and dc <= DCAT_MAX and core_ok)
        if dc is not None and dc > DCAT_MAX:
            row["note"] = "d_cat %.3f OUTSIDE %.2f" % (dc, DCAT_MAX)

    with io.open(PROJECT / a.out, "w", encoding="utf-8", newline="") as fh:
        wr = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        wr.writeheader()
        wr.writerows(rows)
    print()
    print("-> %s" % (PROJECT / a.out))

    # ---------------- report the groups SEPARATELY --------------------------
    print()
    for grp in ("A", "B"):
        sub = [r for r in rows if r["group"] == grp]
        built = [r for r in sub if r["name"] in g2]
        acc = [r for r in sub if r["accepted"]]
        rel = [r for r in sub if r["relieved"]]
        print("GROUP %s: %d candidates, %d gated, pb22 %d, relieved %d, "
              "ACCEPTED %d" % (grp, len(sub), len(built),
                               sum(1 for r in built if r["pb22"] == 1),
                               len(rel), len(acc)))
        for r in sorted(sub, key=lambda x: -int(x["accepted"])):
            print("   %-22s pb18 %d pb22 %d d_cat %-8s acc %d  %s"
                  % (r["name"], r["pb18"], r["pb22"], r["d_cat"],
                     r["accepted"], r["note"][:58]))
        print()
    acc_all = [r for r in rows if r["accepted"]]
    print("[STOP] The two groups are NOT pooled into one headline number.")
    print("   total accepted: %d  (A %d, B %d)"
          % (len(acc_all),
             sum(1 for r in acc_all if r["group"] == "A"),
             sum(1 for r in acc_all if r["group"] == "B")))
    print("   relief contributed: %s"
          % (", ".join("%s(%s)" % (r["name"][-3:], r["group"])
                       for r in acc_all if r["relieved"]) or "nothing"))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
