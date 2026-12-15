"""Stereo-gated medoid selection over a MULTI-SEED Protenix pool.

Pre-registered in data/cofold_prod/PREREG_multiseed_protenix.md. The rule is
a competing team's, not an invention of ours (PLAN.md Finding 175): among the samples
whose stereochemistry is correct and which pass the admissibility gate, take
"the sample around which most other samples cluster".

  1. STEREO     CIP codes read off the coordinates match the reference SMILES.
  2. SUPPORT    for each candidate, the number of ALL pool samples within
                --support-rms of it, after pocket-CA superposition. Support is
                counted over the whole pool; candidacy is restricted to the
                stereo-correct samples.
  3. GATE       candidates are walked in descending support (tie-break: lower
                mean RMSD to the pool) and the FIRST one that passes
                `pb22` and `d_cat <= 11.83` is selected.
  4. FALLBACK   a compound with no passing candidate keeps whatever the live
                archive ships, so the new archive can only differ where a
                stereo-correct admissible pose exists and local pb22 cannot
                fall below the live 400/400.

Two things this script is careful about:

⭐ Superposition is used ONLY to compare poses. The file that ships is the
candidate's own complex, byte-for-byte as the engine wrote it -- protein and
ligand in one self-consistent frame. Writing superposed coordinates would move
the receptor out of the frame its own ligand was generated in.

⭐ The gate runs in ROUNDS, not per candidate: every unresolved compound stages
its current candidate into one directory, the project's own gate runs once over
all of them, passes are resolved and failures advance to their next candidate.
That is a handful of 400-complex PoseBusters runs instead of thousands of
single ones, and it uses `stereo_gate.py` unchanged
(see [[comparison-needs-one-instrument]]).

Usage:
  python scripts/px_multiseed_select.py \
      --pool <WINHOME>/px_prod/pdb400 --pool <WINHOME>/px_prod/pdb400s2 \
      --live data/cofold_prod/submission_186 \
      --out data/cofold_prod/submission_multiseed \
      --report data/cofold_prod/multiseed_select.csv
"""
from __future__ import annotations

import argparse
import csv
import io
import pathlib
import shutil
import statistics
import subprocess
import sys

import numpy as np
from rdkit import Chem, RDLogger

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from pose_spread import kabsch, parse  # noqa: E402
from site_audit_all400 import catalytic_atoms, load  # noqa: E402
from stereo_rebuild import ref_cips, split_lig  # noqa: E402

RDLogger.DisableLog("rdApp.*")
PROJECT = pathlib.Path(__file__).resolve().parent.parent
PY = sys.executable
DCAT_CUT = 11.83
MAX_ROUNDS = 8


def samples(pool: pathlib.Path, name: str):
    """The sample complexes of one compound, sorted, as written by px_to_pdb."""
    d = pool / name
    if not d.is_dir():
        return []
    return sorted(d.glob("%s_sample_*_model.pdb" % name))


def d_cat(pdb: pathlib.Path):
    lig, _, bres = load(pdb)
    cat, _ = catalytic_atoms(bres)
    if cat is None or lig.size == 0:
        return None
    og, _ = cat["ser"]
    return float(np.linalg.norm(lig.mean(axis=0) - og))


def stereo_ok(pdb: pathlib.Path, tmpl, ref):
    """CIP codes off the coordinates, compared with the reference SMILES."""
    if not ref:
        return True          # nothing chiral to get wrong
    pose, _ = split_lig(pdb, tmpl)
    if pose is None:
        return False
    Chem.AssignStereochemistryFrom3D(pose)
    got = dict(Chem.FindMolChiralCenters(
        pose, force=True, includeUnassigned=True,
        useLegacyImplementation=False))
    return got == ref


def pool_geometry(paths):
    """Pairwise ligand RMSDs after CA superposition onto paths[0]'s frame."""
    ca0, n0, lig0 = parse(paths[0])
    ligs, keep = [lig0], [paths[0]]
    for p in paths[1:]:
        ca, n, lig = parse(p)
        if n != n0 or ca.shape != ca0.shape:
            continue          # cannot be paired by name; drop it loudly below
        R, t = kabsch(ca, ca0)
        ligs.append(lig @ R.T + t)
        keep.append(p)
    L = np.stack(ligs)
    n = len(L)
    D = np.zeros((n, n))
    for i in range(n):
        d = np.sqrt(np.mean(np.sum((L - L[i]) ** 2, axis=2), axis=1))
        D[i] = d
    return keep, D


def gate_round(stage: pathlib.Path, work: pathlib.Path, tag: str):
    """Run the project's own pb18/pb22 gate over a staged directory."""
    out = work / ("gate_%s.csv" % tag)
    r = subprocess.run(
        [PY, str(PROJECT / "scripts/stereo_gate.py"),
         "--dir", str(stage), "--out", str(out)],
        capture_output=True, text=True)
    if not out.is_file():
        print(r.stdout[-2000:] + r.stderr[-2000:])
        raise SystemExit("gate produced no table for round %s" % tag)
    return {row["name"]: row for row in csv.DictReader(
        io.open(out, encoding="utf-8"))}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--pool", action="append", required=True,
                    help="a converted per-sample pose tree; repeat per seed")
    ap.add_argument("--live", required=True, help="the live archive directory")
    ap.add_argument("--out", required=True)
    ap.add_argument("--report", required=True)
    ap.add_argument("--support-rms", type=float, default=2.0)
    ap.add_argument("--expect-samples", type=int, default=10)
    a = ap.parse_args()

    pools = [pathlib.Path(p) for p in a.pool]
    live = pathlib.Path(a.live)
    out = pathlib.Path(a.out)
    work = PROJECT / "data/cofold_prod/multiseed_work"
    stage = work / "stage"
    out.mkdir(parents=True, exist_ok=True)
    work.mkdir(parents=True, exist_ok=True)

    smiles = {r["Molecule_Name"]: r["SMILES"] for r in csv.DictReader(
        io.open(PROJECT / "data/test_blinded.csv", encoding="utf-8"))}
    names = sorted(smiles)
    assert len(names) == 400, len(names)

    # ---- phase 1: geometry + stereo, pure CPU, no PoseBusters ----
    cands, rows, dropped = {}, {}, []
    for name in names:
        paths = []
        for pool in pools:
            s = samples(pool, name)
            if len(s) != a.expect_samples:
                dropped.append("%s %s has %d samples" % (name, pool.name, len(s)))
            paths.extend(s)
        if not paths:
            rows[name] = {"name": name, "n_pool": 0, "n_stereo": 0,
                          "support": "", "mean_rms": "", "source": "live",
                          "why": "no pool samples"}
            continue

        keep, D = pool_geometry(paths)
        if len(keep) != len(paths):
            dropped.append("%s dropped %d samples (atom names or CA count differ)"
                           % (name, len(paths) - len(keep)))
        tmpl, ref = ref_cips(smiles[name])
        ok = [i for i, p in enumerate(keep) if stereo_ok(p, tmpl, ref)]
        support = [(int(np.sum(D[i] <= a.support_rms)), -float(np.mean(D[i])), i)
                   for i in ok]
        support.sort(reverse=True)
        cands[name] = [(keep[i], s, -m) for s, m, i in support]
        rows[name] = {"name": name, "n_pool": len(keep), "n_stereo": len(ok),
                      "support": support[0][0] if support else "",
                      "mean_rms": round(-support[0][1], 3) if support else "",
                      "source": "", "why": ""}

    print("phase 1: %d compounds with >=1 stereo-correct candidate"
          % sum(1 for n in cands if cands[n]))
    for d in dropped[:10]:
        print("  WARN %s" % d)
    print("  (%d warnings)" % len(dropped))

    # ---- phase 2: gate in rounds ----
    chosen, cursor = {}, {n: 0 for n in cands}
    for rnd in range(MAX_ROUNDS):
        todo = [n for n in cands
                if n not in chosen and cursor[n] < len(cands[n])]
        if not todo:
            break
        if stage.is_dir():
            shutil.rmtree(stage)
        stage.mkdir(parents=True)
        staged = {}
        for n in todo:
            src = cands[n][cursor[n]][0]
            shutil.copyfile(src, stage / ("%s.pdb" % n))
            staged[n] = src
        gate = gate_round(stage, work, "r%d" % rnd)
        npass = 0
        for n in todo:
            g = gate.get(n, {})
            dc = d_cat(stage / ("%s.pdb" % n))
            if str(g.get("pb22")) == "1" and dc is not None and dc <= DCAT_CUT:
                chosen[n] = (staged[n], dc)
                npass += 1
            else:
                cursor[n] += 1
        print("round %d: staged %4d  passed %4d  cumulative %d"
              % (rnd, len(todo), npass, len(chosen)))

    # ---- assemble ----
    changed, kept = 0, 0
    for name in names:
        dst = out / ("%s.pdb" % name)
        if name in chosen:
            src, dc = chosen[name]
            shutil.copyfile(src, dst)
            rows[name]["source"] = src.parent.parent.name
            rows[name]["d_cat"] = round(dc, 3)
        else:
            shutil.copyfile(live / ("%s.pdb" % name), dst)
            rows[name]["source"] = "live"
            rows[name]["why"] = rows[name]["why"] or "no candidate passed"
        if dst.read_bytes() == (live / ("%s.pdb" % name)).read_bytes():
            kept += 1
        else:
            changed += 1

    with io.open(a.report, "w", encoding="utf-8", newline="") as fh:
        cols = ["name", "n_pool", "n_stereo", "support", "mean_rms",
                "d_cat", "source", "why"]
        w = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows[n] for n in names)

    print()
    print("CHANGE SET: %d of 400 files differ from the live archive "
          "(%d byte-identical)" % (changed, kept))
    print("  Stage 3 stop rule: submit only if this is >= 10")
    print("-> %s" % out)
    print("-> %s" % a.report)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
