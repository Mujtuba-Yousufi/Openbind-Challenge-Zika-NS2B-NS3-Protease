"""Repair the 10 off-site poses. Reference-weighted choice, recomputed, no trust.

Pre-registered in `data/cofold_prod/PREDICTION_offsite_pocket.md`.

The shipped poses for these 10 sit 18.8-23.0 A from the catalytic Ser OG while
the 150 references top out at 9.69 A. Since centroid displacement is bounded by
RMSD, BiSyRMSD < 1.5 A requires |d_cat_pred - d_cat_ref| < 1.5 A, so all ten are
certain failures -- a PROVEN zero, not an estimated one. That is what licenses
swapping without a significance test, and it is why a replacement only has to
be possible rather than better.

The declared criterion is a REFERENCE-derived weight, never a success rate:

    w(pose) = |{ r in 150 refs : |ref_d_cat(r) - d_cat(pose)| < 1.5 }| / 150

the fraction of known references whose true centroid distance is close enough to
this pose's for a sub-1.5 A RMSD to be possible at all. Largest w wins, ties on
confidence. w = 0 is proven dead. If nothing beats w = 0, the shipped pose is
KEPT -- swapping one certain failure for another is noise and costs a pb18 pass
for nothing.

Candidates: the shipped pose, every template-free sample, every potentials
sample, every pocket-conditioned sample. d_cat is recomputed from the
structures in all cases.

Audits, every one a hard failure:
  * the pose replaced has w = 0 and the pose written has w > 0
  * the pose written has d_cat >= the reference minimum (not jammed on the Ser)
  * the receptor is intact: Ser OG - His NE2 in [2.5, 4.0] A
  * exactly the intended files changed; every other submission file identical

Usage:
  python scripts/offsite_pocket_apply.py [--write]
"""
from __future__ import annotations

import argparse
import collections
import csv
import hashlib
import json
import pathlib
import shutil
import sys
import tempfile

import gemmi
import numpy as np
import yaml

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from offsite_repair_scope import POOLS, RUNS, d_cat  # noqa: E402

PROJECT = pathlib.Path(__file__).resolve().parent.parent
D = PROJECT / "data/cofold_prod"
SUB = D / "submission"
SELECTED = D / "selected_poses.csv"
AUDIT = D / "site_audit_all400.csv"
REFD = D / "ref_dcat.csv"
POCKET = pathlib.Path("<WINHOME>/boltz_pocket/out/boltz_results_inputs/"
                      "predictions")
POCKET_IN = pathlib.Path("<WINHOME>/boltz_pocket/inputs")
D_CAT_OFF = 12.0
RMSD_BUDGET = 1.5
# max catalytic-Ser-OG displacement after the binding-site superposition,
# MEASURED over 149 bench entries by scripts/dcat_bound_slack.py (median 0.27)
SER_SLACK = 0.64
MOTIF, MOTIF_OFF = "GTSGSP", 2


def md5(p: pathlib.Path) -> str:
    return hashlib.md5(p.read_bytes()).hexdigest()


def triad_ok(pdb: pathlib.Path):
    """Ser OG - His NE2 distance, located by motif. None if unlocatable."""
    st = gemmi.read_structure(str(pdb))
    st.remove_waters()
    st.remove_hydrogens()
    for chain in st[0]:
        res = list(chain)
        seq = gemmi.one_letter_code([r.name for r in res])
        if MOTIF not in seq:
            continue
        i = seq.index(MOTIF) + MOTIF_OFF
        ser, his = res[i], res[i - (136 - 52)]
        if ser.name != "SER" or his.name != "HIS":
            return None
        a = next((x for x in ser if x.name == "OG"), None)
        b = next((x for x in his if x.name == "NE2"), None)
        if a is None or b is None:
            return None
        return float(np.linalg.norm(
            np.array([a.pos.x, a.pos.y, a.pos.z])
            - np.array([b.pos.x, b.pos.y, b.pos.z])))
    return None


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--write", action="store_true")
    args = ap.parse_args()

    refs = [float(r["ref_d_cat"]) for r in
            csv.DictReader(open(REFD, encoding="utf-8"))]
    rmin, rmax = min(refs), max(refs)
    print(f"references: {len(refs)}   d_cat {rmin:.2f}-{rmax:.2f} A")
    print(f"proven-dead threshold: d_cat > "
          f"{rmax + RMSD_BUDGET + SER_SLACK:.2f} A cannot reach BiSyRMSD < "
          f"{RMSD_BUDGET} A   (R_max {rmax:.2f} + budget {RMSD_BUDGET} + "
          f"measured Ser OG slack {SER_SLACK})\n")

    def w(d: float) -> float:
        return sum(1 for r in refs if abs(r - d) < RMSD_BUDGET) / len(refs)

    audit = {r["name"]: r for r in
             csv.DictReader(open(AUDIT, encoding="utf-8"))}
    sel = list(csv.DictReader(open(SELECTED, encoding="utf-8")))
    by_name = {r["name"]: r for r in sel}
    targets = sorted(n for n, r in audit.items()
                     if float(r["d_cat"]) > D_CAT_OFF)
    print(f"off-site targets: {len(targets)}")

    pools: dict[str, dict[str, list[dict]]] = {}
    for run, fname in POOLS.items():
        by: dict[str, list[dict]] = collections.defaultdict(list)
        for r in csv.DictReader(open(D / fname, encoding="utf-8")):
            by[r["name"]].append(r)
        pools[run] = by

    roots = dict(RUNS)
    if POCKET.is_dir():
        roots["pocket"] = POCKET
        npk = len([p for p in POCKET.iterdir() if p.is_dir()])
        print(f"pocket run: {npk} prediction dirs at {POCKET}")
        if npk != len(targets):
            print(f"ABORT: pocket run has {npk} dirs for {len(targets)} "
                  f"targets -- boltz exits 0 while skipping records",
                  file=sys.stderr)
            return 1
    else:
        print(f"NOTE: no pocket run at {POCKET}; pool candidates only")

    # ------- PoseBusters on the pocket poses, for the pb18 accounting -------
    pbp: dict[tuple[str, int], int] = {}
    pbp22: dict[tuple[str, int], int] = {}
    if "pocket" in roots:
        from posebusters import PoseBusters
        from score_submission import (IDENTITY_CHECKS, PB_EXCLUDE_SUBSTR,
                                      ligand_mol, split_complex)
        from rdkit import Chem, RDLogger
        from rdkit.Chem import AllChem
        RDLogger.DisableLog("rdApp.*")
        buster = PoseBusters(config="dock", max_workers=0)
        buster_id = PoseBusters(config="redock", max_workers=0)
        print("running PoseBusters on the pocket poses...")
        with tempfile.TemporaryDirectory() as td:
            tmp = pathlib.Path(td)
            for name in targets:
                doc = yaml.safe_load((POCKET_IN / f"{name}.yaml")
                                     .read_text(encoding="utf-8"))
                smi = next(s["ligand"]["smiles"] for s in doc["sequences"]
                           if "ligand" in s)
                # pb22's identity reference is an ETKDG embedding of the given
                # SMILES, exactly as pb_pool.py / bench_pb_pool.py do it
                ref_mol = Chem.AddHs(Chem.MolFromSmiles(smi))
                have_ref = AllChem.EmbedMolecule(
                    ref_mol, randomSeed=0xC0FFEE) == 0
                if have_ref:
                    ref_mol = Chem.RemoveAllHs(ref_mol)
                for pdb in sorted((POCKET / name)
                                  .glob(f"{name}_model_*.pdb")):
                    k = int(pdb.stem.split("_model_")[1])
                    try:
                        prot_p, lig_p = split_complex(pdb, tmp)
                        mol, _ = ligand_mol(lig_p, smi)
                        if mol is None:
                            continue
                        row = buster.bust([mol], None,
                                          str(prot_p)).iloc[0].to_dict()
                        base = [c for c in row if c not in IDENTITY_CHECKS
                                and PB_EXCLUDE_SUBSTR not in c.lower()]
                        pbp[(name, k)] = int(all(bool(row[c]) for c in base))
                        if have_ref:
                            idrow = buster_id.bust(
                                [mol], ref_mol, str(prot_p)).iloc[0].to_dict()
                            allc = [c for c in idrow
                                    if PB_EXCLUDE_SUBSTR not in c.lower()]
                            pbp22[(name, k)] = int(
                                all(bool(idrow[c]) for c in allc))
                    except Exception as e:                    # noqa: BLE001
                        print(f"  {name} s{k}: PB failed: {e}")
        print(f"  {sum(pbp.values())}/{len(pbp)} pocket poses pass pb18\n")

    # ------------------------- enumerate candidates -------------------------
    picks, rows = {}, []
    for name in targets:
        cands = []
        for run, root in roots.items():
            qd = root / name
            if not qd.is_dir():
                continue
            for pdb in sorted(qd.glob(f"{name}_model_*.pdb")):
                k = int(pdb.stem.split("_model_")[1])
                dc = d_cat(pdb)
                if dc is None:
                    continue
                cj = qd / f"confidence_{name}_model_{k}.json"
                conf = (json.loads(cj.read_text()).get("confidence_score", 0.0)
                        if cj.exists() else 0.0)
                if run == "pocket":
                    p18, p22 = pbp.get((name, k), ""), pbp22.get((name, k), "")
                else:
                    pr = next((r for r in pools[run].get(name, [])
                               if int(r["sample"]) == k), {})
                    p18, p22 = pr.get("pb18", ""), pr.get("pb22", "")
                cands.append({"run": run, "sample": k, "d_cat": dc,
                              "confidence": float(conf), "pb18": p18,
                              "pb22": p22, "w": w(dc), "pdb": pdb})
        shipped_w = w(float(audit[name]["d_cat"]))
        live = [c for c in cands if c["w"] > 0]
        best = (max(live, key=lambda c: (c["w"], c["confidence"]))
                if live else None)
        print(f"{name}: shipped {float(audit[name]['d_cat']):5.2f} A "
              f"(w={shipped_w:.3f})   {len(cands)} candidates, "
              f"{len(live)} with w>0")
        for c in sorted(cands, key=lambda c: -c["w"])[:4]:
            mark = " <-- PICK" if best is not None and c is best else ""
            print(f"    {c['run']:14} s{c['sample']}  d_cat {c['d_cat']:5.2f}  "
                  f"w {c['w']:.3f}  conf {c['confidence']:.4f}  "
                  f"pb18 {c['pb18']}{mark}")
        if best is None:
            print("    -> KEEP shipped (nothing with w>0 exists)")
        else:
            picks[name] = best
        rows.append({
            "name": name, "shipped_d_cat": audit[name]["d_cat"],
            "shipped_w": round(shipped_w, 4), "n_cand": len(cands),
            "n_live": len(live),
            "pick_run": best["run"] if best else "",
            "pick_sample": best["sample"] if best else "",
            "pick_d_cat": round(best["d_cat"], 2) if best else "",
            "pick_w": round(best["w"], 4) if best else "",
            "pick_conf": round(best["confidence"], 4) if best else "",
            "pick_pb18": best["pb18"] if best else "",
            "pick_pb22": best["pb22"] if best else "",
        })

    with open(D / "offsite_pocket_picks.csv", "w", newline="",
              encoding="utf-8") as fh:
        wr = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        wr.writeheader()
        wr.writerows(rows)
    print(f"\nrepairable: {len(picks)}/{len(targets)}")

    # ----------------------------- pre-write audits -----------------------
    fail = []
    for name, c in picks.items():
        if w(float(audit[name]["d_cat"])) > 0:
            fail.append(f"{name}: the pose being replaced is not proven dead")
        if c["w"] <= 0:
            fail.append(f"{name}: chosen pose has w = 0")
        if c["d_cat"] < rmin:
            fail.append(f"{name}: chosen d_cat {c['d_cat']:.2f} < reference "
                        f"minimum {rmin:.2f} -- ligand jammed on the serine")
        t = triad_ok(c["pdb"])
        if t is None or not 2.5 <= t <= 4.0:
            fail.append(f"{name}: receptor triad Ser OG-His NE2 = {t} A")
    if fail:
        print("ABORT:", file=sys.stderr)
        for f in fail:
            print(f"  {f}", file=sys.stderr)
        return 1
    print("pre-write audits pass: every swap replaces a proven-dead pose with "
          "a geometrically possible one, receptor intact")

    base18 = sum(int(r["pb18"]) for r in sel)
    d18 = sum((int(c["pb18"]) if c["pb18"] != "" else 0) for c in picks.values()) \
        - sum(int(by_name[n]["pb18"]) for n in picks)
    print(f"\npb18 {base18}/{len(sel)} -> {base18 + d18}/{len(sel)}  "
          f"({100*(base18+d18)/len(sel):.1f} %)   delta {d18:+d}")
    print(f"off-site poses {len(targets)} -> {len(targets) - len(picks)}")
    if d18 < -10:
        print("ABORT: pb18 cost exceeds the 10 declared in the "
              "pre-registration", file=sys.stderr)
        return 1

    if not args.write:
        print("\n(dry run -- pass --write to overwrite the submission PDBs)")
        return 0

    pre = {p.name: md5(p) for p in sorted(SUB.glob("*.pdb"))}
    for name, c in picks.items():
        shutil.copyfile(c["pdb"], SUB / f"{name}.pdb")
    post = {p.name: md5(p) for p in sorted(SUB.glob("*.pdb"))}
    changed = {k for k in post if pre.get(k) != post[k]}
    expect = {f"{k}.pdb" for k in picks}
    print(f"\nwrote {len(picks)}; files changed {len(changed)}, "
          f"expected {len(expect)}")
    if changed != expect or set(pre) != set(post):
        print(f"ABORT: unexpected change set {sorted(changed ^ expect)[:10]}",
              file=sys.stderr)
        return 1
    print(f"  the other {len(pre) - len(expect)} files are byte-identical")

    for name, c in picks.items():
        by_name[name].update({
            "sample": c["sample"], "confidence": round(c["confidence"], 4),
            "pb18": c["pb18"], "pb22": c["pb22"],
            "source": c["run"],
            "why": f"off-site repair: {float(audit[name]['d_cat']):.1f} A "
                   f"(w=0, proven dead) -> {c['d_cat']:.1f} A "
                   f"(w={c['w']:.3f}), {c['run']} sample {c['sample']}",
        })
    cols = ["name", "sample", "confidence", "pb18", "pb22", "source", "why"]
    with open(SELECTED, "w", newline="", encoding="utf-8") as fh:
        wr = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore")
        wr.writeheader()
        wr.writerows(sel)
    print(f"selection table updated: {SELECTED}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
