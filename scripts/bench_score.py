"""Score a benchmark arm against the real crystal poses, and compare two arms.

Pre-registered in `data/cofold_prod/PREDICTION_templates.md`.

Primary outcome per query: **challenge success** =
`BiSyRMSD < 1.5 A AND lDDT-PLI > 0.8`. PoseBusters is recorded but NOT gated,
per Finding 49 (the challenge backend's PoseBusters is strictly looser than the
18-check `dock` config, so gating on it here would measure the wrong thing).

Pose selection within the 5 samples is the **confidence argmax**, read from each
sample's `confidence_*.json` rather than assumed to be `model_0`. No
PoseBusters filtering, no site filtering, no chirality swapping -- those are
submission-rule questions and mixing them in is how Finding 51 happened.

Comparison: exact two-sided McNemar on the discordant pairs. The pre-registered
reading bands are printed verbatim so the verdict cannot be re-thresholded after
the fact.

Usage:
  python scripts/bench_score.py --arm A
  python scripts/bench_score.py --compare A B
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import pathlib
import shutil
import subprocess
import sys

PROJECT = pathlib.Path(__file__).resolve().parent.parent
BENCH = PROJECT / "data/cofold_prod/bench150.csv"
ALIGNED = PROJECT / "data/library/aligned"
ROOT = pathlib.Path("<WINHOME>/boltz_bench")
OUT = PROJECT / "data/cofold_prod"

RMSD_CUT, PLI_CUT = 1.5, 0.8

BANDS = """\
pre-registered reading of the templates effect (arm B minus arm A), n = 40:
  >= +20 pp        real and large; act on it
  +8 to +19 pp     UNDERPOWERED at this n; descriptive only, escalate to n=150
  -7 to +7 pp      no decision possible at n = 40
  <= -8 pp         templates hurt; do not escalate
power at n=40 (exact McNemar, two-sided 0.05, 25% discordance):
  +20 pp -> 0.68   +15 pp -> 0.37   +10 pp -> 0.15"""


WSL = r"C:\Windows\System32\wsl.exe"


def to_wsl(p: pathlib.Path) -> str:
    s = str(p.resolve()).replace("\\", "/")
    return f"/mnt/{s[0].lower()}{s[2:]}"


def run_permissive(res_dir: pathlib.Path) -> dict:
    """Re-read the same OST jobs keeping chain-mapping-mismatch scores."""
    jp = res_dir / "ost_jobs.json"
    sp = res_dir / "ost_permissive.json"
    if not jp.exists():
        print(f"ABORT: {jp} missing", file=sys.stderr)
        raise SystemExit(1)
    inner = ("~/.local/bin/micromamba run -n ost python "
             f'"{to_wsl(PROJECT / "scripts" / "ost_score_permissive.py")}" '
             f'--jobs "{to_wsl(jp)}" --out "{to_wsl(sp)}"')
    print("running the permissive OST pass ...", flush=True)
    r = subprocess.run([WSL, "-e", "bash", "-lc", inner],
                       text=True, capture_output=True)
    if not sp.exists():
        sys.stderr.write(r.stderr[-3000:])
        print("ABORT: permissive OST pass failed", file=sys.stderr)
        raise SystemExit(1)
    for line in r.stderr.splitlines():
        if "recovered" in line:
            print("  " + line.strip())
    return {x["id"]: x for x in json.loads(sp.read_text("utf-8"))}


def pick_best(pred_dir: pathlib.Path, name: str):
    """(pdb_path, sample_idx, confidence) for the confidence argmax."""
    d = pred_dir / name
    best = None
    for jf in sorted(d.glob(f"confidence_{name}_model_*.json")):
        idx = int(jf.stem.split("_model_")[1])
        pdb = d / f"{name}_model_{idx}.pdb"
        if not pdb.exists():
            continue
        try:
            conf = float(json.loads(jf.read_text("utf-8"))["confidence_score"])
        except Exception:  # noqa: BLE001
            continue
        if best is None or conf > best[2]:
            best = (pdb, idx, conf)
    return best


def score_arm(arm: str) -> int:
    rows = list(csv.DictReader(open(BENCH, encoding="utf-8")))
    pred_root = ROOT / f"arm{arm}" / "out/boltz_results_inputs/predictions"
    if not pred_root.is_dir():
        print(f"ABORT: no predictions at {pred_root}", file=sys.stderr)
        return 1

    stage = ROOT / f"arm{arm}" / "scoring"
    for sub in ("pred", "ref"):
        p = stage / sub
        if p.exists():
            shutil.rmtree(p)
        p.mkdir(parents=True)

    picked, missing = [], []
    for r in rows:
        name = f"{r['entry']}_{r['lig_code']}"
        if not (pred_root / name).is_dir():
            continue
        best = pick_best(pred_root, name)
        if best is None:
            missing.append(name)
            continue
        pdb, idx, conf = best
        shutil.copyfile(pdb, stage / "pred" / f"{name}.pdb")
        shutil.copyfile(ALIGNED / f"{r['entry']}.pdb", stage / "ref" / f"{name}.pdb")
        picked.append({"name": name, "sample": idx, "confidence": f"{conf:.4f}",
                       "smiles": r["smiles"], "n_heavy": r["n_heavy"],
                       "nan_flag": r["nan"], "stage": r["stage"]})
    print(f"arm {arm}: {len(picked)} queries staged"
          + (f", {len(missing)} with no readable confidence: {missing[:5]}"
             if missing else ""))
    if not picked:
        return 1

    smi_csv = stage / "smiles.csv"
    with open(smi_csv, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=["Molecule_Name", "SMILES"])
        w.writeheader()
        for p in picked:
            w.writerow({"Molecule_Name": p["name"], "SMILES": p["smiles"]})

    res_dir = stage / "results"
    cmd = [str(PROJECT / ".venv/Scripts/python.exe"), "-I",
           str(PROJECT / "scripts/score_submission.py"),
           "--pred-dir", str(stage / "pred"),
           "--ref-dir", str(stage / "ref"),
           "--smiles", str(smi_csv),
           "--out", str(res_dir)]
    print("running the official scorer ...", flush=True)
    r = subprocess.run(cmd, text=True, capture_output=True)
    sys.stdout.write(r.stdout[-4000:])
    if r.returncode != 0:
        sys.stderr.write(r.stderr[-4000:])
        print(f"ABORT: scorer exited {r.returncode}", file=sys.stderr)
        return 1

    src = res_dir / "per_compound.csv"
    if not src.exists():
        print(f"ABORT: scorer produced no {src}", file=sys.stderr)
        return 1
    scored = {r2["Molecule_Name"]: r2
              for r2 in csv.DictReader(open(src, encoding="utf-8"))}

    # Second, PERMISSIVE pass over the same OST jobs. The tutorial's scorer
    # raises when SCRMSDScorer and LDDTPLIScorer pick different chain mappings
    # and turns that into NaN; on this two-chain target with a peripheral
    # ligand that voided 18 of 40 structures whose scores OST had already
    # computed. See scripts/ost_score_permissive.py. Both readings are kept.
    perm = run_permissive(res_dir)

    out_rows = []
    for p in picked:
        s = scored.get(p["name"], {})
        def num(k):
            v = s.get(k, "")
            try:
                f = float(v)
                return f if not math.isnan(f) else None
            except (TypeError, ValueError):
                return None
        rmsd, pli = num("BiSyRMSD"), num("LDDT-PLI")
        # score_submission.py substitutes the NaN penalty (20.0 / 0.0 / 0.0)
        # and records `evaluable`, so read that flag rather than sniffing NaN
        # out of numbers that have already been replaced.
        nan = (str(s.get("evaluable", "")).strip().lower() in ("false", "0", "")
               or rmsd is None or pli is None)
        ok = (not nan) and rmsd < RMSD_CUT and pli > PLI_CUT
        q = perm.get(p["name"], {})
        pr, pp = q.get("BiSyRMSD"), q.get("LDDT-PLI")
        pnan = pr is None or pp is None or math.isnan(pr) or math.isnan(pp)
        pok = (not pnan) and pr < RMSD_CUT and pp > PLI_CUT
        out_rows.append({**p,
                         "BiSyRMSD": "" if rmsd is None else f"{rmsd:.3f}",
                         "LDDT-PLI": "" if pli is None else f"{pli:.3f}",
                         "LDDT-LP": s.get("LDDT-LP", ""),
                         "pb18": s.get("pb18_gate", ""),
                         "pb22": s.get("pb22_gate", ""),
                         "scorer_nan": int(nan), "strict_success": int(ok),
                         "p_rmsd": "" if pr is None else f"{pr:.3f}",
                         "p_pli": "" if pp is None else f"{pp:.3f}",
                         "p_lp": q.get("LDDT-LP", ""),
                         "mismatch": q.get("chain_map_mismatch", ""),
                         # `success` IS the permissive reading: it is the one
                         # the backend evidently uses (AF3 scored 81.2 % on
                         # full 3-chain submissions, impossible if 45 % voided)
                         "success": int(pok)})

    path = OUT / f"bench_arm{arm}.csv"
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out_rows[0].keys()))
        w.writeheader(); w.writerows(out_rows)

    n = len(out_rows)
    nan = sum(r["scorer_nan"] for r in out_rows)
    scoreable = [r for r in out_rows if not r["scorer_nan"]]
    succ = sum(r["success"] for r in out_rows)
    rm = sum(1 for r in scoreable if float(r["BiSyRMSD"]) < RMSD_CUT)
    pl = sum(1 for r in scoreable if float(r["LDDT-PLI"]) > PLI_CUT)
    print()
    print(f"arm {arm}: n = {n}")
    print(f"  scorer NaN              : {nan} ({100*nan/n:.1f} %)")
    print(f"  BiSyRMSD < {RMSD_CUT}        : {rm}/{len(scoreable)} scoreable")
    print(f"  lDDT-PLI  > {PLI_CUT}       : {pl}/{len(scoreable)} scoreable")
    print(f"  SUCCESS (both gates)    : {succ}/{n} = {100*succ/n:.1f} %")
    print(f"  PoseBusters 18 (not gated): "
          f"{sum(1 for r in out_rows if str(r['pb18']).strip().lower() in ('1', 'true'))}/{n}")
    print(f"table: {path}")
    return 0


def compare(a: str, b: str) -> int:
    ra = {r["name"]: r for r in csv.DictReader(
        open(OUT / f"bench_arm{a}.csv", encoding="utf-8"))}
    rb = {r["name"]: r for r in csv.DictReader(
        open(OUT / f"bench_arm{b}.csv", encoding="utf-8"))}
    shared = sorted(set(ra) & set(rb))
    print(f"paired queries: {len(shared)} "
          f"(arm {a} has {len(ra)}, arm {b} has {len(rb)})")
    if not shared:
        return 1

    nb = nc = both = neither = 0
    for k in shared:
        x, y = int(ra[k]["success"]), int(rb[k]["success"])
        if y and not x: nb += 1
        elif x and not y: nc += 1
        elif x and y: both += 1
        else: neither += 1
    sa = (both + nc) / len(shared)
    sb = (both + nb) / len(shared)
    m = nb + nc
    if m:
        kmin = min(nb, nc)
        tail = sum(math.comb(m, i) for i in range(kmin + 1)) / (2 ** m)
        p = min(1.0, 2 * tail)
    else:
        p = 1.0

    print()
    print(f"arm {a} success : {both+nc}/{len(shared)} = {100*sa:.1f} %")
    print(f"arm {b} success : {both+nb}/{len(shared)} = {100*sb:.1f} %")
    print(f"effect          : {100*(sb-sa):+.1f} pp")
    print(f"discordant pairs: {m} of {len(shared)} "
          f"({100*m/len(shared):.0f} %)  "
          f"[{b} only {nb}, {a} only {nc}, both {both}, neither {neither}]")
    print(f"exact McNemar   : p = {p:.4f}")
    print()
    print(BANDS)
    d = 100 * (sb - sa)
    verdict = ("real and large; act on it" if d >= 20
               else "UNDERPOWERED at this n; descriptive only, escalate to n=150"
               if d >= 8 else "templates hurt; do not escalate" if d <= -8
               else "no decision possible at n = 40")
    print()
    print(f"PRE-REGISTERED VERDICT: {d:+.1f} pp -> {verdict}")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--arm")
    ap.add_argument("--compare", nargs=2, metavar=("A", "B"))
    args = ap.parse_args()
    if args.compare:
        return compare(*args.compare)
    if args.arm:
        return score_arm(args.arm)
    ap.error("pass --arm or --compare")
    return 1


if __name__ == "__main__":
    sys.exit(main())
