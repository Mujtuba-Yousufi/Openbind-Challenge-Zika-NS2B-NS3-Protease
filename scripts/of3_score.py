"""Score arm C (OpenFold3 / OpenBind-0) and compare it with arm A (Boltz-2).

Same scoring path as arm A/B: `scripts/ost_score_permissive.py` for BiSyRMSD and
lDDT-PLI, success = BiSyRMSD < 1.5 and lDDT-PLI > 0.8, and the confidence
argmax within the samples. Every sample is scored, so the oracle best-of-N
ceiling comes out of the same pass -- Finding 60 showed that ceiling, not the
selection rule, is what decides anything here.

The output layout is discovered by a recursive glob for `*_model.pdb` rather
than assumed: the OpenFold3 docs render the per-seed directory tree ambiguously,
and guessing a path is how Boltz's `EXIT=0` traps cost three runs.

Usage:
  python scripts/of3_score.py --run-dir <WINHOME>/boltz_bench/armC/out
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import pathlib
import re
import subprocess
import sys

PROJECT = pathlib.Path(__file__).resolve().parent.parent
BENCH = PROJECT / "data/cofold_prod/bench150.csv"
ALIGNED = PROJECT / "data/library/aligned"
OUT = PROJECT / "data/cofold_prod"
WSL = "C:/Windows/System32/wsl.exe"
RMSD_CUT, PLI_CUT = 1.5, 0.8

SAMPLE_RE = re.compile(r"sample[_-]?(\d+)", re.I)


def to_wsl(p: pathlib.Path) -> str:
    s = str(p.resolve()).replace("\\", "/")
    return "/mnt/" + s[0].lower() + s[2:]


def confidence_for(pdb: pathlib.Path):
    """`sample_ranking_score` from the aggregated confidence file beside it."""
    stem = pdb.name.replace("_model.pdb", "")
    for cand in (pdb.parent / (stem + "_confidences_aggregated.json"),
                 pdb.parent / (stem + "_confidences.json")):
        if not cand.exists():
            continue
        try:
            d = json.loads(cand.read_text("utf-8"))
        except Exception:  # noqa: BLE001
            continue
        for k in ("sample_ranking_score", "ranking_score", "ptm", "iptm"):
            if isinstance(d.get(k), (int, float)):
                return float(d[k]), k
    return None, None


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run-dir", required=True)
    ap.add_argument("--arm", default="C")
    args = ap.parse_args()

    run = pathlib.Path(args.run_dir)
    if not run.is_dir():
        print("ABORT: no run dir " + str(run), file=sys.stderr)
        return 1

    bench = {r["entry"] + "_" + r["lig_code"]: r
             for r in csv.DictReader(open(BENCH, encoding="utf-8"))}

    # map every produced structure back to its query by name match
    found: dict[str, list[pathlib.Path]] = {}
    for pdb in run.rglob("*_model.pdb"):
        hit = [n for n in bench if n in str(pdb)]
        if len(hit) != 1:
            print("  WARNING cannot attribute " + pdb.name
                  + " (matched " + str(len(hit)) + " query names)")
            continue
        found.setdefault(hit[0], []).append(pdb)
    if not found:
        n_any = len(list(run.rglob("*.pdb"))) + len(list(run.rglob("*.cif")))
        print("ABORT: no *_model.pdb under " + str(run) + " ("
              + str(n_any) + " other structure files present -- is "
              "output_writer_settings.structure_format: pdb set?)",
              file=sys.stderr)
        return 1
    ns = sorted({len(v) for v in found.values()})
    print("arm " + args.arm + ": " + str(len(found))
          + " queries, samples per query " + str(ns))

    jobs, meta = [], []
    for name, pdbs in sorted(found.items()):
        ref = ALIGNED / (bench[name]["entry"] + ".pdb")
        if not ref.exists():
            print("ABORT: no reference " + str(ref), file=sys.stderr)
            return 1
        for pdb in sorted(pdbs):
            m = SAMPLE_RE.search(pdb.name)
            idx = int(m.group(1)) if m else len(
                [x for x in meta if x["name"] == name])
            conf, ckey = confidence_for(pdb)
            jobs.append({"id": name + "#s" + str(idx), "model": to_wsl(pdb),
                         "ref": to_wsl(ref)})
            meta.append({"arm": args.arm, "name": name, "sample": idx,
                         "confidence": "" if conf is None else "%.4f" % conf,
                         "conf_key": ckey or "",
                         "n_heavy": bench[name]["n_heavy"]})
    if not any(m["confidence"] for m in meta):
        print("  WARNING no confidence values read -- the argmax will be "
              "the first sample, which is NOT a selection rule")

    stage = run.parent / "scoring"
    stage.mkdir(parents=True, exist_ok=True)
    jp, sp = stage / "ost_jobs.json", stage / "ost_scores.json"
    jp.write_text(json.dumps(jobs, indent=2), encoding="utf-8")
    print(str(len(jobs)) + " sample-level OST jobs -> running ...", flush=True)

    inner = ("~/.local/bin/micromamba run -n ost python "
             '"' + to_wsl(PROJECT / "scripts/ost_score_permissive.py") + '" '
             '--jobs "' + to_wsl(jp) + '" --out "' + to_wsl(sp) + '"')
    r = subprocess.run([WSL, "-e", "bash", "-lc", inner],
                       text=True, capture_output=True)
    if not sp.exists():
        sys.stderr.write(r.stderr[-3000:])
        print("ABORT: OST pass failed", file=sys.stderr)
        return 1
    for line in r.stderr.splitlines():
        if "recovered" in line:
            print("  " + line.strip())
    sc = {x["id"]: x for x in json.loads(sp.read_text("utf-8"))}

    rows = []
    for m in meta:
        q = sc.get(m["name"] + "#s" + str(m["sample"]), {})
        rm, pl = q.get("BiSyRMSD"), q.get("LDDT-PLI")
        bad = rm is None or pl is None or math.isnan(rm) or math.isnan(pl)
        rows.append({**m,
                     "BiSyRMSD": "" if bad else "%.3f" % rm,
                     "LDDT-PLI": "" if bad else "%.3f" % pl,
                     "LDDT-LP": "" if q.get("LDDT-LP") is None
                                else "%.3f" % q["LDDT-LP"],
                     "nan": int(bad),
                     "success": int((not bad) and rm < RMSD_CUT
                                    and pl > PLI_CUT)})
    path = OUT / ("bench_arm" + args.arm + "_samples.csv")
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print("wrote " + str(path))

    by: dict[str, list[dict]] = {}
    for r2 in rows:
        by.setdefault(r2["name"], []).append(r2)
    n = len(by)

    def argmax(v):
        cand = [x for x in v if x["confidence"] != ""]
        return max(cand, key=lambda x: float(x["confidence"])) if cand else v[0]

    pick = {k: argmax(v) for k, v in by.items()}
    sel = sum(x["success"] for x in pick.values())
    orc = sum(1 for v in by.values() if any(x["success"] for x in v))
    print("\narm " + args.arm + ": n = " + str(n))
    print("  confidence argmax  : %d/%d = %.1f %%" % (sel, n, 100 * sel / n))
    print("  ORACLE best-of-N   : %d/%d = %.1f %%" % (orc, n, 100 * orc / n))
    best = sorted(min(float(x["BiSyRMSD"]) for x in v if x["BiSyRMSD"] != "")
                  for v in by.values()
                  if any(x["BiSyRMSD"] != "" for x in v))
    if best:
        print("  best-of-N BiSyRMSD : median %.2f A  min %.2f  max %.2f"
              % (best[len(best) // 2], best[0], best[-1]))
    sel_r = sorted(float(x["BiSyRMSD"]) for x in pick.values()
                   if x["BiSyRMSD"] != "")
    if sel_r:
        print("  selected  BiSyRMSD : median %.2f A"
              % sel_r[len(sel_r) // 2])
    print("  unscoreable samples: " + str(sum(r2["nan"] for r2 in rows)))

    # paired comparison against arm A on the queries both arms produced
    ap_path = OUT / "bench_armA.csv"
    if ap_path.exists():
        a = {r2["name"]: int(r2["success"])
             for r2 in csv.DictReader(open(ap_path, encoding="utf-8"))}
        shared = [k for k in pick if k in a]
        if shared:
            b01 = sum(1 for k in shared if pick[k]["success"] and not a[k])
            b10 = sum(1 for k in shared if a[k] and not pick[k]["success"])
            na = sum(a[k] for k in shared)
            nc = sum(pick[k]["success"] for k in shared)
            m = b01 + b10
            p = 1.0 if m == 0 else min(1.0, 2 * sum(
                math.comb(m, i) for i in range(min(b01, b10) + 1)) / 2 ** m)
            ns_ = len(shared)
            print("\npaired vs arm A (Boltz-2) on %d shared queries:" % ns_)
            print("  arm A: %d/%d = %.1f %%" % (na, ns_, 100 * na / ns_))
            print("  arm %s: %d/%d = %.1f %%"
                  % (args.arm, nc, ns_, 100 * nc / ns_))
            print("  effect: %+.1f pp   discordant %d (%s only %d, A only %d)"
                  % (100 * (nc - na) / ns_, m, args.arm, b01, b10))
            print("  exact two-sided McNemar p = %.4f" % p)
            print("  NOTE an effect cannot exceed the discordance rate, "
                  "%.1f pp here" % (100 * m / ns_))
    return 0


if __name__ == "__main__":
    sys.exit(main())
