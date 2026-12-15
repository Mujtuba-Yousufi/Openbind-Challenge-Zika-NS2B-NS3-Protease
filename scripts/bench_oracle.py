"""Score EVERY diffusion sample, not just the confidence argmax.

This separates two very different explanations for the 22.5 % template-free
accuracy measured in Finding 55:

  (a) **the model does not put the ligand in the right place** -- then the
      oracle best-of-5 is also low and no selection rule can help;
  (b) **the model does, but the selection rule misses it** -- then the oracle
      is high and selection is worth up to (oracle - argmax) pp.

The oracle is an upper bound on any selection rule, so it bounds the whole
`choose a better sample` family of ideas in one measurement. It uses the
withheld crystal pose and is therefore NOT a method -- it is a ceiling.

PoseBusters is deliberately not applied: Finding 49 showed the challenge
backend's configuration is looser than any local one, and Finding 51 showed
what happens when a non-binding gate is folded into a selection rule. Gate
questions are kept separate from the accuracy ceiling.

Usage (needs the WSL `ost` env):
  python scripts/bench_oracle.py --arms AB
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import pathlib
import subprocess
import sys

PROJECT = pathlib.Path(__file__).resolve().parent.parent
BENCH = PROJECT / "data/cofold_prod/bench150.csv"
ALIGNED = PROJECT / "data/library/aligned"
ROOT = pathlib.Path("<WINHOME>/boltz_bench")
OUT = PROJECT / "data/cofold_prod"
WSL = r"C:\Windows\System32\wsl.exe"
RMSD_CUT, PLI_CUT = 1.5, 0.8


def to_wsl(p: pathlib.Path) -> str:
    s = str(p.resolve()).replace("\\", "/")
    return f"/mnt/{s[0].lower()}{s[2:]}"


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--arms", default="AB")
    # ⛔ the default name holds the arms A+B table; pass a new one for a new
    # pair of arms rather than silently overwriting a measured result
    ap.add_argument("--out-name", default="bench_oracle.csv")
    # The 150 are split across arm<X> (40 pilot) and arm<X>2 (110 stage 2).
    # `--suffixes ,2` treats both directories as one arm.
    ap.add_argument("--suffixes", default="",
                    help="comma-separated arm dir suffixes, e.g. ',2'")
    args = ap.parse_args()
    suffixes = args.suffixes.split(",") if args.suffixes else [""]

    bench = {f"{r['entry']}_{r['lig_code']}": r
             for r in csv.DictReader(open(BENCH, encoding="utf-8"))}

    rows = []
    for arm in args.arms:
        qdirs: list[pathlib.Path] = []
        for sfx in suffixes:
            pred_root = (ROOT / f"arm{arm}{sfx}"
                         / "out/boltz_results_inputs/predictions")
            if not pred_root.is_dir():
                print(f"ABORT: no predictions at {pred_root}", file=sys.stderr)
                return 1
            qdirs += [d for d in sorted(pred_root.iterdir())
                      if d.is_dir() and d.name in bench]
        names = [d.name for d in qdirs]
        if len(names) != len(set(names)):
            dup = sorted({n for n in names if names.count(n) > 1})
            print(f"ABORT: arm {arm} query appears in two dirs: {dup}",
                  file=sys.stderr)
            return 1
        jobs, meta = [], []
        for d in qdirs:
            ref = ALIGNED / f"{bench[d.name]['entry']}.pdb"
            if not ref.exists():
                print(f"ABORT: no reference {ref}", file=sys.stderr)
                return 1
            for pdb in sorted(d.glob(f"{d.name}_model_*.pdb")):
                idx = int(pdb.stem.split("_model_")[1])
                jf = d / f"confidence_{d.name}_model_{idx}.json"
                conf = None
                if jf.exists():
                    try:
                        conf = float(json.loads(
                            jf.read_text("utf-8"))["confidence_score"])
                    except Exception:  # noqa: BLE001
                        conf = None
                jid = f"{d.name}#s{idx}"
                jobs.append({"id": jid, "model": to_wsl(pdb),
                             "ref": to_wsl(ref)})
                meta.append({"arm": arm, "name": d.name, "sample": idx,
                             "confidence": "" if conf is None else f"{conf:.4f}",
                             "n_heavy": bench[d.name]["n_heavy"]})
        stage = ROOT / f"arm{arm}/oracle"
        stage.mkdir(parents=True, exist_ok=True)
        jp, sp = stage / "ost_jobs_all.json", stage / "ost_all.json"
        jp.write_text(json.dumps(jobs, indent=2), encoding="utf-8")
        print(f"arm {arm}: {len(jobs)} sample-level OST jobs", flush=True)

        inner = ("~/.local/bin/micromamba run -n ost python "
                 f'"{to_wsl(PROJECT / "scripts/ost_score_permissive.py")}" '
                 f'--jobs "{to_wsl(jp)}" --out "{to_wsl(sp)}"')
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
        for m in meta:
            q = sc.get(f"{m['name']}#s{m['sample']}", {})
            rm, pl = q.get("BiSyRMSD"), q.get("LDDT-PLI")
            bad = rm is None or pl is None or math.isnan(rm) or math.isnan(pl)
            rows.append({**m,
                         "BiSyRMSD": "" if bad else f"{rm:.3f}",
                         "LDDT-PLI": "" if bad else f"{pl:.3f}",
                         "LDDT-LP": "" if q.get("LDDT-LP") is None
                                    else f"{q['LDDT-LP']:.3f}",
                         "nan": int(bad),
                         "success": int((not bad) and rm < RMSD_CUT
                                        and pl > PLI_CUT)})

    path = OUT / args.out_name
    if path.exists() and args.out_name == "bench_oracle.csv" \
            and args.arms != "AB":
        print(f"ABORT: {path} holds the arms A+B table; pass --out-name",
              file=sys.stderr)
        return 1
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader(); w.writerows(rows)
    print(f"\nwrote {path}: {len(rows)} sample-level rows")

    for arm in args.arms:
        sub = [r for r in rows if r["arm"] == arm]
        by = {}
        for r in sub:
            by.setdefault(r["name"], []).append(r)
        n = len(by)
        oracle = sum(1 for v in by.values() if any(x["success"] for x in v))
        # argmax of confidence, recomputed here from the same rows
        conf_ok = 0
        for v in by.values():
            cand = [x for x in v if x["confidence"] != ""]
            if not cand:
                continue
            conf_ok += max(cand, key=lambda x: float(x["confidence"]))["success"]
        best_rmsd = [min(float(x["BiSyRMSD"]) for x in v
                         if x["BiSyRMSD"] != "") for v in by.values()
                     if any(x["BiSyRMSD"] != "" for x in v)]
        nan = sum(r["nan"] for r in sub)
        print(f"\narm {arm}: {n} queries x 5 samples  ({nan} unscoreable samples)")
        print(f"  confidence argmax  : {conf_ok}/{n} = {100*conf_ok/n:.1f} %")
        print(f"  ORACLE best-of-5   : {oracle}/{n} = {100*oracle/n:.1f} %")
        print(f"  selection headroom : {100*(oracle-conf_ok)/n:+.1f} pp")
        srt = sorted(best_rmsd)
        print(f"  best-of-5 BiSyRMSD : median {srt[len(srt)//2]:.2f} A  "
              f"min {srt[0]:.2f}  max {srt[-1]:.2f}")
        # how many queries have at least one sample under relaxed cutoffs
        for cut in (1.5, 2.0, 2.5, 3.0):
            k = sum(1 for v in by.values()
                    if any(x["BiSyRMSD"] != "" and float(x["BiSyRMSD"]) < cut
                           for x in v))
            print(f"    >=1 sample under {cut:.1f} A : {k}/{n} = {100*k/n:.1f} %")

    if len(args.arms) == 2:
        a, b = args.arms

        def collapse(arm: str) -> dict[str, tuple[int, int]]:
            by: dict[str, list] = {}
            for r in (x for x in rows if x["arm"] == arm):
                by.setdefault(r["name"], []).append(r)
            out = {}
            for k, v in by.items():
                cand = [x for x in v if x["confidence"] != ""]
                am = max(cand, key=lambda x: float(x["confidence"])) \
                    if cand else v[0]
                out[k] = (int(am["success"]),
                          int(any(int(x["success"]) for x in v)))
            return out

        A, B = collapse(a), collapse(b)
        shared = sorted(set(A) & set(B))
        n = len(shared)
        na = sum(A[k][0] for k in shared)
        nb = sum(B[k][0] for k in shared)
        b01 = sum(1 for k in shared if B[k][0] and not A[k][0])
        b10 = sum(1 for k in shared if A[k][0] and not B[k][0])
        m = b01 + b10
        p = 1.0 if m == 0 else min(
            1.0, 2 * sum(math.comb(m, i)
                         for i in range(min(b01, b10) + 1)) / 2 ** m)
        print(f"\n=== paired, arm {a} vs arm {b}, n = {n} shared queries ===")
        print(f"  arm {a} argmax {na}/{n} = {100*na/n:4.1f} %   "
              f"oracle {sum(A[k][1] for k in shared)}/{n}")
        print(f"  arm {b} argmax {nb}/{n} = {100*nb/n:4.1f} %   "
              f"oracle {sum(B[k][1] for k in shared)}/{n}")
        print(f"  effect {100*(nb-na)/n:+.1f} pp   discordant {m} "
              f"({b} only {b01}, {a} only {b10})   exact McNemar p = {p:.4f}")
        # ⛔ an effect cannot exceed the discordance rate (see Finding 57)
        print(f"  max resolvable effect at this discordance: +-{100*m/n:.1f} pp")
    return 0


if __name__ == "__main__":
    sys.exit(main())
