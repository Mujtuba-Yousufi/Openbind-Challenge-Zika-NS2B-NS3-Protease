"""Gate 0: prove the local scorer reproduces the challenge's official metrics.

Two things must hold before any internal number from this project is
trustworthy:

  0a. Self-score identity. Scoring a structure against itself must give
      BiSyRMSD ~ 0, LDDT-PLI ~ 1, LDDT-LP ~ 1.
  0b. Known-perturbation recovery. Translating the ligand by |v| must give
      BiSyRMSD == |v| (symmetry correction can only lower it). If the scorer
      cannot recover a displacement we imposed ourselves, it is not measuring
      what we think it is.

As a by-product this calibrates *which of the three gates binds first* -
BiSyRMSD < 1.5 A, LDDT-PLI > 0.8, or PoseBusters - as a function of pose error.
That tells us what to optimise.

Runs the OST scoring inside the WSL `ost` micromamba env; everything else runs
on the Windows side.
"""
from __future__ import annotations

import argparse
import json
import pathlib
import subprocess
import sys

WSL = r"C:\Windows\System32\wsl.exe"
PROJECT = pathlib.Path(__file__).resolve().parent.parent

TRANSLATIONS = [0.25, 0.5, 0.75, 1.0, 1.25, 1.4, 1.5, 1.6, 2.0, 3.0, 5.0]
ROTATIONS = [10.0, 20.0, 30.0, 45.0, 90.0]


def to_wsl(p: pathlib.Path) -> str:
    p = p.resolve()
    drive = p.drive.rstrip(":").lower()
    rest = p.as_posix()[len(p.drive):]
    return f"/mnt/{drive}{rest}"


def run(cmd: list[str], **kw) -> subprocess.CompletedProcess:
    return subprocess.run(cmd, text=True, capture_output=True, **kw)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--ref", required=True, help="reference submission PDB")
    ap.add_argument("--workdir", default=None)
    args = ap.parse_args()

    ref = pathlib.Path(args.ref).resolve()
    work = pathlib.Path(args.workdir).resolve() if args.workdir else ref.parent
    work.mkdir(parents=True, exist_ok=True)
    py = PROJECT / ".venv" / "Scripts" / "python.exe"

    # ---- build the perturbation ladder -------------------------------------
    cases: list[tuple[str, pathlib.Path, float | None]] = [("identity", ref, 0.0)]
    induced: dict[str, float] = {"identity": 0.0}

    for d in TRANSLATIONS:
        out = work / f"mv_t{d:.2f}.pdb"
        r = run([str(py), "-I", str(PROJECT / "scripts" / "perturb_ligand.py"),
                 "--in", str(ref), "--out", str(out), "--translate", str(d)])
        if r.returncode != 0:
            print(r.stdout, r.stderr, file=sys.stderr)
            raise SystemExit(f"perturb failed for translate {d}")
        val = float(r.stdout.split("RMSD =")[1].split("A")[0])
        name = f"trans_{d:.2f}A"
        cases.append((name, out, d))
        induced[name] = val

    for a in ROTATIONS:
        out = work / f"mv_r{a:.0f}.pdb"
        r = run([str(py), "-I", str(PROJECT / "scripts" / "perturb_ligand.py"),
                 "--in", str(ref), "--out", str(out), "--rotate", str(a)])
        if r.returncode != 0:
            print(r.stdout, r.stderr, file=sys.stderr)
            raise SystemExit(f"perturb failed for rotate {a}")
        val = float(r.stdout.split("RMSD =")[1].split("A")[0])
        name = f"rot_{a:.0f}deg"
        cases.append((name, out, None))
        induced[name] = val

    # ---- write the job file for the OST side -------------------------------
    jobs = [{"id": name, "model": to_wsl(path), "ref": to_wsl(ref)}
            for name, path, _ in cases]
    jobs_path = work / "jobs.json"
    jobs_path.write_text(json.dumps(jobs, indent=2), encoding="utf-8")
    scores_path = work / "scores.json"

    # ---- run OST inside WSL ------------------------------------------------
    inner = (
        "~/.local/bin/micromamba run -n ost python "
        f'"{to_wsl(PROJECT / "scripts" / "ost_score.py")}" '
        f'--jobs "{to_wsl(jobs_path)}" --out "{to_wsl(scores_path)}"'
    )
    print("running OST in WSL ...")
    r = run([WSL, "-e", "bash", "-lc", inner])
    if r.returncode != 0 or not scores_path.exists():
        print(r.stdout)
        print(r.stderr, file=sys.stderr)
        raise SystemExit("OST scoring failed")

    scores = {s["id"]: s for s in json.loads(scores_path.read_text("utf-8"))}

    # ---- report ------------------------------------------------------------
    print()
    print(f"reference: {ref.name}")
    print(f"{'case':<14} {'imposed':>8} {'BiSyRMSD':>9} {'lDDT-PLI':>9} "
          f"{'lDDT-LP':>8}  {'RMSD<1.5':>8} {'PLI>0.8':>8}")
    print("-" * 74)
    rows = []
    for name, _, _ in cases:
        s = scores.get(name, {})
        rmsd = s.get("BiSyRMSD", float("nan"))
        pli = s.get("LDDT-PLI", float("nan"))
        lp = s.get("LDDT-LP", float("nan"))
        g_r = "PASS" if rmsd < 1.5 else "fail"
        g_p = "PASS" if pli > 0.8 else "fail"
        print(f"{name:<14} {induced[name]:>8.3f} {rmsd:>9.3f} {pli:>9.3f} "
              f"{lp:>8.3f}  {g_r:>8} {g_p:>8}")
        rows.append({"case": name, "imposed_rmsd": induced[name],
                     "BiSyRMSD": rmsd, "LDDT-PLI": pli, "LDDT-LP": lp,
                     "rmsd_gate": g_r == "PASS", "pli_gate": g_p == "PASS"})

    (work / "gate0_results.json").write_text(
        json.dumps(rows, indent=2), encoding="utf-8")

    # ---- verdict -----------------------------------------------------------
    print()
    ident = scores.get("identity", {})
    ok_a = (abs(ident.get("BiSyRMSD", 9e9)) < 0.01
            and ident.get("LDDT-PLI", 0) > 0.99
            and ident.get("LDDT-LP", 0) > 0.99)
    print(f"GATE 0a (self-score identity): {'PASS' if ok_a else 'FAIL'}"
          f"  [BiSyRMSD={ident.get('BiSyRMSD')}, "
          f"lDDT-PLI={ident.get('LDDT-PLI')}, lDDT-LP={ident.get('LDDT-LP')}]")

    worst = 0.0
    for name, _, imposed in cases:
        if imposed is None or name == "identity":
            continue
        got = scores.get(name, {}).get("BiSyRMSD")
        if got is None or got != got:
            worst = float("inf")
            break
        worst = max(worst, abs(got - imposed))
    ok_b = worst <= 0.05
    print(f"GATE 0b (recovers imposed translation): "
          f"{'PASS' if ok_b else 'FAIL'}  [max |reported - imposed| = "
          f"{worst:.4f} A over {len(TRANSLATIONS)} displacements]")

    return 0 if (ok_a and ok_b) else 1


if __name__ == "__main__":
    sys.exit(main())
