"""Which of the three gates binds first, and at what pose error?

Gate 0 established that the scorer is faithful. This asks the follow-up that
actually steers the project: BiSyRMSD < 1.5 A and LDDT-PLI > 0.8 are not
equally tight. Displacing a ligand by a known amount and reading both back
gives the RMSD at which each gate trips.

Run across several reference structures spanning ligand size and burial,
because LDDT-PLI counts protein-ligand distance pairs - so a small or
solvent-exposed ligand need not behave like a large buried one. One ligand
would not license a general claim.

Reports, per reference, the interpolated RMSD at which LDDT-PLI crosses 0.8
("pli_cross"). If pli_cross < 1.5 for every ligand, LDDT-PLI is the operative
constraint and the effective RMSD budget is pli_cross, not 1.5 A.
"""
from __future__ import annotations

import argparse
import json
import pathlib
import subprocess
import sys

import gemmi
import numpy as np

WSL = r"C:\Windows\System32\wsl.exe"
PROJECT = pathlib.Path(__file__).resolve().parent.parent
LADDER = [0.4, 0.6, 0.8, 0.9, 1.0, 1.1, 1.2, 1.3, 1.4, 1.5, 1.7, 2.0]


def to_wsl(p: pathlib.Path) -> str:
    p = p.resolve()
    return f"/mnt/{p.drive.rstrip(':').lower()}{p.as_posix()[len(p.drive):]}"


def run(cmd, **kw):
    return subprocess.run(cmd, text=True, capture_output=True, **kw)


def lig_stats(pdb: pathlib.Path) -> tuple[int, int]:
    """(ligand heavy atoms, protein heavy atoms within 4.5 A)."""
    st = gemmi.read_structure(str(pdb))
    st.setup_entities()
    lig, prot = [], []
    for chain in st[0]:
        for res in chain:
            tgt = lig if res.name == "LIG" else prot
            for a in res:
                if a.element != gemmi.Element("H"):
                    tgt.append([a.pos.x, a.pos.y, a.pos.z])
    L = np.array(lig)
    P = np.array(prot)
    if not len(L) or not len(P):
        return len(L), 0
    d = np.linalg.norm(P[:, None, :] - L[None, :, :], axis=2)
    return len(L), int((d.min(axis=1) <= 4.5).sum())


def crossing(xs: list[float], ys: list[float], thr: float) -> float | None:
    """First x where y drops below thr, linearly interpolated."""
    for i in range(1, len(xs)):
        if ys[i - 1] >= thr > ys[i]:
            f = (ys[i - 1] - thr) / (ys[i - 1] - ys[i])
            return xs[i - 1] + f * (xs[i] - xs[i - 1])
    return None


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--cifs", nargs="+", required=True)
    ap.add_argument("--workdir", required=True)
    ap.add_argument("--mode", choices=["translate", "rotate"], default="translate")
    args = ap.parse_args()

    work = pathlib.Path(args.workdir).resolve()
    work.mkdir(parents=True, exist_ok=True)
    py = str(PROJECT / ".venv" / "Scripts" / "python.exe")

    jobs, meta = [], {}
    for cif in args.cifs:
        cif = pathlib.Path(cif).resolve()
        code = cif.stem
        ref = work / f"ref_{code}.pdb"
        r = run([py, "-I", str(PROJECT / "scripts" / "make_submission_pdb.py"),
                 "--cif", str(cif), "--out", str(ref)])
        if r.returncode != 0:
            print(f"  !! {code}: {r.stderr.strip().splitlines()[-1:]}")
            continue
        nheavy, ncontact = lig_stats(ref)
        meta[code] = {"heavy": nheavy, "contacts45": ncontact, "points": []}
        jobs.append({"id": f"{code}|0.0", "model": to_wsl(ref), "ref": to_wsl(ref)})
        meta[code]["points"].append((0.0, f"{code}|0.0"))

        for d in LADDER:
            out = work / f"{code}_{args.mode[0]}{d:.2f}.pdb"
            flag = "--translate" if args.mode == "translate" else "--rotate"
            rr = run([py, "-I", str(PROJECT / "scripts" / "perturb_ligand.py"),
                      "--in", str(ref), "--out", str(out), flag, str(d)])
            if rr.returncode != 0:
                continue
            induced = float(rr.stdout.split("RMSD =")[1].split("A")[0])
            jid = f"{code}|{d:.2f}"
            jobs.append({"id": jid, "model": to_wsl(out), "ref": to_wsl(ref)})
            meta[code]["points"].append((induced, jid))

    jp = work / "cal_jobs.json"
    sp = work / "cal_scores.json"
    jp.write_text(json.dumps(jobs, indent=2), encoding="utf-8")

    inner = ("~/.local/bin/micromamba run -n ost python "
             f'"{to_wsl(PROJECT / "scripts" / "ost_score.py")}" '
             f'--jobs "{to_wsl(jp)}" --out "{to_wsl(sp)}"')
    print(f"scoring {len(jobs)} structures in WSL ...")
    r = run([WSL, "-e", "bash", "-lc", inner])
    if not sp.exists():
        print(r.stdout); print(r.stderr, file=sys.stderr)
        raise SystemExit("OST scoring failed")
    sc = {s["id"]: s for s in json.loads(sp.read_text("utf-8"))}

    print()
    print(f"mode = {args.mode}")
    print(f"{'ref':<8} {'ligHA':>5} {'cont45':>6} {'self-PLI':>8} "
          f"{'PLI@1.2':>8} {'PLI@1.5':>8} {'pli_cross':>9} {'binds':>10}")
    print("-" * 74)
    rows = []
    for code, m in meta.items():
        pts = sorted(m["points"])
        xs = [x for x, _ in pts]
        ys = [sc.get(j, {}).get("LDDT-PLI", float("nan")) for _, j in pts]
        if any(y != y for y in ys):
            print(f"{code:<8} scoring returned NaN - skipped")
            continue
        cross = crossing(xs, ys, 0.8)

        def at(target):
            k = min(range(len(xs)), key=lambda i: abs(xs[i] - target))
            return ys[k]

        binds = "LDDT-PLI" if (cross is not None and cross < 1.5) else "BiSyRMSD"
        cs = f"{cross:.2f}" if cross is not None else ">2.0"
        print(f"{code:<8} {m['heavy']:>5} {m['contacts45']:>6} {ys[0]:>8.3f} "
              f"{at(1.2):>8.3f} {at(1.5):>8.3f} {cs:>9} {binds:>10}")
        rows.append({"ref": code, "ligand_heavy_atoms": m["heavy"],
                     "protein_contacts_4.5A": m["contacts45"],
                     "self_pli": ys[0], "pli_cross_0.8": cross,
                     "binding_gate": binds,
                     "curve": [{"rmsd": x, "pli": y} for x, y in zip(xs, ys)]})

    out = work / f"gate_calibration_{args.mode}.json"
    out.write_text(json.dumps(rows, indent=2), encoding="utf-8")
    print(f"\nwrote {out}")

    crosses = [r["pli_cross_0.8"] for r in rows if r["pli_cross_0.8"]]
    if crosses:
        print(f"\npli_cross across {len(crosses)} ligands: "
              f"min {min(crosses):.2f}  median {sorted(crosses)[len(crosses)//2]:.2f}"
              f"  max {max(crosses):.2f} A")
        if max(crosses) < 1.5:
            print("=> LDDT-PLI binds first for EVERY ligand tested; "
                  f"effective RMSD budget is ~{min(crosses):.2f}-{max(crosses):.2f} A, "
                  "not 1.5 A.")
        else:
            print("=> the binding gate is NOT uniform across ligands.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
