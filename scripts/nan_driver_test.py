"""Is the chain-mapping NaN driven by OUR model's pose or by the HIDDEN reference's?

This decides whether the NaN is controllable.

  - If the **reference** pose drives it, then any compound whose *true* pose
    misses NS2B forfeits for everyone submitting the full construct, and the
    only defence is to predict which compounds those are and ship NS3-only for
    them.
  - If the **model** pose drives it, we control it directly: a prediction that
    happens to touch NS2B is scoreable regardless of the truth.

Method: take a structure whose ligand makes zero NS2B contact (so the full
construct NaNs), translate the ligand toward the NS2B chain until it does make
contact, then score both mixed combinations:

    model = moved (contacts NS2B)   vs  reference = original (no contact)
    model = original (no contact)   vs  reference = moved (contacts NS2B)

The moved pose is deliberately wrong by several Angstrom -- this asks only
whether the pair is *scoreable*, not whether it is accurate.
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


def to_wsl(p: pathlib.Path) -> str:
    p = p.resolve()
    return f"/mnt/{p.drive.rstrip(':').lower()}{p.as_posix()[len(p.drive):]}"


def clouds(pdb: pathlib.Path):
    st = gemmi.read_structure(str(pdb))
    st.setup_entities()
    st.remove_hydrogens()
    lig, ch = [], {}
    for chain in st[0]:
        pts = []
        for res in chain:
            hv = [[a.pos.x, a.pos.y, a.pos.z] for a in res]
            (lig if res.name == "LIG" else pts).extend(hv)
        if pts:
            ch[chain.name] = np.array(pts)
    return st, np.array(lig), ch


def move_toward(pdb: pathlib.Path, out: pathlib.Path, target_chain: str,
                want: float = 3.8) -> tuple[float, float]:
    """Translate LIG toward `target_chain` until min distance <= want.

    Returns (displacement applied, resulting min distance).
    """
    st, L, ch = clouds(pdb)
    T = ch[target_chain]
    # direction: from ligand centroid toward the nearest atom of target chain
    d = np.linalg.norm(T[:, None, :] - L[None, :, :], axis=2)
    j = int(np.unravel_index(np.argmin(d), d.shape)[0])
    start_min = float(d.min())
    direction = T[j] - L.mean(axis=0)
    direction = direction / np.linalg.norm(direction)
    shift_len = max(0.0, start_min - want)

    st2 = gemmi.read_structure(str(pdb))
    st2.setup_entities()
    v = direction * shift_len
    for chain in st2[0]:
        for res in chain:
            if res.name != "LIG":
                continue
            for a in res:
                a.pos = gemmi.Position(a.pos.x + v[0], a.pos.y + v[1],
                                       a.pos.z + v[2])
    st2.write_pdb(str(out))

    _, L2, ch2 = clouds(out)
    d2 = np.linalg.norm(ch2[target_chain][:, None, :] - L2[None, :, :], axis=2)
    return shift_len, float(d2.min())


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--complexes", nargs="+", required=True,
                    help="full-construct PDBs whose ligand misses NS2B")
    ap.add_argument("--workdir", required=True)
    ap.add_argument("--ns2b-chain", default="A")
    args = ap.parse_args()

    work = pathlib.Path(args.workdir).resolve()
    work.mkdir(parents=True, exist_ok=True)

    jobs, notes = [], {}
    for c in args.complexes:
        orig = pathlib.Path(c).resolve()
        code = orig.stem
        moved = work / f"{code}_moved.pdb"
        shift, newmin = move_toward(orig, moved, args.ns2b_chain)
        notes[code] = {"shift_A": round(shift, 2),
                       "min_dist_to_NS2B_after": round(newmin, 2)}
        print(f"{code}: shifted ligand {shift:.2f} A toward chain "
              f"{args.ns2b_chain}; min distance now {newmin:.2f} A")
        for mname, mp in (("orig", orig), ("moved", moved)):
            for rname, rp in (("orig", orig), ("moved", moved)):
                jobs.append({"id": f"{code}|m={mname}|r={rname}",
                             "model": to_wsl(mp), "ref": to_wsl(rp)})

    jp, sp = work / "driver_jobs.json", work / "driver_scores.json"
    jp.write_text(json.dumps(jobs, indent=2), encoding="utf-8")
    inner = ("~/.local/bin/micromamba run -n ost python "
             f'"{to_wsl(PROJECT / "scripts" / "ost_score.py")}" '
             f'--jobs "{to_wsl(jp)}" --out "{to_wsl(sp)}"')
    print(f"\nscoring {len(jobs)} combinations ...")
    r = subprocess.run([WSL, "-e", "bash", "-lc", inner],
                       text=True, capture_output=True)
    if not sp.exists():
        print(r.stdout); print(r.stderr[-1500:], file=sys.stderr)
        raise SystemExit("OST scoring failed")
    sc = {s["id"]: s for s in json.loads(sp.read_text("utf-8"))}

    def cell(code, m, rr):
        s = sc.get(f"{code}|m={m}|r={rr}")
        if not s:
            return "  --   "
        v = s["LDDT-PLI"]
        return "  NaN  " if v != v else f"{v:.3f}  "

    print()
    print(f"{'entry':<8} {'m=orig/r=orig':>14} {'m=moved/r=orig':>15} "
          f"{'m=orig/r=moved':>15} {'m=moved/r=moved':>16}")
    print("-" * 76)
    verdicts = []
    for code in notes:
        print(f"{code:<8} {cell(code,'orig','orig'):>14} "
              f"{cell(code,'moved','orig'):>15} "
              f"{cell(code,'orig','moved'):>15} "
              f"{cell(code,'moved','moved'):>16}")

        def isnan(m, rr):
            s = sc.get(f"{code}|m={m}|r={rr}")
            return s is None or s["LDDT-PLI"] != s["LDDT-PLI"]

        # model fixed it: moved model against original reference now scores
        model_fix = not isnan("moved", "orig")
        ref_fix = not isnan("orig", "moved")
        verdicts.append((code, model_fix, ref_fix))

    print()
    mf = sum(1 for _, m, _ in verdicts if m)
    rf = sum(1 for _, _, r_ in verdicts if r_)
    print(f"moving the MODEL's ligand into NS2B contact made it scoreable: "
          f"{mf}/{len(verdicts)}")
    print(f"moving the REFERENCE's ligand into NS2B contact made it scoreable: "
          f"{rf}/{len(verdicts)}")
    if mf == len(verdicts) and rf == len(verdicts):
        print("=> EITHER side reaching NS2B is enough. The NaN needs BOTH "
              "poses to miss NS2B, so our own pose partly controls it.")
    elif rf == len(verdicts) and mf == 0:
        print("=> REFERENCE-DRIVEN. We cannot fix it with our pose; only "
              "shipping NS3-only avoids it.")
    elif mf == len(verdicts) and rf == 0:
        print("=> MODEL-DRIVEN. Our pose alone decides scoreability.")
    else:
        print("=> mixed / inconsistent across entries; inspect per-entry.")

    (work / "driver_verdict.json").write_text(json.dumps(
        {"notes": notes,
         "verdicts": [{"entry": c, "model_fix": m, "ref_fix": r_}
                      for c, m, r_ in verdicts]}, indent=2), encoding="utf-8")
    return 0


if __name__ == "__main__":
    sys.exit(main())
