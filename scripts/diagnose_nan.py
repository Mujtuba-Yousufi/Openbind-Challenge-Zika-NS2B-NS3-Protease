"""When does the official scorer return NaN, and can we avoid it?

`score_single_structure` raises `ValueError("Chain mapping mismatch")` when
SCRMSDScorer and LDDTPLIScorer settle on chain mappings of different sizes --
observed as {'B':'B'} vs {'A':'A','B':'B'} on a 2-chain NS2B+NS3 complex. NaN
is scored as a hard failure, so this costs the compound outright regardless of
how good the pose is.

Hypothesis: it fires when the ligand makes no contact with the NS2B chain, so
SCRMSD's binding-site selection drops NS2B while LDDT-PLI keeps it.

This script tests the 2x2 of {model, reference} x {NS2B+NS3, NS3-only} for each
structure, and reports each ligand's NS2B contact count. That separates:
  - whether the NaN is driven by the model, the reference, or both
  - whether dropping NS2B from *our* submission avoids it (which we control)
    even when the reference keeps NS2B (which we do not control)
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


def run(cmd, **kw):
    return subprocess.run(cmd, text=True, capture_output=True, **kw)


def chain_contacts(pdb: pathlib.Path, cutoff: float = 4.5) -> dict[str, int]:
    """Protein heavy atoms per chain within `cutoff` of LIG."""
    st = gemmi.read_structure(str(pdb))
    st.setup_entities()
    lig, chains = [], {}
    for chain in st[0]:
        pts = []
        for res in chain:
            hv = [[a.pos.x, a.pos.y, a.pos.z] for a in res
                  if a.element != gemmi.Element("H")]
            (lig if res.name == "LIG" else pts).extend(hv)
        if pts:
            chains[chain.name] = np.array(pts)
    L = np.array(lig)
    out = {}
    for name, cloud in chains.items():
        d = np.linalg.norm(cloud[:, None, :] - L[None, :, :], axis=2)
        out[name] = int((d.min(axis=1) <= cutoff).sum())
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--cifs", nargs="+", required=True)
    ap.add_argument("--workdir", required=True)
    args = ap.parse_args()

    work = pathlib.Path(args.workdir).resolve()
    work.mkdir(parents=True, exist_ok=True)
    py = str(PROJECT / ".venv" / "Scripts" / "python.exe")
    conv = str(PROJECT / "scripts" / "make_submission_pdb.py")

    jobs, info = [], {}
    for cif in args.cifs:
        cif = pathlib.Path(cif).resolve()
        code = cif.stem
        built = {}
        for mode in ("auto", "ns3"):
            out = work / f"{code}_{mode}.pdb"
            r = run([py, "-I", conv, "--cif", str(cif), "--out", str(out),
                     "--protein-chains", mode])
            if r.returncode != 0:
                print(f"!! {code}/{mode}: {r.stderr.strip()[-200:]}")
                continue
            built[mode] = out
        if "auto" not in built:
            continue
        cc = chain_contacts(built["auto"])
        info[code] = {"contacts": cc, "built": built}
        for mmode, mpath in built.items():
            for rmode, rpath in built.items():
                jid = f"{code}|m={mmode}|r={rmode}"
                jobs.append({"id": jid, "model": to_wsl(mpath),
                             "ref": to_wsl(rpath)})

    jp, sp = work / "nan_jobs.json", work / "nan_scores.json"
    jp.write_text(json.dumps(jobs, indent=2), encoding="utf-8")
    inner = ("~/.local/bin/micromamba run -n ost python "
             f'"{to_wsl(PROJECT / "scripts" / "ost_score.py")}" '
             f'--jobs "{to_wsl(jp)}" --out "{to_wsl(sp)}"')
    print(f"scoring {len(jobs)} model/reference combinations in WSL ...")
    r = run([WSL, "-e", "bash", "-lc", inner])
    if not sp.exists():
        print(r.stdout); print(r.stderr, file=sys.stderr)
        raise SystemExit("OST scoring failed")
    sc = {s["id"]: s for s in json.loads(sp.read_text("utf-8"))}

    def cell(code, m, rr):
        s = sc.get(f"{code}|m={m}|r={rr}")
        if not s:
            return "  --  "
        v = s["LDDT-PLI"]
        return " NaN  " if v != v else f"{v:.3f} "

    print()
    print("self-scores (model and reference built the same way).")
    print("A = NS2B contacts with LIG, B = NS3 contacts (4.5 A).")
    print()
    print(f"{'ref':<7} {'ligHA':>5} {'A(NS2B)':>8} {'B(NS3)':>7}   "
          f"{'m=AB/r=AB':>10} {'m=NS3/r=AB':>11} {'m=AB/r=NS3':>11} "
          f"{'m=NS3/r=NS3':>12}")
    print("-" * 86)
    rows = []
    for code, d in info.items():
        cc = d["contacts"]
        a, b = cc.get("A", 0), cc.get("B", 0)
        st = gemmi.read_structure(str(d["built"]["auto"]))
        st.setup_entities()
        nha = sum(1 for ch in st[0] for res in ch if res.name == "LIG"
                  for a_ in res if a_.element != gemmi.Element("H"))
        print(f"{code:<7} {nha:>5} {a:>8} {b:>7}   "
              f"{cell(code,'auto','auto'):>10} {cell(code,'ns3','auto'):>11} "
              f"{cell(code,'auto','ns3'):>11} {cell(code,'ns3','ns3'):>12}")
        rows.append({"ref": code, "ligand_heavy_atoms": nha,
                     "ns2b_contacts": a, "ns3_contacts": b,
                     "scores": {k: sc.get(f"{code}|{k}")
                                for k in [f"m={m}|r={r}" for m in ("auto", "ns3")
                                          for r in ("auto", "ns3")]}})

    (work / "nan_diagnosis.json").write_text(
        json.dumps(rows, indent=2), encoding="utf-8")
    print()
    nan_auto = [r["ref"] for r in rows
                if (r["scores"].get("m=auto|r=auto") or {}).get("LDDT-PLI", 1) != (r["scores"].get("m=auto|r=auto") or {}).get("LDDT-PLI", 1)]
    print(f"NaN with the full construct (m=AB/r=AB): "
          f"{len(nan_auto)}/{len(rows)}  {nan_auto}")
    zero_ns2b = [r["ref"] for r in rows if r["ns2b_contacts"] == 0]
    print(f"ligands with ZERO NS2B contact: {len(zero_ns2b)}/{len(rows)}  "
          f"{zero_ns2b}")
    if set(nan_auto) == set(zero_ns2b) and nan_auto:
        print("=> NaN fires exactly when the ligand does not touch NS2B. "
              "CONFIRMED.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
