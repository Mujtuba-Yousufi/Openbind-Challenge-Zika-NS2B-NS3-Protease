"""Size the NS2B / NaN exposure (PLAN.md §7b Finding 2).

The challenge's scorer returns NaN -- a hard failure -- when SCRMSDScorer and
LDDTPLIScorer pick chain mappings of different sizes, which was observed to
happen when the ligand makes no contact with the NS2B chain. That was n=2.
This measures the real rate over every public ZIKV NS2B-NS3 structure sharing
the challenge's two-chain construct topology.

Two numbers are produced:

  (a) **Measured, not assumed.** Every pool structure is self-scored through the
      actual scorer, so the NaN rate is observed rather than inferred from a
      contact count. That also tests whether "zero NS2B contact" really is the
      trigger, or only correlates with it.

  (b) **Per-compound projection onto the 400.** Each challenge compound's
      best-matching public co-crystal ligand (from template_coverage.csv) is
      used as its predictor: if that template's ligand misses NS2B in its own
      crystal, its close analogue probably will too. This is sharper than a
      size-based rate because the challenge set is congeneric with the pool.
      A size-binned rate is reported alongside as a cross-check.
"""
from __future__ import annotations

import argparse
import csv
import json
import pathlib
import subprocess
import sys

import gemmi
import numpy as np

WSL = r"C:\Windows\System32\wsl.exe"
PROJECT = pathlib.Path(__file__).resolve().parent.parent
CUTOFFS = (4.0, 4.5, 5.0)


def to_wsl(p: pathlib.Path) -> str:
    p = p.resolve()
    return f"/mnt/{p.drive.rstrip(':').lower()}{p.as_posix()[len(p.drive):]}"


def run(cmd, **kw):
    return subprocess.run(cmd, text=True, capture_output=True, **kw)


def measure(pdb: pathlib.Path) -> dict:
    """Ligand heavy atoms and per-chain contact counts at several cutoffs."""
    st = gemmi.read_structure(str(pdb))
    st.setup_entities()
    st.remove_hydrogens()
    lig, chains = [], {}
    for chain in st[0]:
        pts = []
        for res in chain:
            hv = [[a.pos.x, a.pos.y, a.pos.z] for a in res]
            (lig if res.name == "LIG" else pts).extend(hv)
        if pts:
            chains[chain.name] = np.array(pts)
    L = np.array(lig)
    out = {"ligand_heavy_atoms": len(L), "n_protein_chains": len(chains)}
    for name, cloud in chains.items():
        d = np.linalg.norm(cloud[:, None, :] - L[None, :, :], axis=2)
        mins = d.min(axis=1)
        for c in CUTOFFS:
            out[f"contacts_{name}_{c}"] = int((mins <= c).sum())
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--pool-dir", required=True)
    ap.add_argument("--templates", required=True)
    ap.add_argument("--coverage", required=True)
    ap.add_argument("--challenge", required=True)
    ap.add_argument("--workdir", required=True)
    ap.add_argument("--skip-ost", action="store_true")
    args = ap.parse_args()

    work = pathlib.Path(args.workdir).resolve()
    (work / "complexes").mkdir(parents=True, exist_ok=True)
    py = str(PROJECT / ".venv" / "Scripts" / "python.exe")
    conv = str(PROJECT / "scripts" / "make_submission_pdb.py")

    cifs = sorted(pathlib.Path(args.pool_dir).resolve().glob("*.cif"))
    print(f"pool: {len(cifs)} structures")

    rows, build_fail = [], []
    for i, cif in enumerate(cifs, 1):
        code = cif.stem
        dest = work / "complexes" / f"{code}.pdb"
        r = run([py, "-I", conv, "--cif", str(cif), "--out", str(dest)])
        if r.returncode != 0 or not dest.exists():
            build_fail.append((code, r.stderr.strip().splitlines()[-1][:90]
                               if r.stderr.strip() else "unknown"))
            continue
        try:
            m = measure(dest)
        except Exception as e:  # noqa: BLE001
            build_fail.append((code, f"measure: {type(e).__name__}"))
            continue
        m["entry"] = code
        m["pdb"] = str(dest)
        rows.append(m)
        if i % 40 == 0:
            print(f"  built {i}/{len(cifs)}", file=sys.stderr)

    print(f"built {len(rows)}; {len(build_fail)} failed")
    for c, why in build_fail[:10]:
        print(f"    {c}: {why}")

    # keep only the two-chain cases (A = NS2B, B = NS3)
    two = [r for r in rows if r["n_protein_chains"] == 2]
    one = [r for r in rows if r["n_protein_chains"] == 1]
    print(f"two-chain (challenge topology): {len(two)};  "
          f"single-chain fusion: {len(one)} (excluded)")

    # ---------- (a) measured NaN rate ----------
    nan_by_entry: dict[str, bool] = {}
    if not args.skip_ost and two:
        jobs = [{"id": r["entry"], "model": to_wsl(pathlib.Path(r["pdb"])),
                 "ref": to_wsl(pathlib.Path(r["pdb"]))} for r in two]
        jp, sp = work / "pool_jobs.json", work / "pool_scores.json"
        jp.write_text(json.dumps(jobs, indent=2), encoding="utf-8")
        inner = ("~/.local/bin/micromamba run -n ost python "
                 f'"{to_wsl(PROJECT / "scripts" / "ost_score.py")}" '
                 f'--jobs "{to_wsl(jp)}" --out "{to_wsl(sp)}"')
        print(f"self-scoring {len(jobs)} complexes through the real scorer ...")
        rr = run([WSL, "-e", "bash", "-lc", inner])
        if not sp.exists():
            print(rr.stdout); print(rr.stderr[-2000:], file=sys.stderr)
            raise SystemExit("OST scoring failed")
        for s in json.loads(sp.read_text("utf-8")):
            v = s["LDDT-PLI"]
            nan_by_entry[s["id"]] = (v != v)

    for r in two:
        r["nan"] = nan_by_entry.get(r["entry"])
        r["ns2b_contacts"] = r.get("contacts_A_4.5", 0)
        r["ns3_contacts"] = r.get("contacts_B_4.5", 0)

    with open(work / "pool_measurements.csv", "w", newline="",
              encoding="utf-8") as fh:
        keys = ["entry", "ligand_heavy_atoms", "ns2b_contacts",
                "ns3_contacts", "nan"] + [f"contacts_A_{c}" for c in CUTOFFS]
        w = csv.DictWriter(fh, fieldnames=keys, extrasaction="ignore")
        w.writeheader()
        w.writerows(two)

    scored = [r for r in two if r["nan"] is not None]
    if scored:
        n_nan = sum(1 for r in scored if r["nan"])
        zero = [r for r in scored if r["ns2b_contacts"] == 0]
        n_zero_nan = sum(1 for r in zero if r["nan"])
        nonzero_nan = [r for r in scored
                       if r["ns2b_contacts"] > 0 and r["nan"]]
        print()
        print("=== (a) MEASURED through the real scorer ===")
        print(f"  NaN: {n_nan}/{len(scored)}  ({100*n_nan/len(scored):.1f} %)")
        print(f"  zero NS2B contact (4.5 A): {len(zero)}/{len(scored)}  "
              f"({100*len(zero)/len(scored):.1f} %)")
        print(f"  of those zero-contact, NaN: {n_zero_nan}/{len(zero)}"
              + (f"  ({100*n_zero_nan/len(zero):.0f} %)" if zero else ""))
        print(f"  NaN despite NS2B contact > 0: {len(nonzero_nan)}"
              + (f"  -> {[r['entry'] for r in nonzero_nan][:8]}"
                 if nonzero_nan else ""))
        if zero and n_zero_nan == len(zero) and not nonzero_nan:
            print("  => zero NS2B contact is NECESSARY AND SUFFICIENT. "
                  "CONFIRMED at this n.")
        elif nonzero_nan:
            print("  => zero NS2B contact is NOT the whole story.")

        print()
        print("  NaN rate by ligand size:")
        bins = [(0, 12), (13, 16), (17, 20), (21, 24), (25, 28), (29, 100)]
        size_rate = {}
        for lo, hi in bins:
            sel = [r for r in scored if lo <= r["ligand_heavy_atoms"] <= hi]
            if not sel:
                continue
            k = sum(1 for r in sel if r["nan"])
            z = sum(1 for r in sel if r["ns2b_contacts"] == 0)
            size_rate[(lo, hi)] = k / len(sel)
            print(f"    {lo:3d}-{hi:<3d} HA : NaN {k:3d}/{len(sel):<3d} "
                  f"({100*k/len(sel):5.1f} %)   zero-NS2B {z:3d}/{len(sel)}")
    else:
        size_rate = {}

    # ---------- (b) per-compound projection onto the 400 ----------
    tdata = json.load(open(args.templates, encoding="utf-8"))
    lig2entries: dict[str, list[str]] = {}
    for entry, _d, code in tdata["pairs"]:
        lig2entries.setdefault(code, []).append(entry)
    by_entry = {r["entry"]: r for r in two}

    cov = list(csv.DictReader(open(args.coverage, encoding="utf-8")))
    chal = {r["Molecule_Name"]: r for r in
            csv.DictReader(open(args.challenge, encoding="utf-8"))}

    at_risk, safe, unknown = [], [], []
    for r in cov:
        lig = r.get("best_template_lig")
        ents = [e for e in lig2entries.get(lig, []) if e in by_entry]
        if not ents:
            unknown.append(r["Molecule_Name"])
            continue
        # if any crystal of that template ligand shows NS2B contact, treat the
        # chemotype as reaching NS2B
        touches = any(by_entry[e]["ns2b_contacts"] > 0 for e in ents)
        (safe if touches else at_risk).append(r["Molecule_Name"])

    n = len(cov)
    print()
    print("=== (b) PROJECTION onto the 400 via best-matching template ===")
    print(f"  predicted to REACH NS2B (safe with full construct): "
          f"{len(safe)}/{n}  ({100*len(safe)/n:.1f} %)")
    print(f"  predicted to MISS NS2B (NaN risk):                  "
          f"{len(at_risk)}/{n}  ({100*len(at_risk)/n:.1f} %)")
    print(f"  no usable template in the two-chain pool:           "
          f"{len(unknown)}/{n}  ({100*len(unknown)/n:.1f} %)")
    if at_risk:
        print(f"  e.g. {at_risk[:12]}")

    # size-binned cross-check against the challenge's own size distribution
    if size_rate:
        def ha(name):
            smi = chal.get(name, {}).get("SMILES", "")
            from rdkit import Chem, RDLogger
            RDLogger.DisableLog("rdApp.*")
            m = Chem.MolFromSmiles(smi)
            return m.GetNumHeavyAtoms() if m else None

        exp = 0.0
        counted = 0
        for r in cov:
            h = ha(r["Molecule_Name"])
            if h is None:
                continue
            for (lo, hi), rate in size_rate.items():
                if lo <= h <= hi:
                    exp += rate
                    counted += 1
                    break
        print()
        print(f"  size-binned cross-check: expected NaN count over {counted} "
              f"compounds = {exp:.1f}  ({100*exp/max(counted,1):.1f} %)")

    json.dump({"at_risk": at_risk, "safe": safe, "unknown": unknown,
               "size_rate": {f"{lo}-{hi}": v
                             for (lo, hi), v in size_rate.items()}},
              open(work / "exposure.json", "w"), indent=2)
    print(f"\nwrote {work / 'pool_measurements.csv'} and exposure.json")
    return 0


if __name__ == "__main__":
    sys.exit(main())
