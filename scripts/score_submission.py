"""Score a submission exactly the way the challenge does: all three gates.

A compound succeeds only if ALL of:
    BiSyRMSD < 1.5 A   (OpenStructure SCRMSDScorer)
    LDDT-PLI  > 0.8    (OpenStructure LDDTPLIScorer)
    PoseBusters pass

Rank on the leaderboard is the success rate, tie-broken by mean LDDT-PLI.

Two deliberate design choices:

* **The PoseBusters configuration the backend uses is not public.** The
  baseline reports quote both an 18-check `dock` pass rate and a full 22-check
  rate that adds formula / bonds / double-bond stereo / tetrahedral chirality
  against the input SMILES. Those differ by ~6-9 pp on the baselines, so which
  one gates matters. This harness reports the success rate under BOTH, giving a
  bracket rather than a false point estimate. Resolve the ambiguity before
  trusting either bound alone.

* **Ligand bond orders come from the SMILES**, via
  `AssignBondOrdersFromTemplate`, which is also what the official submission
  validator does. A compound whose LIG connectivity cannot be matched to its
  SMILES would be rejected at upload, so this harness reports that as its own
  failure mode rather than silently scoring it.

Usage:
  python score_submission.py --pred-dir preds/ --ref-dir refs/ \
      --smiles data/test_blinded.csv --out results/
"""
from __future__ import annotations

import argparse
import csv
import json
import pathlib
import subprocess
import sys
import tempfile

import gemmi
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem

WSL = r"C:\Windows\System32\wsl.exe"
PROJECT = pathlib.Path(__file__).resolve().parent.parent

RMSD_GATE = 1.5
PLI_GATE = 0.8

# PoseBusters' `dock` config emits 22 columns: the 18 physical/geometric checks
# quoted in the baseline reports plus 4 loading/sanity prerequisites. The
# `redock` config adds exactly the 4 identity-vs-reference checks below (giving
# the baselines' "22-check" figure), plus mol_true_loaded and its own 2 A RMSD
# check -- which we ignore, since BiSyRMSD is the official RMSD gate.
IDENTITY_CHECKS = [
    "molecular_formula",
    "molecular_bonds",
    "double_bond_stereochemistry",
    "tetrahedral_chirality",
]
# Excluded from the verdict: PoseBusters' own RMSD check duplicates (and is
# looser than) the official BiSyRMSD < 1.5 A gate. Matched as a substring
# because the column name carries non-ASCII characters ("rmsd_<=_2A").
PB_EXCLUDE_SUBSTR = "rmsd"


def ascii_safe(s: str) -> str:
    return s.encode("ascii", "replace").decode("ascii")


def to_wsl(p: pathlib.Path) -> str:
    p = p.resolve()
    return f"/mnt/{p.drive.rstrip(':').lower()}{p.as_posix()[len(p.drive):]}"


def split_complex(pdb: pathlib.Path, outdir: pathlib.Path) -> tuple[pathlib.Path, pathlib.Path]:
    """Write protein-only and LIG-only PDBs. Returns (protein, ligand).

    Hydrogens are stripped here deliberately. `Chem.MolFromPDBFile(...,
    removeHs=True, sanitize=False)` -- the call the official validator makes --
    does NOT actually remove hydrogens, because RDKit cannot strip them without
    sanitizing. A crystal ligand with modelled H therefore reaches
    AssignBondOrdersFromTemplate as a 35-atom graph against a 22-heavy-atom
    template, and either raises or (worse) matches the template onto a subgraph
    and silently passes. Removing H up front makes the comparison honest, and
    mirrors what a submission should contain: heavy atoms only.
    """
    st = gemmi.read_structure(str(pdb))
    st.setup_entities()
    st.remove_waters()
    st.remove_hydrogens()
    while len(st) > 1:
        del st[1]

    prot = gemmi.Structure()
    prot.cell, prot.spacegroup_hm = st.cell, st.spacegroup_hm
    pm = gemmi.Model("1")
    lig = gemmi.Structure()
    lig.cell, lig.spacegroup_hm = st.cell, st.spacegroup_hm
    lm = gemmi.Model("1")

    for chain in st[0]:
        pkeep, lkeep = [], []
        for res in chain:
            (lkeep if res.name == "LIG" else pkeep).append(res)
        if pkeep:
            ch = gemmi.Chain(chain.name)
            for r in pkeep:
                ch.add_residue(r)
            pm.add_chain(ch)
        if lkeep:
            ch = gemmi.Chain(chain.name)
            for r in lkeep:
                ch.add_residue(r)
            lm.add_chain(ch)

    prot.add_model(pm)
    lig.add_model(lm)
    prot.setup_entities()
    lig.setup_entities()
    pp = outdir / f"{pdb.stem}_protein.pdb"
    lp = outdir / f"{pdb.stem}_ligand.pdb"
    prot.write_pdb(str(pp))
    lig.write_pdb(str(lp))
    return pp, lp


def ligand_mol(lig_pdb: pathlib.Path, smiles: str):
    """LIG with bond orders from SMILES. Returns (mol, error_or_None)."""
    RDLogger.DisableLog("rdApp.*")
    ref = Chem.MolFromSmiles(smiles)
    if ref is None:
        return None, "unparseable SMILES"
    # RemoveAllHs, not RemoveHs: RemoveHs KEEPS a stereo-defining explicit
    # hydrogen (e.g. a guanidine imine written `[H]/N=C(/N)...`), which leaves
    # `ref` one atom larger than its own heavy-atom count and makes the
    # substructure match below raise -- a representational quirk reported as a
    # connectivity failure. Cost 25/193 templates in the library build before
    # it was found here too.
    ref = Chem.RemoveAllHs(ref)
    raw = Chem.MolFromPDBFile(str(lig_pdb), removeHs=True, sanitize=False)
    if raw is None:
        return None, "RDKit could not parse LIG residue"
    try:
        mol = AllChem.AssignBondOrdersFromTemplate(ref, raw)
    except ValueError:
        return None, "LIG connectivity does not match SMILES"
    return mol, None


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--pred-dir", required=True)
    ap.add_argument("--ref-dir", required=True)
    ap.add_argument("--smiles", required=True,
                    help="CSV with Molecule_Name,SMILES")
    ap.add_argument("--out", required=True)
    ap.add_argument("--skip-posebusters", action="store_true")
    args = ap.parse_args()

    pred_dir = pathlib.Path(args.pred_dir).resolve()
    ref_dir = pathlib.Path(args.ref_dir).resolve()
    out_dir = pathlib.Path(args.out).resolve()
    out_dir.mkdir(parents=True, exist_ok=True)

    smiles = {}
    with open(args.smiles, newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            smiles[row["Molecule_Name"]] = row["SMILES"]

    preds = sorted(pred_dir.glob("*.pdb"))
    pairs = []
    for p in preds:
        ref = ref_dir / p.name
        if ref.exists():
            pairs.append((p.stem, p, ref))
    print(f"{len(preds)} predictions, {len(pairs)} with a reference")
    if not pairs:
        raise SystemExit("no prediction/reference pairs found")

    # ---------------- OST gates (in WSL) ----------------
    jobs = [{"id": cid, "model": to_wsl(mp), "ref": to_wsl(rp)}
            for cid, mp, rp in pairs]
    jp, sp = out_dir / "ost_jobs.json", out_dir / "ost_scores.json"
    jp.write_text(json.dumps(jobs, indent=2), encoding="utf-8")
    inner = ("~/.local/bin/micromamba run -n ost python "
             f'"{to_wsl(PROJECT / "scripts" / "ost_score.py")}" '
             f'--jobs "{to_wsl(jp)}" --out "{to_wsl(sp)}"')
    print(f"running OpenStructure on {len(jobs)} complexes ...")
    r = subprocess.run([WSL, "-e", "bash", "-lc", inner],
                       text=True, capture_output=True)
    if not sp.exists():
        print(r.stdout); print(r.stderr, file=sys.stderr)
        raise SystemExit("OST scoring failed")
    ost = {s["id"]: s for s in json.loads(sp.read_text("utf-8"))}

    # ---------------- PoseBusters gate ----------------
    pb18: dict[str, bool] = {}
    pb22: dict[str, bool] = {}
    pb_err: dict[str, str] = {}
    pb_cols: list[str] = []
    if not args.skip_posebusters:
        from posebusters import PoseBusters
        # `redock` so the 4 identity-vs-reference checks are present; its own
        # RMSD column is dropped from the verdict (see PB_EXCLUDE).
        buster = PoseBusters(config="redock", max_workers=0)
        print(f"running PoseBusters on {len(pairs)} complexes ...")
        with tempfile.TemporaryDirectory() as td:
            tmp = pathlib.Path(td)
            pred_tmp, ref_tmp = tmp / "pred", tmp / "ref"
            pred_tmp.mkdir(), ref_tmp.mkdir()
            for cid, mp, rp in pairs:
                smi = smiles.get(cid)
                if smi is None:
                    pb_err[cid] = "no SMILES for this id"
                    pb18[cid] = pb22[cid] = False
                    continue
                try:
                    prot_p, lig_p = split_complex(mp, pred_tmp)
                    mol, err = ligand_mol(lig_p, smi)
                    if mol is None:
                        pb_err[cid] = err or "ligand build failed"
                        pb18[cid] = pb22[cid] = False
                        continue
                    # Prefer the 3D reference ligand as mol_true so the
                    # identity checks compare against the real molecule.
                    _, ref_lig_p = split_complex(rp, ref_tmp)
                    ref_mol, _ = ligand_mol(ref_lig_p, smi)
                    if ref_mol is None:
                        ref_mol = Chem.MolFromSmiles(smi)

                    df = buster.bust([mol], ref_mol, str(prot_p))
                    row = df.iloc[0].to_dict()
                    if not pb_cols:
                        pb_cols = list(row)
                    base = [k for k in row
                            if k not in IDENTITY_CHECKS
                            and PB_EXCLUDE_SUBSTR not in k.lower()]
                    pb18[cid] = all(bool(row[k]) for k in base)
                    missing = [k for k in IDENTITY_CHECKS if k not in row]
                    if missing:
                        pb_err[cid] = f"identity checks absent: {missing}"
                    pb22[cid] = pb18[cid] and all(
                        bool(row[k]) for k in IDENTITY_CHECKS if k in row)
                    if not pb18[cid]:
                        failed = [k for k in base if not bool(row[k])]
                        pb_err.setdefault(cid, "PB18 failed: " + ",".join(failed))
                    elif not pb22[cid]:
                        failed = [k for k in IDENTITY_CHECKS
                                  if k in row and not bool(row[k])]
                        pb_err.setdefault(cid, "PB22 failed: " + ",".join(failed))
                except Exception as e:  # noqa: BLE001
                    pb_err[cid] = f"{type(e).__name__}: {e}"
                    pb18[cid] = pb22[cid] = False
        if pb_cols:
            used = [k for k in pb_cols
                    if PB_EXCLUDE_SUBSTR not in k.lower()]
            print(f"PoseBusters `redock` returned {len(pb_cols)} columns; "
                  f"{len(used) - len(IDENTITY_CHECKS)} form the 18-check set, "
                  f"+{len(IDENTITY_CHECKS)} identity = 22-check set")
            print("   " + ascii_safe(", ".join(pb_cols)))
            missing = [c for c in IDENTITY_CHECKS if c not in pb_cols]
            if missing:
                print(f"   WARNING: identity checks absent: {missing}")

    # ---------------- combine ----------------
    rows = []
    for cid, _, _ in pairs:
        s = ost.get(cid, {})
        rmsd = s.get("BiSyRMSD", float("nan"))
        pli = s.get("LDDT-PLI", float("nan"))
        lp = s.get("LDDT-LP", float("nan"))
        evaluable = rmsd == rmsd and pli == pli
        # NaN is scored as a hard failure by the official pipeline
        if not evaluable:
            rmsd, pli, lp = 20.0, 0.0, 0.0
        g_r = rmsd < RMSD_GATE
        g_p = pli > PLI_GATE
        rows.append({
            "Molecule_Name": cid,
            "BiSyRMSD": rmsd, "LDDT-PLI": pli, "LDDT-LP": lp,
            "evaluable": evaluable,
            "rmsd_gate": g_r, "pli_gate": g_p,
            "pb18_gate": pb18.get(cid), "pb22_gate": pb22.get(cid),
            "pb_error": pb_err.get(cid, ""),
            "success_pb18": bool(g_r and g_p and pb18.get(cid, True)),
            "success_pb22": bool(g_r and g_p and pb22.get(cid, True)),
        })

    with open(out_dir / "per_compound.csv", "w", newline="",
              encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    n = len(rows)

    def frac(key):
        return 100.0 * sum(1 for r in rows if r[key]) / n

    mean = lambda k: sum(r[k] for r in rows) / n  # noqa: E731

    print()
    print(f"scored {n} compounds")
    print("-" * 52)
    print(f"  BiSyRMSD < {RMSD_GATE} passes : {frac('rmsd_gate'):6.1f} %  "
          f"({sum(1 for r in rows if r['rmsd_gate'])}/{n})")
    print(f"  LDDT-PLI  > {PLI_GATE} passes : {frac('pli_gate'):6.1f} %  "
          f"({sum(1 for r in rows if r['pli_gate'])}/{n})")
    if not args.skip_posebusters:
        print(f"  PoseBusters 18-check    : {frac('pb18_gate'):6.1f} %  "
              f"({sum(1 for r in rows if r['pb18_gate'])}/{n})")
        print(f"  PoseBusters 22-check    : {frac('pb22_gate'):6.1f} %  "
              f"({sum(1 for r in rows if r['pb22_gate'])}/{n})")
    print(f"  evaluable (not NaN)     : {frac('evaluable'):6.1f} %  "
          f"({sum(1 for r in rows if r['evaluable'])}/{n})")
    print("-" * 52)
    print(f"  SUCCESS RATE (pb18)     : {frac('success_pb18'):6.1f} %")
    print(f"  SUCCESS RATE (pb22)     : {frac('success_pb22'):6.1f} %")
    print(f"  mean LDDT-PLI           : {mean('LDDT-PLI'):6.3f}   (tiebreak)")
    print(f"  mean BiSyRMSD           : {mean('BiSyRMSD'):6.3f}")
    print(f"  mean LDDT-LP            : {mean('LDDT-LP'):6.3f}")

    errs = [r for r in rows if r["pb_error"]]
    if errs:
        print(f"\n  {len(errs)} ligand/PoseBusters errors, e.g.:")
        for r in errs[:5]:
            print(f"    {r['Molecule_Name']}: {r['pb_error']}")

    summary = {
        "n": n,
        "rmsd_gate_pct": frac("rmsd_gate"),
        "pli_gate_pct": frac("pli_gate"),
        "pb18_pct": frac("pb18_gate") if not args.skip_posebusters else None,
        "pb22_pct": frac("pb22_gate") if not args.skip_posebusters else None,
        "evaluable_pct": frac("evaluable"),
        "success_pb18_pct": frac("success_pb18"),
        "success_pb22_pct": frac("success_pb22"),
        "mean_LDDT_PLI": mean("LDDT-PLI"),
        "mean_BiSyRMSD": mean("BiSyRMSD"),
        "mean_LDDT_LP": mean("LDDT-LP"),
        "posebusters_dock_columns": pb_cols,
    }
    (out_dir / "summary.json").write_text(
        json.dumps(summary, indent=2), encoding="utf-8")
    print(f"\nwrote {out_dir / 'per_compound.csv'} and summary.json")
    return 0


if __name__ == "__main__":
    sys.exit(main())
