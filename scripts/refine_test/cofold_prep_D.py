"""Refinement test on CO-FOLDED receptors -- the case that actually applies.

For every benchmark pose: split the predicted complex, rebuild the ligand with
bond orders from SMILES, and work out the transform that puts the PREDICTED
protein onto the CRYSTAL protein using POCKET CA only (a global fit is swamped
by the flexible NS2B arm -- see cross_engine2.py).  Ligand RMSD is then
measured in the crystal frame, which is what BiSyRMSD does.

The predictions are renumbered from 1 and carry extra expression residues, so
chains are paired by a per-chain SEQUENCE offset, never by residue number.
"""
from __future__ import annotations
import csv, io, json, pathlib, sys, tempfile
import numpy as np
import gemmi
from rdkit import Chem, RDLogger
RDLogger.DisableLog("rdApp.*")

PROJ = pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0, str(PROJ / "scripts"))
from score_submission import split_complex, ligand_mol   # noqa: E402

BENCH = pathlib.Path("<WINHOME>/boltz_bench")
ALIGNED = PROJ / "data" / "library" / "aligned"
LIGSDF = PROJ / "data" / "library" / "ligands"
HERE = pathlib.Path(__file__).resolve().parent / "cfd"
ARMS = [BENCH / "armD" / "out" / "boltz_results_inputs" / "predictions",
        BENCH / "armD2" / "out" / "boltz_results_inputs" / "predictions"]
N_SAMPLES = 5
POCKET_R = 12.0
FIT_MAX = 1.0
MIN_IDENT = 0.90


def chain_res(path: pathlib.Path) -> dict:
    """chain -> list of (resnum, one-letter code, CA coord)."""
    st = gemmi.read_structure(str(path))
    st.setup_entities()
    st.remove_waters()
    out = {}
    for chain in st[0]:
        rows = []
        for res in chain:
            if res.name == "LIG":
                continue
            a = res.find_atom("CA", "*")
            if a is None:
                continue
            info = gemmi.find_tabulated_residue(res.name)
            code = info.one_letter_code.upper() if info else "X"
            rows.append((res.seqid.num, code,
                         np.array([a.pos.x, a.pos.y, a.pos.z])))
        if rows:
            out[chain.name] = rows
    return out


def best_offset(ref_rows, pred_rows):
    """o such that ref_num == pred_num + o, by sequence identity."""
    pred = {n: c for n, c, _ in pred_rows}
    ref = {n: c for n, c, _ in ref_rows}
    lo = min(ref) - max(pred)
    hi = max(ref) - min(pred)
    best, best_id, best_n = None, 0.0, 0
    for o in range(lo, hi + 1):
        hit = tot = 0
        for n, c in ref.items():
            p = pred.get(n - o)
            if p is None:
                continue
            tot += 1
            hit += (p == c)
        if tot >= 20 and hit / tot > best_id:
            best, best_id, best_n = o, hit / tot, tot
    return best, best_id, best_n


def kabsch(P, Q):
    pc, qc = P.mean(0), Q.mean(0)
    U, S, Vt = np.linalg.svd((P - pc).T @ (Q - qc))
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    R = Vt.T @ np.diag([1.0, 1.0, d]) @ U.T
    return R, qc - R @ pc


def main() -> int:
    HERE.mkdir(parents=True, exist_ok=True)
    (HERE / "rec").mkdir(exist_ok=True)
    (HERE / "lig").mkdir(exist_ok=True)

    smi = {r["entry"]: r["smiles"] for r in
           csv.DictReader(io.open(PROJ / "data/library/library.csv", encoding="utf-8"))}

    man, skip = [], {}

    def note(k):
        skip[k] = skip.get(k, 0) + 1

    tmp = pathlib.Path(tempfile.mkdtemp())
    for pred_root in ARMS:
        for d in sorted(pred_root.iterdir()):
            if not d.is_dir():
                continue
            name = d.name
            entry = name.split("_")[0]
            refp, refl = ALIGNED / (entry + ".pdb"), LIGSDF / (entry + ".sdf")
            if not refp.is_file() or not refl.is_file() or entry not in smi:
                note("no reference")
                continue
            ref_mol = Chem.MolFromMolFile(str(refl), removeHs=True, sanitize=True)
            if ref_mol is None:
                note("ref ligand unparseable")
                continue
            ref_ch = chain_res(refp)
            ref_cen = np.array(ref_mol.GetConformer().GetPositions()).mean(0)
            pocket = [(ch, n) for ch, rows in ref_ch.items() for n, _, xyz in rows
                      if np.linalg.norm(xyz - ref_cen) <= POCKET_R]
            if len(pocket) < 20:
                note("pocket too small")
                continue
            ref_xyz = {(ch, n): xyz for ch, rows in ref_ch.items()
                       for n, _, xyz in rows}
            Chem.MolToMolFile(ref_mol, str(HERE / "lig" / (entry + "_REF.sdf")))

            for k in range(N_SAMPLES):
                pdb = d / ("%s_model_%d.pdb" % (name, k))
                if not pdb.is_file():
                    note("missing model")
                    continue
                tag = "%s_s%d" % (name, k)
                try:
                    prot_p, lig_p = split_complex(pdb, tmp)
                except Exception:                              # noqa: BLE001
                    note("split failed")
                    continue
                mol, err = ligand_mol(lig_p, smi[entry])
                if mol is None:
                    note(err or "ligand build failed")
                    continue
                pred_ch = chain_res(prot_p)
                P, Q = [], []
                for ch in ref_ch:
                    if ch not in pred_ch:
                        continue
                    o, ident, _ = best_offset(ref_ch[ch], pred_ch[ch])
                    if o is None or ident < MIN_IDENT:
                        continue
                    px = {n: xyz for n, _, xyz in pred_ch[ch]}
                    for c2, n in pocket:
                        if c2 != ch:
                            continue
                        if (n - o) in px:
                            P.append(px[n - o])
                            Q.append(ref_xyz[(ch, n)])
                if len(P) < 20:
                    note("pocket not paired")
                    continue
                P, Q = np.array(P), np.array(Q)
                R, t = kabsch(P, Q)
                fit = float(np.sqrt((((P @ R.T) + t - Q) ** 2).sum(1).mean()))
                if fit > FIT_MAX:
                    note("fit rmsd > %.1f" % FIT_MAX)
                    continue
                prot_p.replace(HERE / "rec" / (tag + ".pdb"))
                Chem.MolToMolFile(mol, str(HERE / "lig" / (tag + ".sdf")))
                man.append(dict(tag=tag, name=name, entry=entry, sample=k,
                                fit=round(fit, 3), n_pocket=len(P),
                                R=R.tolist(), t=t.tolist()))
    io.open(HERE / "manifest.json", "w", encoding="utf-8").write(json.dumps(man))
    print("prepared %d poses over %d complexes"
          % (len(man), len({m["name"] for m in man})))
    if man:
        f = np.array([m["fit"] for m in man])
        print("pocket CA fit: median %.3f A, max %.3f A" % (np.median(f), f.max()))
    for k2, v in sorted(skip.items(), key=lambda x: -x[1]):
        print("  skipped %-28s %d" % (k2, v))
    return 0


raise SystemExit(main())
