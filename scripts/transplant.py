"""Build a real template transplant, blind, and emit a submission PDB.

This exists to close the gap flagged in PLAN.md 7e: the 56 % forecast is based
on MCS-atom RMSD between two crystals, which is a proxy for the thing the
challenge actually gates on (whole-ligand BiSyRMSD + lDDT-PLI + PoseBusters).
The proxy could be wrong in either direction -- it ignores the error added by
embedding the non-core atoms, and it ignores that a correct core with a
misplaced tail still fails.

Blindness is the whole point, so the query contributes **its SMILES only**. Its
crystal coordinates are never read here; they exist solely as the reference the
scorer compares against afterwards.

Pipeline per query:

  1. Pick a template by a blind rule -- most shared atoms, tie-break least size
     disparity -- excluding any template that IS the query molecule (compared on
     canonical SMILES with and without stereo). The real 400 contain no exact
     match to a public ligand, so excluding them matches the real condition.
  2. MCS between query graph and template graph; the matched template atoms
     give a coordMap.
  3. Embed N conformers against that coordMap, MMFF-minimise each with the core
     atoms position-restrained.
  4. Choose among them with a rigid receptor: lowest clash against the
     template's own protein, tie-broken by core fidelity. This is the cheap
     stand-in for pocket minimisation, and it is honest -- selection among
     conformers uses only the receptor we are shipping.
  5. Write the template's receptor plus the posed ligand as chain C / LIG,
     heavy atoms only (mandatory; see 7b Finding 3).

The receptor shipped is the TEMPLATE's, not the query's, because that is what a
real pipeline has. Receptor-conformer error is therefore part of what gets
measured, which is correct.
"""
from __future__ import annotations

import argparse
import collections
import csv
import json
import pathlib
import sys

import gemmi
import numpy as np
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import AllChem, rdFingerprintGenerator

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
# `mcs_map` is re-exported because scripts/anchor_test/anchor_build.py and
# scripts/make_candidate_poses.py call `transplant.mcs_map`; they now get
# the enumerated pairing through the same name.
from mcs_pairing import mcs_map, mcs_map_detail, mcs_size  # noqa: E402,F401

RDLogger.DisableLog("rdApp.*")

TOP_K = 10
MCS_TIMEOUT = 5
N_CONF = 24
CLASH_CUT = 2.4          # A; ligand-protein heavy atom pair closer than this
CORE_FORCE = 100.0       # kcal/mol/A^2 restraint on mapped core atoms
RANDOM_SEED = 0xC0FFEE
MAX_TIED = 4             # geometrically indistinguishable pairings to try
MIN_CONF_PER_PAIRING = 6


def canon(smi: str, stereo: bool = True) -> str | None:
    m = Chem.MolFromSmiles(smi)
    if m is None:
        return None
    m = Chem.RemoveAllHs(m)
    if not stereo:
        Chem.RemoveStereochemistry(m)
    return Chem.MolToSmiles(m)


def receptor_cloud(pdb: pathlib.Path) -> np.ndarray:
    st = gemmi.read_structure(str(pdb))
    st.setup_entities()
    st.remove_hydrogens()
    pts = []
    for chain in st[0]:
        if chain.name == "C":
            continue
        for res in chain:
            for a in res:
                pts.append([a.pos.x, a.pos.y, a.pos.z])
    return np.array(pts, dtype=float)


def _pose_one(q0: Chem.Mol, tmol: Chem.Mol, prot: np.ndarray, pairs,
              n_conf: int):
    """Embed and score the query under ONE core correspondence.

    This is the original per-pairing pipeline, unchanged: embed against the
    grafted coordMap, restrained-MMFF with the core held, then select the
    conformer with the fewest receptor clashes, tie-broken on core fidelity.
    """
    qh = Chem.AddHs(Chem.Mol(q0))
    tconf = tmol.GetConformer()
    coord_map = {qi: tconf.GetAtomPosition(ti) for qi, ti in pairs}

    for k in range(n_conf):
        AllChem.EmbedMolecule(qh, coordMap=coord_map,
                              randomSeed=RANDOM_SEED + k,
                              useRandomCoords=True, clearConfs=(k == 0))
    if not qh.GetNumConformers():
        return None

    props = AllChem.MMFFGetMoleculeProperties(qh)
    best = None
    for cid in range(qh.GetNumConformers()):
        if props is not None:
            ff = AllChem.MMFFGetMoleculeForceField(qh, props, confId=cid)
            for qi, _ti in pairs:
                ff.MMFFAddPositionConstraint(qi, 0.0, CORE_FORCE)
            try:
                ff.Minimize(maxIts=800)
            except Exception:  # noqa: BLE001
                pass
        pos = qh.GetConformer(cid).GetPositions()
        # core fidelity: did the restraint hold the graft?
        cd = [np.linalg.norm(pos[qi] - np.array([coord_map[qi].x,
                                                 coord_map[qi].y,
                                                 coord_map[qi].z]))
              for qi, _ in pairs]
        core_rmsd = float(np.sqrt(np.mean(np.square(cd))))
        # clash against the rigid receptor we are shipping
        hv = [a.GetIdx() for a in qh.GetAtoms() if a.GetAtomicNum() > 1]
        L = pos[hv]
        if len(prot):
            d = np.linalg.norm(prot[:, None, :] - L[None, :, :], axis=2)
            n_clash = int((d < CLASH_CUT).sum())
            worst = float(d.min())
        else:
            n_clash, worst = 0, float("nan")
        key = (n_clash, core_rmsd)
        if best is None or key < best[0]:
            best = (key, cid, core_rmsd, n_clash, worst)

    key, cid, core_rmsd, n_clash, worst = best
    posed = Chem.Mol(qh)
    conf = Chem.Conformer(posed.GetConformer(cid))
    posed.RemoveAllConformers()
    posed.AddConformer(conf, assignId=True)
    posed = Chem.RemoveAllHs(posed)
    Chem.AssignStereochemistryFrom3D(posed)
    return {"key": key, "mol": posed, "core_rmsd": core_rmsd,
            "n_clash": n_clash, "min_prot_dist": worst,
            "n_conf": qh.GetNumConformers()}


def graft(qsmi: str, tmol: Chem.Mol, prot: np.ndarray):
    """Blind transplant. Returns dict with the posed mol and its diagnostics.

    ⭐ The core correspondence is now CHOSEN, not taken arbitrarily: every
    mapping the MCS admits is scored by how well a free query conformer's core
    superposes on the template's (`mcs_pairing`). Mappings that tie there are
    genuinely different poses but geometrically indistinguishable over the core
    alone, so each tied one is posed and the existing clash-based selection
    decides between them.

    ⛔ Cost stays flat on purpose: one conformer budget is SPLIT across the
    tied pairings (MAX_TIED x MIN_CONF_PER_PAIRING == N_CONF), because an
    embed under a coordMap is the expensive step and has hung for 70 min once.
    """
    q0 = Chem.MolFromSmiles(qsmi)
    if q0 is None:
        return {"ok": False, "why": "query_smiles_unparsable"}
    q0 = Chem.RemoveAllHs(q0)

    det = mcs_map_detail(q0, tmol)
    n_mcs = det["n_mcs"]
    if n_mcs < 3 or not det["pairs"]:
        return {"ok": False, "why": det["why"] or "no_mcs"}

    tied = det["tied"][:MAX_TIED]
    per = max(MIN_CONF_PER_PAIRING, N_CONF // max(len(tied), 1))

    best, rank = None, -1
    for i, pairs in enumerate(tied):
        got = _pose_one(q0, tmol, prot, pairs, per)
        if got is None:
            continue
        if best is None or got["key"] < best["key"]:
            best, rank = got, i
    if best is None:
        return {"ok": False, "why": "embed_failed", "n_mcs": n_mcs}

    return {"ok": True, "mol": best["mol"], "n_mcs": n_mcs,
            "core_rmsd": round(best["core_rmsd"], 3),
            "n_clash": best["n_clash"],
            "min_prot_dist": round(best["min_prot_dist"], 2),
            "n_conf": best["n_conf"],
            "n_map": det["n_map"], "n_tied": det["n_tied"],
            "mcs_rms": det["rms_best"],
            "mcs_rms_firstzip": det["rms_firstzip"],
            "pairing_rank": rank,
            "mapping_scored": int(det["scored"]),
            "stereo_out": Chem.MolToSmiles(best["mol"])}


def write_submission(template_pdb: pathlib.Path, mol: Chem.Mol,
                     out: pathlib.Path) -> None:
    """Template receptor + posed ligand as chain C / LIG, heavy atoms only."""
    st = gemmi.read_structure(str(template_pdb))
    st.setup_entities()
    st.remove_hydrogens()
    st.remove_ligands_and_waters()
    model = st[0]
    for i in range(len(model) - 1, -1, -1):
        if model[i].name == "C":
            del model[i]

    ch = gemmi.Chain("C")
    res = gemmi.Residue()
    res.name = "LIG"
    res.seqid = gemmi.SeqId(1, " ")
    res.het_flag = "H"
    pos = mol.GetConformer().GetPositions()
    counter: collections.Counter = collections.Counter()
    for i, a in enumerate(mol.GetAtoms()):
        el = a.GetSymbol()
        counter[el] += 1
        at = gemmi.Atom()
        at.name = f"{el.upper()}{counter[el]}"[:4]
        at.element = gemmi.Element(el)
        at.pos = gemmi.Position(*pos[i])
        at.occ = 1.0
        at.b_iso = 20.0
        res.add_atom(at)
    ch.add_residue(res)
    model.add_chain(ch)
    st.setup_entities()
    st.write_pdb(str(out))


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--library", required=True)
    ap.add_argument("--sdf", required=True)
    ap.add_argument("--aligned-dir", required=True)
    ap.add_argument("--ref-complex-dir", required=True)
    ap.add_argument("--queries", required=True,
                    help="text file of query entry ids, one per line")
    ap.add_argument("--out-dir", required=True)
    args = ap.parse_args()

    lib = json.load(open(args.library, encoding="utf-8"))
    out = pathlib.Path(args.out_dir).resolve()
    (out / "preds").mkdir(parents=True, exist_ok=True)
    (out / "refs").mkdir(parents=True, exist_ok=True)
    adir = pathlib.Path(args.aligned_dir).resolve()
    rdir = pathlib.Path(args.ref_complex_dir).resolve()

    tmols, tsmi, tsmi_ns = [], [], []
    for m in Chem.SDMolSupplier(args.sdf, removeHs=True):
        if m is None or int(m.GetProp("site")) != 0:
            continue
        tmols.append(m)
        mm = Chem.RemoveAllHs(Chem.Mol(m))
        tsmi.append(Chem.MolToSmiles(mm))
        m2 = Chem.RemoveAllHs(Chem.Mol(m))
        Chem.RemoveStereochemistry(m2)
        tsmi_ns.append(Chem.MolToSmiles(m2))
    gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
    tfps = [gen.GetFingerprint(m) for m in tmols]
    print(f"template pool: {len(tmols)}")

    lig_smiles = {}
    for r in csv.DictReader(open(pathlib.Path(args.library).parent /
                                 "library.csv", encoding="utf-8")):
        lig_smiles[r["entry"]] = r["smiles"]

    queries = [l.strip() for l in
               open(args.queries, encoding="utf-8").read().splitlines()
               if l.strip()]
    print(f"queries: {len(queries)}")

    rows, smi_rows = [], []
    for n, qe in enumerate(queries, 1):
        qsmi = lig_smiles.get(qe, "")
        rec = {"entry": qe, "query_smiles": qsmi, "template": "",
               "n_mcs": 0, "status": ""}
        if not qsmi:
            rec["status"] = "no_query_smiles"
            rows.append(rec)
            continue
        cq, cqn = canon(qsmi), canon(qsmi, False)

        # blind template selection, same molecule excluded (leakage control)
        qm = Chem.MolFromSmiles(qsmi)
        if qm is None:
            rec["status"] = "query_unparsable"
            rows.append(rec)
            continue
        qm = Chem.RemoveAllHs(qm)
        fp = gen.GetFingerprint(qm)
        sims = DataStructs.BulkTanimotoSimilarity(fp, tfps)
        order = sorted(range(len(tmols)), key=lambda j: -sims[j])
        best = None
        for j in order[:TOP_K * 3]:
            if tmols[j].GetProp("entry") == qe:
                continue
            if tsmi[j] == cq or tsmi_ns[j] == cqn:
                continue           # same molecule: leakage
            # Selection ranks on MCS SIZE and never uses the mapping, so
            # it must not pay for the geometry work (and this is cheaper than
            # the call it replaces).
            nm = mcs_size(qm, tmols[j])
            if nm < 3:
                continue
            disp = abs(qm.GetNumAtoms() - tmols[j].GetNumAtoms())
            key = (nm, -disp)
            if best is None or key > best[0]:
                best = (key, j, nm)
        if best is None:
            rec["status"] = "no_usable_template"
            rows.append(rec)
            continue
        _k, j, nm = best
        te = tmols[j].GetProp("entry")
        tpdb = adir / f"{te}.pdb"
        prot = receptor_cloud(tpdb)

        g = graft(qsmi, tmols[j], prot)
        rec.update({"template": te, "n_mcs": nm,
                    "template_code": tmols[j].GetProp("lig_code"),
                    "tanimoto": round(float(sims[j]), 3)})
        if not g["ok"]:
            rec["status"] = g["why"]
            rows.append(rec)
            continue
        rec.update({k: v for k, v in g.items()
                    if k in ("core_rmsd", "n_clash", "min_prot_dist",
                             "n_conf", "stereo_out", "n_map", "n_tied",
                             "mcs_rms", "mcs_rms_firstzip", "pairing_rank",
                             "mapping_scored")})
        rec["status"] = "ok"

        write_submission(tpdb, g["mol"], out / "preds" / f"{qe}.pdb")
        ref_src = rdir / f"{qe}.pdb"
        (out / "refs" / f"{qe}.pdb").write_bytes(ref_src.read_bytes())
        smi_rows.append({"Molecule_Name": qe, "SMILES": qsmi})
        rows.append(rec)
        print(f"  [{n}/{len(queries)}] {qe} <- {te} "
              f"n_mcs={nm} core={rec['core_rmsd']} clash={rec['n_clash']}")

    ok = [r for r in rows if r["status"] == "ok"]
    print()
    print(f"transplanted: {len(ok)}/{len(rows)}")
    bad = collections.Counter(r["status"] for r in rows
                              if r["status"] != "ok")
    for k, v in bad.most_common():
        print(f"  {k}: {v}")
    if ok:
        cr = np.array([r["core_rmsd"] for r in ok])
        cl = np.array([r["n_clash"] for r in ok])
        print(f"  core restraint held to median {np.median(cr):.3f} A "
              f"(max {cr.max():.3f})")
        print(f"  residual clashes < {CLASH_CUT} A: median {np.median(cl):.0f}, "
              f"{int((cl == 0).sum())}/{len(cl)} clash-free")

    with open(out / "transplant_log.csv", "w", newline="",
              encoding="utf-8") as fh:
        keys = ["entry", "template", "template_code", "n_mcs", "tanimoto",
                "core_rmsd", "n_clash", "min_prot_dist", "n_conf", "status",
                "n_map", "n_tied", "mcs_rms", "mcs_rms_firstzip",
                "pairing_rank", "mapping_scored",
                "query_smiles", "stereo_out"]
        w = csv.DictWriter(fh, fieldnames=keys, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    with open(out / "queries_smiles.csv", "w", newline="",
              encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=["Molecule_Name", "SMILES"])
        w.writeheader()
        w.writerows(smi_rows)
    print(f"wrote {out / 'preds'}, {out / 'refs'}, transplant_log.csv, "
          f"queries_smiles.csv")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
