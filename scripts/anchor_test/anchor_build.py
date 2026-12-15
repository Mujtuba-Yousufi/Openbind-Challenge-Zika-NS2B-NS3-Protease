"""Analogue anchoring on the BLINDED 400, routed by MCS to a public co-crystal.

Reuses scripts/transplant.py's graft machinery unchanged except for CLASH_CUT,
which was my own bug: 2.4 A is below PoseBusters' ~0.75 x vdW sum (~2.55 A C-C),
so conformer selection shipped poses the gate then rejected.

Then the measurement that decides whether a board swap can move anything:
does the anchored pose DISAGREE with the pose we already ship?  Agreement is
measured after a pocket-CA superposition of the template frame onto our
submission's frame, paired by SEQUENCE OFFSET (predictions renumber from 1).
"""
from __future__ import annotations
import csv, io, json, pathlib, sys, time

import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, rdMolAlign

RDLogger.DisableLog("rdApp.*")

PROJ = pathlib.Path(__file__).resolve().parents[2]
HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE / "anchor"
SHIPPED = PROJ / "data/cofold_prod/submission_stereo"
ALIGNED = PROJ / "data/library/aligned"

N_MCS_MIN = 20
COV_MIN = 0.75          # MCS must cover this much of BOTH molecules
POCKET_R = 12.0
FIT_MAX = 1.0           # A; pocket-CA fit worse than this is not a frame match
MIN_IDENT = 0.90
EMBED_MAX_ATTEMPTS = 40     # hard cap; unbounded retries spun for 70 min

sys.path.insert(0, str(PROJ / "scripts"))
import transplant as tp                                        # noqa: E402

tp.CLASH_CUT = 2.60

AA3 = {"ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
       "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL"}


def read_pdb(path):
    """-> {chain: [(resnum, resname, ca_xyz)]}, ligand heavy atoms [(el, xyz)]"""
    ca, lig = {}, []
    for line in io.open(path, encoding="utf-8"):
        if not line.startswith(("ATOM", "HETATM")):
            continue
        ch = line[21]
        name = line[12:16].strip()
        resn = line[17:20].strip()
        el = (line[76:78].strip() or name[:1]).upper()
        xyz = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
        if ch == "C" or resn == "LIG":
            if el != "H":
                lig.append((el, xyz))
        elif resn in AA3 and name == "CA":
            ca.setdefault(ch, []).append((int(line[22:26]), resn, xyz))
    return ca, lig


def best_offset(ref_rows, pred_rows):
    """o such that ref_num == pred_num + o, chosen by sequence identity."""
    pred = {n: c for n, c, _ in pred_rows}
    ref = {n: c for n, c, _ in ref_rows}
    if not pred or not ref:
        return None, 0.0, 0
    lo, hi = min(ref) - max(pred), max(ref) - min(pred)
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
    """R,t minimising |P@R.T + t - Q|."""
    pc, qc = P.mean(0), Q.mean(0)
    H = (P - pc).T @ (Q - qc)
    U, _S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    D = np.diag([1.0, 1.0, d])
    R = Vt.T @ D @ U.T
    return R, qc - R @ pc


def graft_bounded(qsmi, tmol, prot):
    """tp.graft with a BOUNDED embedding.

    tp.graft calls EmbedMolecule 24 times with a coordMap and
    useRandomCoords=True. On an over-constrained map that retries without
    limit: the first run spun 100 % of a core for 70 minutes on one compound.
    EmbedMultipleConfs with maxAttempts caps it. Everything else -- the
    coordMap, the restrained MMFF, the clash-based conformer choice -- is
    tp.graft's own code path, so the method of record is unchanged.
    """
    q0 = Chem.MolFromSmiles(qsmi)
    if q0 is None:
        return {"ok": False, "why": "query_smiles_unparsable"}
    q0 = Chem.RemoveAllHs(q0)
    n_mcs, pairs = tp.mcs_map(q0, tmol)
    if n_mcs < 3:
        return {"ok": False, "why": "no_mcs"}

    qh = Chem.AddHs(q0)
    tconf = tmol.GetConformer()
    coord_map = {qi: tconf.GetAtomPosition(ti) for qi, ti in pairs}

    AllChem.EmbedMultipleConfs(qh, numConfs=tp.N_CONF, coordMap=coord_map,
                               randomSeed=tp.RANDOM_SEED,
                               useRandomCoords=True,
                               maxAttempts=EMBED_MAX_ATTEMPTS,
                               numThreads=1)
    if not qh.GetNumConformers():
        return {"ok": False, "why": "embed_failed", "n_mcs": n_mcs}

    props = AllChem.MMFFGetMoleculeProperties(qh)
    best = None
    for cid in [c.GetId() for c in qh.GetConformers()]:
        if props is not None:
            ff = AllChem.MMFFGetMoleculeForceField(qh, props, confId=cid)
            for qi, _ti in pairs:
                ff.MMFFAddPositionConstraint(qi, 0.0, tp.CORE_FORCE)
            try:
                ff.Minimize(maxIts=800)
            except Exception:                                  # noqa: BLE001
                pass
        pos = qh.GetConformer(cid).GetPositions()
        cd = [np.linalg.norm(pos[qi] - np.array([coord_map[qi].x,
                                                 coord_map[qi].y,
                                                 coord_map[qi].z]))
              for qi, _ in pairs]
        core_rmsd = float(np.sqrt(np.mean(np.square(cd))))
        hv = [a.GetIdx() for a in qh.GetAtoms() if a.GetAtomicNum() > 1]
        L = pos[hv]
        if len(prot):
            d = np.linalg.norm(prot[:, None, :] - L[None, :, :], axis=2)
            n_clash = int((d < tp.CLASH_CUT).sum())
            worst = float(d.min())
        else:
            n_clash, worst = 0, float("nan")
        key = (n_clash, core_rmsd)
        if best is None or key < best[0]:
            best = (key, cid, core_rmsd, n_clash, worst)

    _k, cid, core_rmsd, n_clash, worst = best
    posed = Chem.Mol(qh)
    conf = Chem.Conformer(posed.GetConformer(cid))
    posed.RemoveAllConformers()
    posed.AddConformer(conf, assignId=True)
    posed = Chem.RemoveAllHs(posed)
    Chem.AssignStereochemistryFrom3D(posed)
    return {"ok": True, "mol": posed, "n_mcs": n_mcs,
            "core_rmsd": round(core_rmsd, 3), "n_clash": n_clash,
            "min_prot_dist": round(worst, 2),
            "n_conf": posed.GetNumConformers(),
            "stereo_out": Chem.MolToSmiles(posed)}


def shipped_ligand(path, smi):
    """The LIG residue of our submission complex, with bond orders restored
    from the query SMILES so that CalcRMS can match it atom for atom."""
    block = "".join(l for l in io.open(path, encoding="utf-8")
                    if l.startswith(("ATOM", "HETATM")) and
                    (l[21] == "C" or l[17:20].strip() == "LIG"))
    if not block:
        return None
    pdb = Chem.MolFromPDBBlock(block + "END\n", removeHs=True, sanitize=False)
    if pdb is None:
        return None
    ref = Chem.MolFromSmiles(smi)
    if ref is None:
        return None
    ref = Chem.RemoveAllHs(ref)
    try:
        return AllChem.AssignBondOrdersFromTemplate(ref, pdb)
    except Exception:                                          # noqa: BLE001
        return None


def greedy_rmsd(a, b):
    """Fallback when bond orders cannot be restored: element-wise greedy
    matching. A LOWER BOUND on the true RMSD, enough for a divergence check."""
    if sorted(e for e, _ in a) != sorted(e for e, _ in b):
        return None
    tot, n = 0.0, 0
    for el in {e for e, _ in a}:
        A = np.array([x for e, x in a if e == el], dtype=float)
        B = np.array([x for e, x in b if e == el], dtype=float)
        d = np.linalg.norm(A[:, None, :] - B[None, :, :], axis=2)
        used = set()
        for _ in range(len(A)):
            i, j = np.unravel_index(np.argmin(d), d.shape)
            tot += float(d[i, j]) ** 2
            n += 1
            d[i, :] = np.inf
            d[:, j] = np.inf
            used.add(j)
    return float(np.sqrt(tot / n))


def main() -> int:
    (OUT / "preds").mkdir(parents=True, exist_ok=True)

    # --- routed set -----------------------------------------------------
    tmpl_n = {}
    for r in csv.DictReader(io.open(PROJ / "data/library/library.csv",
                                    encoding="utf-8")):
        if r["site"] == "0" and r["n_heavy"].isdigit():
            tmpl_n[r["entry"]] = int(r["n_heavy"])

    smiles = {r["Molecule_Name"]: r["SMILES"] for r in
              csv.DictReader(io.open(PROJ / "data/test_blinded.csv",
                                     encoding="utf-8"))}

    routed = []
    for r in csv.DictReader(io.open(HERE / "mcs_400.csv", encoding="utf-8")):
        n, t = int(r["n_mcs"]), tmpl_n.get(r["template"])
        if not t or n < N_MCS_MIN:
            continue
        if n / int(r["n_heavy"]) < COV_MIN or n / t < COV_MIN:
            continue
        routed.append((n, r["name"], r["template"]))
    routed.sort(reverse=True)
    if len(sys.argv) > 1:                      # smoke test: first N only
        routed = routed[:int(sys.argv[1])]
    print("routed: %d compounds, %d templates"
          % (len(routed), len({t for _, _, t in routed})))

    # --- template pool --------------------------------------------------
    tmols = {}
    for m in Chem.SDMolSupplier(str(PROJ / "data/library/ligands/"
                                    "template_ligands.sdf"), removeHs=True):
        if m is not None and int(m.GetProp("site")) == 0:
            tmols[m.GetProp("entry")] = m
    print("template ligands with coordinates: %d" % len(tmols))

    rows = []
    for i, (n_mcs, name, te) in enumerate(routed, 1):
        rec = {"name": name, "template": te, "n_mcs": n_mcs, "status": "",
               "core_rmsd": "", "n_clash": "", "min_prot_dist": "",
               "fit": "", "ident": "", "n_ca": "", "div": "", "how": "",
               "secs": ""}
        tmol = tmols.get(te)
        tpdb = ALIGNED / (te + ".pdb")
        if tmol is None or not tpdb.exists():
            rec["status"] = "no_template_coords"
            rows.append(rec)
            continue

        t0 = time.time()
        g = graft_bounded(smiles[name], tmol, tp.receptor_cloud(tpdb))
        rec["secs"] = round(time.time() - t0, 1)
        print("  %3d/%3d %-22s mcs %2d  %5.1fs %s"
              % (i, len(routed), name, n_mcs, rec["secs"],
                 "" if g["ok"] else g["why"]), flush=True)
        if not g["ok"]:
            rec["status"] = g["why"]
            rows.append(rec)
            continue
        for k in ("core_rmsd", "n_clash", "min_prot_dist"):
            rec[k] = g[k]
        tp.write_submission(tpdb, g["mol"], OUT / "preds" / (name + ".pdb"))

        # --- divergence from the pose we ship ---------------------------
        ship = SHIPPED / (name + ".pdb")
        if not ship.exists():
            rec["status"] = "ok_no_shipped"
            rows.append(rec)
            continue
        rca, rlig = read_pdb(ship)
        pca, _ = read_pdb(tpdb)
        if not rlig:
            rec["status"] = "ok_no_shipped_ligand"
            rows.append(rec)
            continue
        lcen = np.array([x for _, x in rlig]).mean(0)

        P, Q, idents, ntot = [], [], [], 0
        for ch in sorted(set(rca) & set(pca)):
            o, ident, npair = best_offset(rca[ch], pca[ch])
            if o is None or ident < MIN_IDENT:
                continue
            idents.append(ident)
            ntot += npair
            pmap = {num: xyz for num, _, xyz in pca[ch]}
            for num, _rn, xyz in rca[ch]:
                p = pmap.get(num - o)
                if p is None:
                    continue
                if np.linalg.norm(np.array(xyz) - lcen) <= POCKET_R:
                    P.append(p)
                    Q.append(xyz)
        if len(P) < 10:
            rec["status"] = "ok_few_pocket_ca"
            rows.append(rec)
            continue
        P, Q = np.array(P), np.array(Q)
        R, t = kabsch(P, Q)
        fit = float(np.sqrt(np.mean(np.sum((P @ R.T + t - Q) ** 2, axis=1))))
        rec.update(fit=round(fit, 3), ident=round(min(idents), 3),
                   n_ca=len(P))
        if fit > FIT_MAX:
            rec["status"] = "ok_fit_reject"
            rows.append(rec)
            continue

        moved = Chem.Mol(g["mol"])
        conf = moved.GetConformer()
        apos = np.array(conf.GetPositions()) @ R.T + t
        for j in range(moved.GetNumAtoms()):
            conf.SetAtomPosition(j, apos[j].tolist())

        d, how = None, ""
        sm = shipped_ligand(ship, smiles[name])
        if sm is not None:
            try:
                d, how = rdMolAlign.CalcRMS(moved, sm), "calcrms"
            except Exception:                                  # noqa: BLE001
                d = None
        if d is None:
            anchored = [(a.GetSymbol().upper(), tuple(apos[j]))
                        for j, a in enumerate(moved.GetAtoms())]
            d, how = greedy_rmsd(anchored, rlig), "greedy"
        rec["div"] = "" if d is None else round(d, 3)
        rec["how"] = how
        rec["status"] = "ok" if d is not None else "ok_uncomparable"
        rows.append(rec)

        with io.open(OUT / "anchor.csv", "w", encoding="utf-8",
                     newline="") as fh:            # incremental: survive a stall
            w = csv.DictWriter(fh, fieldnames=list(rows[0]))
            w.writeheader()
            w.writerows(rows)

    with io.open(OUT / "anchor.csv", "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

    ok = [r for r in rows if r["status"] == "ok"]
    print("\nbuilt %d / %d; with a divergence read: %d" %
          (sum(1 for r in rows if str(r["status"]).startswith("ok")),
           len(rows), len(ok)))
    bad = {}
    for r in rows:
        if not str(r["status"]).startswith("ok"):
            bad[r["status"]] = bad.get(r["status"], 0) + 1
    for k, v in sorted(bad.items(), key=lambda x: -x[1]):
        print("  rejected %-22s %d" % (k, v))

    if ok:
        dv = np.array([r["div"] for r in ok], dtype=float)
        ft = np.array([r["fit"] for r in ok], dtype=float)
        print("\npocket-CA fit: median %.3f A, max %.3f" %
              (np.median(ft), ft.max()))
        print("\nDIVERGENCE  anchored vs shipped, same compound (A)")
        print("  median %.2f   q1 %.2f   q3 %.2f   max %.2f" %
              (np.median(dv), np.percentile(dv, 25),
               np.percentile(dv, 75), dv.max()))
        for lo in (1.0, 1.5, 2.0, 3.0, 5.0):
            k = int((dv < lo).sum())
            print("    agree within %.1f A : %3d / %3d  (%4.1f %%)"
                  % (lo, k, len(dv), 100 * k / len(dv)))
    print("\nwrote %s" % (OUT / "anchor.csv"))
    return 0


raise SystemExit(main())
