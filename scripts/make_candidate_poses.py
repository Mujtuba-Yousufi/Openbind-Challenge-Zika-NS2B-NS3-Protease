"""Generate K candidate poses per query, so a RERANKER can be benchmarked.

Why this exists. PLAN.md 7f closed the transplant arm as a producer: 27-30 %
through the three gates. But the one thing that survived every negative result
is the library as a *judge* -- 177 crystal ligands in one frame say where ligand
atoms really sit in this pocket. To test a judge you need candidates whose true
quality you know, and they must be REALISTIC: physically embedded, inside the
pocket, wrong by 1-10 A in whole-body placement. A translated crystal ligand is
not that (it sticks into protein and any field rejects it trivially).

So: build the SAME transplant, but onto each of the top-K distinct templates
instead of only the best one. Every candidate is real method output -- correctly
embedded, MMFF-relaxed, clash-selected against the receptor it ships with -- and
they differ in whole-body placement because their template cores sit in
different places. That is the structure of a cofold pose set, which is the
situation a reranker is actually for.

Candidates are ranked by the INCUMBENT blind rule, `(n_mcs, -size_disparity)`,
so candidate 0 is exactly what `transplant.py` would have chosen. The incumbent
baseline is therefore free and exactly comparable, and candidate 0 reproducing
the existing 37 scores is a check on this generator.

Blindness is preserved: the query contributes its SMILES only, and its own
molecule is excluded from the template pool on canonical SMILES with and
without stereo.
"""
from __future__ import annotations

import argparse
import csv
import json
import pathlib
import sys
import time

import numpy as np
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import rdFingerprintGenerator

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import transplant as T  # noqa: E402  (reuse canon/mcs_map/graft/write_submission)

RDLogger.DisableLog("rdApp.*")

SEARCH_WIDTH = 30     # templates examined per query (same as transplant.py)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--library", required=True)
    ap.add_argument("--sdf", required=True)
    ap.add_argument("--aligned-dir", required=True)
    ap.add_argument("--ref-complex-dir", required=True)
    ap.add_argument("--queries", required=True)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--k", type=int, default=5,
                    help="candidate poses per query")
    ap.add_argument("--n-conf", type=int, default=24)
    ap.add_argument("--resume", action="store_true",
                    help="skip a query that already has --k candidate PDBs")
    args = ap.parse_args()

    T.N_CONF = args.n_conf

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
    print(f"template pool: {len(tmols)}  K={args.k}  n_conf={args.n_conf}")

    lig_smiles = {}
    for r in csv.DictReader(open(pathlib.Path(args.library).parent /
                                 "library.csv", encoding="utf-8")):
        lig_smiles[r["entry"]] = r["smiles"]

    queries = [l.strip() for l in
               open(args.queries, encoding="utf-8").read().splitlines()
               if l.strip()]
    print(f"queries: {len(queries)}")

    rows, smi_rows = [], []
    t0 = time.time()
    for n, qe in enumerate(queries, 1):
        qsmi = lig_smiles.get(qe, "")
        if not qsmi:
            print(f"  [{n}] {qe}: no smiles")
            continue
        if args.resume:
            have = list((out / "preds").glob(f"{qe}__*.pdb"))
            if len(have) >= args.k:
                print(f"  [{n}/{len(queries)}] {qe}: resume, "
                      f"{len(have)} already built", flush=True)
                continue
        cq, cqn = T.canon(qsmi), T.canon(qsmi, False)
        qm = Chem.MolFromSmiles(qsmi)
        if qm is None:
            print(f"  [{n}] {qe}: unparsable")
            continue
        qm = Chem.RemoveAllHs(qm)
        fp = gen.GetFingerprint(qm)
        sims = DataStructs.BulkTanimotoSimilarity(fp, tfps)
        order = sorted(range(len(tmols)), key=lambda j: -sims[j])

        # rank every usable template by the incumbent blind key
        ranked = []
        for j in order[:SEARCH_WIDTH]:
            if tmols[j].GetProp("entry") == qe:
                continue
            if tsmi[j] == cq or tsmi_ns[j] == cqn:
                continue
            # size-only use inside the SELECTION loop: mcs_size skips the
            # pairing geometry, so this is cheaper than before the fix.
            nm = T.mcs_size(qm, tmols[j])
            if nm < 3:
                continue
            disp = abs(qm.GetNumAtoms() - tmols[j].GetNumAtoms())
            ranked.append(((nm, -disp), j, nm, float(sims[j])))
        ranked.sort(key=lambda r: r[0], reverse=True)

        # one candidate per DISTINCT template molecule
        seen, picks = set(), []
        for key, j, nm, sim in ranked:
            cs = tsmi[j]
            if cs in seen:
                continue
            seen.add(cs)
            picks.append((j, nm, sim))
            if len(picks) >= args.k:
                break

        made = 0
        for rank, (j, nm, sim) in enumerate(picks):
            te = tmols[j].GetProp("entry")
            tpdb = adir / f"{te}.pdb"
            prot = T.receptor_cloud(tpdb)
            g = T.graft(qsmi, tmols[j], prot)
            cid = f"{qe}__{te}"
            rec = {"cand_id": cid, "entry": qe, "template": te,
                   "template_code": tmols[j].GetProp("lig_code"),
                   "rank_incumbent": rank, "n_mcs": nm,
                   "tanimoto": round(sim, 3), "status": "ok"}
            if not g["ok"]:
                rec["status"] = g["why"]
                rows.append(rec)
                continue
            rec.update({k: v for k, v in g.items()
                        if k in ("core_rmsd", "n_clash", "min_prot_dist",
                                 "n_conf", "stereo_out")})
            T.write_submission(tpdb, g["mol"], out / "preds" / f"{cid}.pdb")
            (out / "refs" / f"{cid}.pdb").write_bytes(
                (rdir / f"{qe}.pdb").read_bytes())
            smi_rows.append({"Molecule_Name": cid, "SMILES": qsmi})
            rows.append(rec)
            made += 1
        el = time.time() - t0
        print(f"  [{n}/{len(queries)}] {qe}: {made}/{len(picks)} candidates "
              f"({el / n:.0f} s/query, {el / 60:.0f} min elapsed)", flush=True)

    ok = [r for r in rows if r["status"] == "ok"]
    print()
    print(f"candidates built: {len(ok)}/{len(rows)}")
    per = {}
    for r in ok:
        per[r["entry"]] = per.get(r["entry"], 0) + 1
    if per:
        v = np.array(list(per.values()))
        print(f"  queries with candidates: {len(per)}; "
              f"per query min {v.min()} median {np.median(v):.0f} max {v.max()}")
    with open(out / "candidates.csv", "w", newline="", encoding="utf-8") as fh:
        keys = ["cand_id", "entry", "template", "template_code",
                "rank_incumbent", "n_mcs", "tanimoto", "core_rmsd",
                "n_clash", "min_prot_dist", "n_conf", "status", "stereo_out"]
        w = csv.DictWriter(fh, fieldnames=keys, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    with open(out / "queries_smiles.csv", "w", newline="",
              encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=["Molecule_Name", "SMILES"])
        w.writeheader()
        w.writerows(smi_rows)
    print(f"wrote {out / 'candidates.csv'} and {len(smi_rows)} pose PDBs")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
