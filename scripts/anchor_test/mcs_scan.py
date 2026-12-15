"""How many of the blinded 400 have a LARGE common substructure with a public
co-crystal ligand?  That number decides whether analogue anchoring can be
tested on the board at all: too few routed compounds and the swap cannot
resolve anything.

Fingerprint prefilter then exact MCS, because 400 x 193 exact MCS is hours.
"""
from __future__ import annotations
import csv, io, json, pathlib, sys
import numpy as np
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import rdFMCS, rdFingerprintGenerator
RDLogger.DisableLog("rdApp.*")

PROJ = pathlib.Path(__file__).resolve().parents[2]
OUT = pathlib.Path(__file__).resolve().parent / "mcs_400.csv"
TOP_K = 12          # fingerprint candidates per query taken to exact MCS
MCS_TIMEOUT = 5


def main() -> int:
    lib = []
    for r in csv.DictReader(io.open(PROJ / "data/library/library.csv",
                                    encoding="utf-8")):
        if r["site"] != "0":
            continue
        m = Chem.MolFromSmiles(r["smiles"])
        if m is None:
            continue
        lib.append((r["entry"], Chem.RemoveAllHs(m)))
    print("library ligands (site 0, parsed): %d" % len(lib))

    q = []
    for r in csv.DictReader(io.open(PROJ / "data/test_blinded.csv",
                                    encoding="utf-8")):
        m = Chem.MolFromSmiles(r["SMILES"])
        if m is None:
            print("  unparseable: %s" % r["Molecule_Name"], file=sys.stderr)
            continue
        q.append((r["Molecule_Name"], Chem.RemoveAllHs(m)))
    print("blinded queries parsed: %d" % len(q))

    gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
    lib_fp = [gen.GetFingerprint(m) for _, m in lib]

    rows = []
    for i, (name, qm) in enumerate(q, 1):
        qfp = gen.GetFingerprint(qm)
        sims = np.array(DataStructs.BulkTanimotoSimilarity(qfp, lib_fp))
        order = np.argsort(-sims)[:TOP_K]
        best = (0, None, 0.0)
        for j in order:
            entry, lm = lib[j]
            res = rdFMCS.FindMCS([qm, lm], timeout=MCS_TIMEOUT,
                                 ringMatchesRingOnly=True,
                                 completeRingsOnly=True,
                                 atomCompare=rdFMCS.AtomCompare.CompareElements,
                                 bondCompare=rdFMCS.BondCompare.CompareOrder)
            if res.canceled:
                continue
            n = res.numAtoms
            if n > best[0]:
                best = (n, entry, float(sims[j]))
        rows.append(dict(name=name, n_heavy=qm.GetNumAtoms(),
                         n_mcs=best[0], template=best[1] or "",
                         tanimoto=round(best[2], 3),
                         frac=round(best[0] / max(qm.GetNumAtoms(), 1), 3)))
        if i % 50 == 0:
            print("  %d / %d" % (i, len(q)), flush=True)

    with io.open(OUT, "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

    n = np.array([r["n_mcs"] for r in rows])
    f = np.array([r["frac"] for r in rows])
    print("\nMCS to the nearest public co-crystal ligand, over %d compounds" % len(rows))
    print("  median %d atoms, max %d" % (int(np.median(n)), int(n.max())))
    print("\n threshold   compounds   expected in the scored 200")
    for lo in (12, 14, 16, 18, 20, 22, 24):
        k = int((n >= lo).sum())
        print("  n_mcs>=%2d     %4d            %5.1f" % (lo, k, k / 2))
    print("\n by MCS FRACTION of the query (how much of the ligand is covered)")
    for lo in (0.5, 0.6, 0.7, 0.8, 0.9):
        k = int((f >= lo).sum())
        print("  frac >=%.1f     %4d            %5.1f" % (lo, k, k / 2))
    print("\nwrote %s" % OUT)
    return 0


raise SystemExit(main())
