"""Build the within-400 MCS graph: which challenge compounds are congeneric.

Stage 1 of the series-consensus reconstruction arm (CLAUDE.md Idea 6). This
measures only the CHEMISTRY of the test set -- no pose is read, nothing is
built, nothing is scored -- so it is safe to run before the arm's acceptance
rule is pre-registered.

For every pair of the 400 blinded compounds it reports the MCS and the fraction
of each partner's heavy atoms the MCS covers. Pairs are pre-filtered on Morgan
Tanimoto, because 79,800 unfiltered FindMCS calls are not worth their wall time
and a pair that shares no fingerprint bits shares no transplantable core.

⭐ `mcs_frac` is DIRECTIONAL and both directions are kept. A 30-atom compound
whose 12-atom core is shared with a 13-atom fragment covers 40 % of itself and
92 % of the partner; those are different claims, and the one that matters is
how much of the *reconstructed* compound the donor core fixes.

⛔ Uses `scripts/mcs_pairing.py` for the MCS, so the whole arm inherits the
enumerated, geometrically scored correspondence rather than the zipped-match
defect it replaced ([[mcs-single-mapping-misplaces-poses]]).

Usage:
  .venv/Scripts/python.exe scripts/series_graph.py
  .venv/Scripts/python.exe scripts/series_graph.py --tanimoto 0.4
"""
from __future__ import annotations

import argparse
import csv
import io
import pathlib
import statistics
import sys
import time

from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import rdFingerprintGenerator

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import mcs_pairing as MP  # noqa: E402

RDLogger.DisableLog("rdApp.*")
PROJECT = pathlib.Path(__file__).resolve().parent.parent


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--tanimoto", type=float, default=0.5,
                    help="fingerprint pre-filter; pairs below are skipped")
    ap.add_argument("--min-mcs", type=int, default=8)
    ap.add_argument("--out", default="data/cofold_prod/series_graph.csv")
    a = ap.parse_args()

    rows = list(csv.DictReader(
        io.open(PROJECT / "data/test_blinded.csv", encoding="utf-8")))
    names, mols = [], []
    for r in rows:
        m = Chem.MolFromSmiles(r["SMILES"])
        assert m is not None, "unparsable SMILES for %s" % r["Molecule_Name"]
        mols.append(Chem.RemoveAllHs(m))
        names.append(r["Molecule_Name"])
    n = len(names)
    assert n == 400, "expected 400 compounds, got %d" % n
    heavy = [m.GetNumAtoms() for m in mols]

    gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
    fps = [gen.GetFingerprint(m) for m in mols]

    pairs = []
    for i in range(n):
        sims = DataStructs.BulkTanimotoSimilarity(fps[i], fps[i + 1:])
        for k, s in enumerate(sims):
            if s >= a.tanimoto:
                pairs.append((i, i + 1 + k, float(s)))
    print("compounds %d, candidate pairs at Tanimoto >= %.2f: %d of %d"
          % (n, a.tanimoto, len(pairs), n * (n - 1) // 2))

    out, t0, skipped = [], time.time(), 0
    for c, (i, j, sim) in enumerate(pairs, 1):
        patt, n_mcs = MP.mcs_pattern(mols[i], mols[j])
        if patt is None or n_mcs < a.min_mcs:
            skipped += 1
            continue
        out.append({"a": names[i], "b": names[j],
                    "tanimoto": round(sim, 3), "mcs_atoms": n_mcs,
                    "heavy_a": heavy[i], "heavy_b": heavy[j],
                    "frac_a": round(n_mcs / heavy[i], 3),
                    "frac_b": round(n_mcs / heavy[j], 3)})
        if c % 2000 == 0:
            print("  %d/%d pairs, %.0f s elapsed" % (c, len(pairs),
                                                     time.time() - t0))

    with io.open(PROJECT / a.out, "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["a", "b", "tanimoto", "mcs_atoms",
                                           "heavy_a", "heavy_b", "frac_a",
                                           "frac_b"])
        w.writeheader()
        w.writerows(out)

    print()
    print("edges kept: %d (below min-mcs %d: %d)"
          % (len(out), a.min_mcs, skipped))
    # how many compounds have at least one partner at a given core coverage
    for cut in (0.6, 0.7, 0.8, 0.9):
        have = set()
        for e in out:
            if e["frac_a"] >= cut:
                have.add(e["a"])
            if e["frac_b"] >= cut:
                have.add(e["b"])
        print("  compounds with a partner covering >= %.0f %% of them: %d of %d"
              % (100 * cut, len(have), n))
    if out:
        deg: dict[str, int] = {}
        for e in out:
            deg[e["a"]] = deg.get(e["a"], 0) + 1
            deg[e["b"]] = deg.get(e["b"], 0) + 1
        d = sorted(deg.values())
        print("  degree over %d connected compounds: median %d, max %d"
              % (len(deg), statistics.median(d), d[-1]))
    print("-> %s  (%.0f s)" % (a.out, time.time() - t0))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
