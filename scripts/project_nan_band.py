"""Project the NaN exposure onto the 400 using the measured distance band.

Measured over 193 public two-chain ZIKV NS2B-NS3 structures, with perfect
separation and no exceptions:

    d(ligand, NS2B) <  4.0 A  ->  0/107 NaN
    4.0 A < d       < 10.0 A  -> 76/76  NaN
    d               > 10.0 A  ->  0/10  NaN

Mechanism: SCRMSDScorer's binding-site radius is ~4 A, so it drops the NS2B
chain beyond that; LDDTPLIScorer's inclusion radius is ~10 A, so it keeps NS2B
within that. Between the two radii the scorers return chain mappings of
different sizes and the challenge's `score_single_structure` raises.

So the predicate is a band, and it is computable from any pose we generate --
which means we can screen our own submission for it.

This projects per challenge compound via its best-matching public co-crystal
ligand, using that template's own ligand-to-NS2B distance as the predictor.
"""
from __future__ import annotations

import argparse
import csv
import json
import pathlib

import gemmi
import numpy as np
from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")

BAND_LO, BAND_HI = 4.0, 10.0


def min_dist_to_ns2b(pdb: pathlib.Path) -> float | None:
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
    if "A" not in chains or not len(L):
        return None
    return float(np.linalg.norm(chains["A"][:, None, :] - L[None, :, :],
                                axis=2).min())


def zone(d: float | None) -> str:
    if d is None:
        return "unknown"
    if d < BAND_LO:
        return "contact"      # safe
    if d <= BAND_HI:
        return "band"         # NaN
    return "far"              # safe


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--complex-dir", required=True)
    ap.add_argument("--templates", required=True)
    ap.add_argument("--coverage", required=True)
    ap.add_argument("--challenge", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    tdata = json.load(open(args.templates, encoding="utf-8"))
    lig2entries: dict[str, list[str]] = {}
    for entry, _d, code in tdata["pairs"]:
        lig2entries.setdefault(code, []).append(entry)

    cdir = pathlib.Path(args.complex_dir).resolve()
    dist_by_entry: dict[str, float] = {}
    for pdb in cdir.glob("*.pdb"):
        d = min_dist_to_ns2b(pdb)
        if d is not None:
            dist_by_entry[pdb.stem] = d
    print(f"template complexes with a measured NS2B distance: "
          f"{len(dist_by_entry)}")

    chal = {r["Molecule_Name"]: r["SMILES"] for r in
            csv.DictReader(open(args.challenge, encoding="utf-8"))}
    cov = list(csv.DictReader(open(args.coverage, encoding="utf-8")))

    rows = []
    for r in cov:
        name = r["Molecule_Name"]
        lig = r.get("best_template_lig")
        ents = [e for e in lig2entries.get(lig, []) if e in dist_by_entry]
        ds = [dist_by_entry[e] for e in ents]
        m = Chem.MolFromSmiles(chal.get(name, ""))
        rows.append({
            "Molecule_Name": name,
            "heavy_atoms": m.GetNumHeavyAtoms() if m else "",
            "mcs_frac": r.get("mcs_frac"),
            "best_template_lig": lig,
            "template_entries": ",".join(ents),
            # if any crystal of that ligand is in contact, treat as contact
            "template_ns2b_dist": round(min(ds), 2) if ds else "",
            "zone": zone(min(ds)) if ds else "unknown",
        })

    with open(args.out, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    n = len(rows)
    from collections import Counter
    c = Counter(r["zone"] for r in rows)
    print()
    print("=== projected exposure on the 400 (band predicate) ===")
    for z, label in [("contact", "d < 4.0 A  (safe: both scorers keep NS2B)"),
                     ("band", "4.0-10.0 A (NaN: scorers disagree)"),
                     ("far", "d > 10.0 A (safe: both scorers drop NS2B)"),
                     ("unknown", "no template in the two-chain pool")]:
        print(f"  {label:<48} {c[z]:3d}/{n}  ({100*c[z]/n:5.1f} %)")

    band = [r for r in rows if r["zone"] == "band"]
    print()
    print(f"  => predicted NaN exposure: {len(band)}/{n} "
          f"({100*len(band)/n:.1f} %)")
    unk = c["unknown"]
    print(f"     plus {unk} unknown ({100*unk/n:.1f} %); if they follow the "
          f"same split, total ~{100*(len(band)*(1+unk/max(n-unk,1)))/n:.1f} %")

    if band:
        has = [r for r in band if r["heavy_atoms"] != ""]
        hs = sorted(int(r["heavy_atoms"]) for r in has)
        print(f"     at-risk compounds' heavy atoms: median "
              f"{hs[len(hs)//2]}, range {hs[0]}-{hs[-1]}")

    # external consistency check against the leaderboard
    print()
    print("=== external check: is this compatible with the leaderboard? ===")
    print("  Rank 10 scored 81.2 % on the full 400, and its method report links")
    print("  the stock AF3 baseline, which emits the 3-chain full construct.")
    print("  If a fraction X of compounds NaN regardless of pose, the ceiling")
    print("  for such a submission is (100 - X) %. So 81.2 <= 100 - X gives:")
    print("      X <= 18.8 %")
    for label, val in [("band predicate", 100 * len(band) / n)]:
        verdict = "COMPATIBLE" if val <= 18.8 else "REFUTED by the leaderboard"
        print(f"  {label}: {val:.1f} %  -> {verdict}")
    print("  (The alternative that fits equally well: the production backend")
    print("   has fixed the bug, in which case X = 0.)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
