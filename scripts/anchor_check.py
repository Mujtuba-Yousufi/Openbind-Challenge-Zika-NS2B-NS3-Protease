"""Does each shipped pose put its basic nitrogen on the conserved acid anchor?

The public library says (scripts/anchor_survey.py, 115 site-0 ligands with a
basic N): the closest basic N sits within 4.0 A of a carboxylate O in 89 % of
them, on NS2B Asp83 (~66 %) or NS3 Asp129 (~33 %). This script asks the same
question of OUR poses, and nothing else: no reference, no analogue coordinates.

Shipped-pose numbering (verified against 29HN): chain A is NS2B renumbered 1..46,
so NS2B Asp83 = A40; chain B is NS3 numbered -9 against the standard, so NS3
Asp129 = B120 (and the catalytic Ser135 = B126).

Usage: python scripts/anchor_check.py --sub data/cofold_prod/submission_arb3 --out data/anchor/anchor_arb3.csv
"""
import argparse
import csv
import io
import pathlib
import sys

import numpy as np
from rdkit import Chem, RDLogger

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from anchor_survey import basic_nitrogens  # noqa: E402
from stereo_rebuild import split_lig  # noqa: E402

RDLogger.DisableLog("rdApp.*")
P = pathlib.Path(__file__).resolve().parent.parent
# (chain, resseq, resname) of the two anchor carboxylates in OUR numbering
ANCHORS = {("A", 40, "ASP"): "NS2B-Asp83", ("B", 120, "ASP"): "NS3-Asp129"}
CUT = 4.0


def receptor_carboxylates(pdb_path):
    """{(chain,resseq,resname): [O coords]} for every ASP/GLU, and a check that
    the two anchors are what we think they are."""
    out = {}
    with io.open(pdb_path, encoding="utf-8") as fh:
        for ln in fh:
            if not ln.startswith("ATOM"):
                continue
            nm, res = ln[12:16].strip(), ln[17:20].strip()
            if res not in ("ASP", "GLU"):
                continue
            if nm not in (("OD1", "OD2") if res == "ASP" else ("OE1", "OE2")):
                continue
            ch, num = ln[21], int(ln[22:26])
            out.setdefault((ch, num, res), []).append(
                np.array([float(ln[30:38]), float(ln[38:46]), float(ln[46:54])]))
    return out


def check_one(pdb_path, smiles):
    tmpl = Chem.MolFromSmiles(smiles)
    m, _order = split_lig(pdb_path, tmpl)
    if m is None:
        return dict(status="ligand_parse_failed")
    xyz = m.GetConformer().GetPositions()
    bn = basic_nitrogens(m)
    cx = receptor_carboxylates(pdb_path)
    miss = [k for k in ANCHORS if k not in cx]
    if miss:
        return dict(status="anchor_residue_missing:%s" % miss)
    if not bn:
        return dict(status="ok", n_basic=0)
    best_anchor = (1e9, "")
    best_any = (1e9, "")
    for idx, _kind in bn:
        p = xyz[idx]
        for key, os_ in cx.items():
            d = min(float(np.linalg.norm(o - p)) for o in os_)
            if key in ANCHORS and d < best_anchor[0]:
                best_anchor = (d, ANCHORS[key])
            if d < best_any[0]:
                best_any = (d, "%s%d" % (key[0], key[1]))
    return dict(status="ok", n_basic=len(bn), d_anchor=round(best_anchor[0], 2),
                anchor=best_anchor[1], d_any=round(best_any[0], 2), any_res=best_any[1],
                satisfied=int(best_anchor[0] <= CUT))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sub", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    sub = pathlib.Path(a.sub)
    rows = []
    with io.open(P / "data/test_blinded.csv", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            pdb = sub / (r["Molecule_Name"] + ".pdb")
            d = dict(name=r["Molecule_Name"])
            d.update(check_one(pdb, r["SMILES"]))
            rows.append(d)
    cols = ["name", "status", "n_basic", "d_anchor", "anchor", "d_any", "any_res", "satisfied"]
    out = pathlib.Path(a.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    with io.open(out, "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    ok = [r for r in rows if r["status"] == "ok"]
    bad = [r for r in rows if r["status"] != "ok"]
    basic = [r for r in ok if r.get("n_basic", 0) > 0]
    sat = [r for r in basic if r["satisfied"]]
    print("compounds %d | ok %d | failed %s" % (len(rows), len(ok), sorted({r["status"] for r in bad})))
    print("with a basic N: %d  |  closest basic N within %.1f A of Asp83/Asp129: %d (%.0f%%)  violating: %d" % (
        len(basic), CUT, len(sat), 100.0 * len(sat) / max(1, len(basic)), len(basic) - len(sat)))
    import collections
    print("anchor used by the satisfied:", dict(collections.Counter(r["anchor"] for r in sat)))
    ds = np.array([r["d_anchor"] for r in basic])
    for cut in (3.5, 4.0, 4.5, 5.0, 6.0, 8.0):
        print("  d_anchor <= %.1f: %3d (%.0f%%)" % (cut, int((ds <= cut).sum()), 100.0 * (ds <= cut).mean()))
    # by the compound's own size (PLAN.md F249); heavy atoms come from the coverage table
    with io.open(P / "data/template_coverage_protease.csv", encoding="utf-8") as fh:
        ha = {r["Molecule_Name"]: int(r["heavy_atoms"]) for r in csv.DictReader(fh)}
    print("by heavy atoms:        n  Asp83  Asp129  violating")
    for lo, hi, lab in ((0, 14, "< 14"), (14, 20, "14-19"), (20, 26, "20-25"), (26, 999, ">= 26")):
        s = [r for r in basic if lo <= ha[r["name"]] < hi]
        a83 = sum(1 for r in s if r["satisfied"] and r["anchor"] == "NS2B-Asp83")
        a129 = sum(1 for r in s if r["satisfied"] and r["anchor"] == "NS3-Asp129")
        print("  %-18s %3d  %5d  %6d  %9d" % (lab, len(s), a83, a129, len(s) - a83 - a129))
    print("-> %s" % out)


if __name__ == "__main__":
    sys.exit(main())
