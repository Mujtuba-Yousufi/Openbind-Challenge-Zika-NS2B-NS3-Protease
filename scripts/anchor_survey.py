"""Survey the PUBLIC ZIKV NS2B-NS3 complexes for a conserved basic-amine anchor.

Question: when a public ligand carries a basic nitrogen (aliphatic amine,
amidine, guanidine), where does that nitrogen sit relative to the carboxylates
of the receptor, and is that site CONSERVED across the library?

Frame: data/library/aligned/*.pdb are all superposed on 29HN, so a carboxylate
is labelled by the nearest 29HN carboxylate centre (<= 2.5 A) -- no residue
numbering is trusted (see residue-number-pairing-blind-to-offset).

Zero slots. Output: data/anchor/public_anchor_survey.csv + a printed summary.
"""
import csv
import io
import os
import pathlib
import sys

import gemmi
import numpy as np
from rdkit import Chem

P = pathlib.Path(__file__).resolve().parent.parent
LIB = P / "data/library/library.csv"
ALN = P / "data/library/aligned"
SDFD = P / "data/library/ligands"
NPZ = P / "data/library/ligand_coords_aligned.npz"
REF = P / "data/structures/29HN.cif"
OUT = P / "data/anchor"

CARBOXYL = {"ASP": ("OD1", "OD2"), "GLU": ("OE1", "OE2")}


def carboxylates(st, chains=("A", "B")):
    """[(label_key, centre(3,), [O coords])] for every ASP/GLU in chains A/B."""
    out = []
    for ch in st[0]:
        if ch.name not in chains:
            continue
        for r in ch:
            if r.name not in CARBOXYL:
                continue
            os_ = []
            for a in r:
                if a.name in CARBOXYL[r.name] and a.altloc in ("\0", "A"):
                    os_.append(np.array([a.pos.x, a.pos.y, a.pos.z]))
            if len(os_) == 2:
                out.append(((ch.name, r.seqid.num, r.name), np.mean(os_, axis=0), os_))
    return out


def basic_nitrogens(mol):
    """Indices of heavy N atoms that are basic/cationic by graph, with a type tag."""
    found = []
    for a in mol.GetAtoms():
        if a.GetSymbol() != "N" or a.GetIsAromatic():
            continue
        nbrs = list(a.GetNeighbors())
        # amide / sulfonamide / aniline / nitrile / N-N / N-O are not basic
        bad = False
        for nb in nbrs:
            if nb.GetIsAromatic():
                bad = True
            if nb.GetSymbol() in ("S", "N", "O", "P"):
                bad = True
            if nb.GetSymbol() == "C":
                for b in nb.GetBonds():
                    o = b.GetOtherAtom(nb)
                    if o.GetIdx() == a.GetIdx():
                        continue
                    if b.GetBondTypeAsDouble() >= 2.0 and o.GetSymbol() in ("O", "S"):
                        bad = True
        if bad:
            continue
        # amidine / guanidine: N-C(=N)
        amidine = False
        for nb in nbrs:
            if nb.GetSymbol() == "C":
                for b in nb.GetBonds():
                    o = b.GetOtherAtom(nb)
                    if o.GetIdx() != a.GetIdx() and o.GetSymbol() == "N" and b.GetBondTypeAsDouble() >= 2.0:
                        amidine = True
        if amidine or a.GetFormalCharge() > 0:
            found.append((a.GetIdx(), "amidine/cationic"))
            continue
        # plain aliphatic amine: every heavy neighbour is sp3 carbon
        if nbrs and all(nb.GetSymbol() == "C" and nb.GetHybridization() == Chem.HybridizationType.SP3 for nb in nbrs):
            found.append((a.GetIdx(), "aliphatic amine"))
    return found


def ligand_graph_and_coords(entry, aligned_pdb_path, npz):
    """RDKit heavy-atom mol + aligned coords, or None."""
    sdf = SDFD / (entry + ".sdf")
    if sdf.is_file() and entry in npz.files:
        sup = Chem.SDMolSupplier(str(sdf), removeHs=False)
        m = sup[0]
        if m is None:
            return None
        m = Chem.RemoveAllHs(m)
        xyz = np.asarray(npz[entry], dtype=float)
        if m.GetNumAtoms() == xyz.shape[0]:
            return m, xyz, "sdf+npz"
    return None


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    npz = np.load(NPZ, allow_pickle=True)
    ref = gemmi.read_structure(str(REF))
    refc = carboxylates(ref)
    ref_centres = np.array([c for _, c, _ in refc])
    ref_keys = [k for k, _, _ in refc]

    def label_for(centre):
        d = np.linalg.norm(ref_centres - centre, axis=1)
        j = int(np.argmin(d))
        if d[j] > 2.5:
            return "unmatched", float(d[j])
        ch, num, nm = ref_keys[j]
        std = num + 9 if ch == "B" else num   # chain B file numbering is -9 vs standard NS3
        return "%s%d/%s(std %s%d)" % (ch, num, nm, "NS3-" if ch == "B" else "NS2B-", std), float(d[j])

    rows = []
    n_lig = n_basic = 0
    skipped = []
    with io.open(LIB, encoding="utf-8") as fh:
        lib = list(csv.DictReader(fh))
    for r in lib:
        entry = r["entry"]
        if r["site"] != "0":
            continue
        got = ligand_graph_and_coords(entry, ALN / (entry + ".pdb"), npz)
        if got is None:
            skipped.append(entry)
            continue
        mol, xyz, route = got
        n_lig += 1
        st = gemmi.read_structure(str(ALN / (entry + ".pdb")))
        cx = carboxylates(st)
        bn = basic_nitrogens(mol)
        if not bn:
            rows.append(dict(entry=entry, lig=r["lig_code"], n_heavy=r["n_heavy"], has_basic=0))
            continue
        n_basic += 1
        for idx, kind in bn:
            p = xyz[idx]
            best = (1e9, None, None)
            for key, cen, os_ in cx:
                d = min(float(np.linalg.norm(o - p)) for o in os_)
                if d < best[0]:
                    best = (d, key, cen)
            lab, lab_d = label_for(best[2]) if best[2] is not None else ("none", 0.0)
            rows.append(dict(entry=entry, lig=r["lig_code"], n_heavy=r["n_heavy"], has_basic=1,
                             n_idx=idx, kind=kind, d_N_carboxylate=round(best[0], 2),
                             entry_residue="%s%d/%s" % (best[1][0], best[1][1], best[1][2]) if best[1] else "",
                             site_label=lab, label_d=round(lab_d, 2)))
    cols = ["entry", "lig", "n_heavy", "has_basic", "n_idx", "kind", "d_N_carboxylate",
            "entry_residue", "site_label", "label_d"]
    with io.open(OUT / "public_anchor_survey.csv", "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)

    print("site-0 public ligands read: %d  (skipped %d: %s)" % (n_lig, len(skipped), skipped[:12]))
    print("with >= 1 basic/cationic N:  %d" % n_basic)
    b = [x for x in rows if x.get("has_basic")]
    # one number per ligand: its CLOSEST basic N to any carboxylate
    per = {}
    for x in b:
        if x["entry"] not in per or x["d_N_carboxylate"] < per[x["entry"]]["d_N_carboxylate"]:
            per[x["entry"]] = x
    ds = np.array([v["d_N_carboxylate"] for v in per.values()])
    for cut in (3.5, 4.0, 4.5, 5.0, 6.0):
        print("  closest basic N within %.1f A of a carboxylate O: %3d / %d = %.0f%%" % (
            cut, int((ds <= cut).sum()), len(ds), 100.0 * (ds <= cut).mean()))
    import collections
    # `site_label` is NOT usable: the aligned library frame is not the 29HN.cif frame, so every
    # label comes back "unmatched" (kept in the CSV for provenance).  `entry_residue` is, because
    # the aligned receptors use standard numbering (NS2B Asp83 = A83, NS3 Asp129 = B129,
    # catalytic Asp75 = B75) in every entry.
    c = collections.Counter(v["entry_residue"] for v in per.values() if v["d_N_carboxylate"] <= 4.5)
    print("which carboxylate (entry residue; A83 = NS2B Asp83, B129 = NS3 Asp129, B75 = catalytic), N within 4.5 A:")
    for k, v in c.most_common():
        print("  %-34s %3d" % (k, v))
    # Which acid wins depends on size and era (PLAN.md F249): split the same ligands both ways.
    date = {r["entry"]: r["deposit_date"] for r in lib}
    near = [v for v in per.values() if v["d_N_carboxylate"] <= 4.5]
    n_of = lambda v: int(v["n_heavy"])
    splits = (
        ("heavy atoms", lambda v: "<14" if n_of(v) < 14 else "14-19" if n_of(v) < 20
         else "20-25" if n_of(v) < 26 else ">=26", ("<14", "14-19", "20-25", ">=26")),
        ("release", lambda v: "2025" if date[v["entry"]] >= "2025" else "2016-2024",
         ("2016-2024", "2025")),
    )
    for label, fn, order in splits:
        print("by %s (ligands with the closest basic N within 4.5 A; A83 : B129 : B75):" % label)
        for key in order:
            cnt = collections.Counter(v["entry_residue"].split("/")[0] for v in near if fn(v) == key)
            print("  %-10s %3d : %3d : %3d" % (key, cnt["A83"], cnt["B129"], cnt["B75"]))
    print("-> %s" % (OUT / "public_anchor_survey.csv"))


if __name__ == "__main__":
    sys.exit(main())
