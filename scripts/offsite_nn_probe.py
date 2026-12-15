"""Do any blinded compounds look like the library's NON-active-site binders?

Library sites (data/library/library.csv `site`): 0 = active site (183 of 197);
1-6 = everything else (14 entries). Every shipped pose is forced into the active
site by the `d_cat <= 11.83 A` gate, so a blinded compound whose true pose is at
another site cannot score. This asks the cheapest possible question: is any
blinded compound nearer (Morgan-2 Tanimoto) to a non-active-site library ligand
than to any active-site one?

Zero slots. Output: data/anchor/offsite_nn.csv + a printed table.
"""
import csv
import io
import pathlib
import sys

from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import AllChem

RDLogger.DisableLog("rdApp.*")
P = pathlib.Path(__file__).resolve().parent.parent


def fp(smi):
    m = Chem.MolFromSmiles(smi)
    if m is None:
        return None
    return AllChem.GetMorganFingerprintAsBitVect(m, 2, 2048)


def main():
    lib = list(csv.DictReader(io.open(P / "data/library/library.csv", encoding="utf-8")))
    on, off = [], []
    for r in lib:
        f = fp(r["smiles"])
        if f is None:
            continue
        (on if r["site"] == "0" else off).append((r, f))
    print("library: active-site %d | other-site %d" % (len(on), len(off)))
    print("\nthe non-active-site ligands:")
    for r, _ in sorted(off, key=lambda t: t[0]["site"]):
        print("  site %s  %-5s %-5s HA=%-3s %s  centroid=%s  %s" % (
            r["site"], r["entry"], r["lig_code"], r["n_heavy"], r["deposit_date"],
            r["lig_centroid"], r["smiles"]))

    rows = []
    with io.open(P / "data/test_blinded.csv", encoding="utf-8") as fh:
        for b in csv.DictReader(fh):
            f = fp(b["SMILES"])
            if f is None:
                continue
            sim_on = [(DataStructs.TanimotoSimilarity(f, g), r["entry"]) for r, g in on]
            sim_off = [(DataStructs.TanimotoSimilarity(f, g), r["entry"], r["site"]) for r, g in off]
            bo = max(sim_on)
            bf = max(sim_off)
            rows.append(dict(name=b["Molecule_Name"], smiles=b["SMILES"],
                             best_on=round(bo[0], 3), on_entry=bo[1],
                             best_off=round(bf[0], 3), off_entry=bf[1], off_site=bf[2]))
    out = P / "data/anchor/offsite_nn.csv"
    out.parent.mkdir(parents=True, exist_ok=True)
    with io.open(out, "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print("\nblinded compounds: %d" % len(rows))
    for cut in (0.3, 0.4, 0.5, 0.6):
        n = sum(1 for r in rows if r["best_off"] >= cut)
        n2 = sum(1 for r in rows if r["best_off"] >= cut and r["best_off"] >= r["best_on"])
        print("  best non-active-site Tanimoto >= %.1f: %3d compounds | of which at least as close as any active-site ligand: %d" % (cut, n, n2))
    print("\ntop 20 by best_off:")
    for r in sorted(rows, key=lambda r: -r["best_off"])[:20]:
        print("  %s off=%.2f (%s, site %s) on=%.2f (%s)  %s" % (
            r["name"][-3:], r["best_off"], r["off_entry"], r["off_site"], r["best_on"], r["on_entry"], r["smiles"]))
    print("-> %s" % out)


if __name__ == "__main__":
    sys.exit(main())
