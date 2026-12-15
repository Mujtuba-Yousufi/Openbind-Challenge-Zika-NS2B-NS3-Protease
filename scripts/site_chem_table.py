"""Is the binding SITE predictable from chemistry class and size in the public library?

Classes (first match wins): primary aliphatic amine, secondary aliphatic amine,
tertiary aliphatic amine, amidine/guanidine, no basic N. Size bins by heavy atoms.
For each cell: library ligands at site 0 vs elsewhere, and the number of
BLINDED compounds in the same cell (so the exposure is visible).
Zero slots. Prints a table; writes data/anchor/site_chem_table.csv.
"""
import collections
import csv
import io
import pathlib
import sys

from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")
P = pathlib.Path(__file__).resolve().parent.parent
PAT = [
    ("primary amine", Chem.MolFromSmarts("[NX3;H2;!$(N-C=[O,S,N]);!$(N-a);!$(N-S);!$(N-N);!$(N-O)][CX4]")),
    ("secondary amine", Chem.MolFromSmarts("[NX3;H1;!$(N-C=[O,S,N]);!$(N-a);!$(N-S);!$(N-N);!$(N-O)]([CX4])[CX4]")),
    ("tertiary amine", Chem.MolFromSmarts("[NX3;H0;!$(N-C=[O,S,N]);!$(N-a);!$(N-S);!$(N-N);!$(N-O)]([CX4])([CX4])[CX4]")),
    ("amidine/guanidine", Chem.MolFromSmarts("[NX3;!$(N-C=O)]-C=[NX2;!$(N-a)]")),
]


def cls(smi):
    m = Chem.MolFromSmiles(smi)
    if m is None:
        return None, None
    for name, p in PAT:
        if m.HasSubstructMatch(p):
            return name, m.GetNumHeavyAtoms()
    return "no basic N", m.GetNumHeavyAtoms()


def sbin(h):
    return "<=12" if h <= 12 else "13-15" if h <= 15 else "16-18" if h <= 18 else "19-22" if h <= 22 else ">=23"


def main():
    lib = list(csv.DictReader(io.open(P / "data/library/library.csv", encoding="utf-8")))
    blind = list(csv.DictReader(io.open(P / "data/test_blinded.csv", encoding="utf-8")))
    tab = collections.defaultdict(lambda: [0, 0, 0])  # site0, other, blinded
    for r in lib:
        c, h = cls(r["smiles"])
        if c is None:
            continue
        tab[(c, sbin(h))][0 if r["site"] == "0" else 1] += 1
    for b in blind:
        c, h = cls(b["SMILES"])
        if c is None:
            continue
        tab[(c, sbin(h))][2] += 1
    order = ["primary amine", "secondary amine", "tertiary amine", "amidine/guanidine", "no basic N"]
    bins = ["<=12", "13-15", "16-18", "19-22", ">=23"]
    out = P / "data/anchor/site_chem_table.csv"
    out.parent.mkdir(parents=True, exist_ok=True)
    with io.open(out, "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["class", "heavy_atoms", "library_site0", "library_other_site", "blinded"])
        print("%-18s %-6s | library site0 / other | blinded" % ("class", "HA"))
        for c in order:
            for b in bins:
                s0, so, bl = tab[(c, b)]
                if s0 + so + bl == 0:
                    continue
                w.writerow([c, b, s0, so, bl])
                flag = "  <-- off-site seen" if so else ""
                print("%-18s %-6s | %3d / %-3d            | %3d%s" % (c, b, s0, so, bl, flag))
    tot = [sum(v[i] for v in tab.values()) for i in range(3)]
    print("totals: library site0 %d, other %d, blinded %d" % tuple(tot))
    print("-> %s" % out)


if __name__ == "__main__":
    sys.exit(main())
