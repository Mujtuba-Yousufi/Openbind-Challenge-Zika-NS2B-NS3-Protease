"""Where are the library's ligand sites relative to the catalytic serine?  (PLAN.md F250)

For every library entry: distance from the ligand centroid (library.csv `lig_centroid`, aligned
common frame) to the catalytic Ser135 OG (chain B, residue 135, atom OG, of that entry's own
aligned receptor in data/library/aligned/).  An entry whose receptor does not model B135 falls back
to the median OG over the other entries (the aligned receptors agree on it to < 1 A) and is
counted.

This is the geometry behind `d_cat <= 11.83 A` being a statement about where the REFERENCE sits:
bench150 has only site-0 references, so it cannot test an off-site pose.

Also lists the off-site entries (site != 0) with size, date and a basic-amine flag, and the date
groups (library `deposit_date` is the release date; 9RM4/6/7 and 6L4Z carry none).

Writes data/anchor/site_distance.csv.
"""
import collections
import csv
import io
import math
import pathlib
import statistics
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from rdkit import Chem  # noqa: E402

import anchor_survey  # noqa: E402  (for basic_nitrogens; importing it does not run main)

P = pathlib.Path(__file__).resolve().parents[1]


def ser135_og(pdb):
    for line in io.open(pdb, encoding="utf-8", errors="replace"):
        if (line.startswith("ATOM") and line[12:16].strip() == "OG" and line[17:20] == "SER"
                and line[21] == "B" and line[22:26].strip() == "135"):
            return (float(line[30:38]), float(line[38:46]), float(line[46:54]))
    return None


with io.open(P / "data/library/library.csv", encoding="utf-8") as fh:
    lib = list(csv.DictReader(fh))

ogs = {r["entry"]: ser135_og(P / "data/library/aligned" / (r["entry"] + ".pdb")) for r in lib}
have = [o for o in ogs.values() if o]
med = tuple(statistics.median(o[i] for o in have) for i in range(3))
fallback = [e for e, o in ogs.items() if o is None]

rows = []
for r in lib:
    c = tuple(float(x) for x in r["lig_centroid"].split())
    og = ogs[r["entry"]] or med
    rows.append(dict(entry=r["entry"], lig=r["lig_code"], date=r["deposit_date"], n_heavy=int(r["n_heavy"]),
                     site=r["site"], d_ser135_og=round(math.dist(c, og), 2)))
with io.open(P / "data/anchor/site_distance.csv", "w", encoding="utf-8", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)

print("library entries %d; OG fallback (B135 not modelled): %s" % (len(rows), fallback))
print("OG spread over the entries that model it: max deviation from the median %.2f A" %
      max(math.dist(o, med) for o in have))
print("\nsite  n   median d(centroid, Ser135 OG)   range")
by = collections.defaultdict(list)
for x in rows:
    by[x["site"]].append(x["d_ser135_og"])
for s in sorted(by):
    v = by[s]
    print("  %s %3d   %5.1f A                        %.1f - %.1f" % (s, len(v), statistics.median(v), min(v), max(v)))

off = [x for x in rows if x["site"] != "0"]
print("\nsize: off-site %d, max heavy atoms %d; entries above 18 HA: %d, off-site among them %d; "
      "entries <= 18 HA: %d, off-site %d (%.0f%%)" % (
          len(off), max(x["n_heavy"] for x in off), sum(1 for x in rows if x["n_heavy"] > 18),
          sum(1 for x in off if x["n_heavy"] > 18), sum(1 for x in rows if x["n_heavy"] <= 18),
          sum(1 for x in off if x["n_heavy"] <= 18),
          100 * sum(1 for x in off if x["n_heavy"] <= 18) / sum(1 for x in rows if x["n_heavy"] <= 18)))

print("\ndate group           n  off-site")
dg = collections.defaultdict(lambda: [0, 0])
for x in rows:
    k = x["date"] or "(undated)"
    dg[k][0] += 1
    dg[k][1] += x["site"] != "0"
for k in sorted(dg):
    if dg[k][1] or dg[k][0] >= 15:
        print("  %-14s %3d  %3d" % (k, dg[k][0], dg[k][1]))
g = ("2025-02-26", "2025-03-05", "2025-04-23", "2025-05-28")
print("  groups 2025-02-26/03-05/04-23/05-28: n=%d off-site=%d" % (sum(dg[k][0] for k in g), sum(dg[k][1] for k in g)))
g2 = ("2025-10-29", "2025-11-12")
print("  groups 2025-10-29/11-12:             n=%d off-site=%d" % (sum(dg[k][0] for k in g2), sum(dg[k][1] for k in g2)))

print("\noff-site entries (aliphatic amine / amidine by the survey's rule):")
sm = {r["entry"]: r["smiles"] for r in lib}
for x in sorted(off, key=lambda t: (t["site"], t["entry"])):
    mol = Chem.MolFromSmiles(sm[x["entry"]])
    amine = bool(mol and anchor_survey.basic_nitrogens(mol))
    print("  site %s %-5s %-10s HA %2d  d(Ser OG) %5.1f A  basic N: %s  %s" % (
        x["site"], x["entry"], x["date"] or "(undated)", x["n_heavy"], x["d_ser135_og"], "yes" if amine else "no ", sm[x["entry"]]))
s4 = [x for x in off if x["site"] == "4"]
print("site 4: %d entries, %d carry a basic N" % (len(s4), sum(1 for x in s4 if anchor_survey.basic_nitrogens(Chem.MolFromSmiles(sm[x["entry"]])))))
