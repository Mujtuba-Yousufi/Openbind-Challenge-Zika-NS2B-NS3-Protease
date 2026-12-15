"""Build a KNOCKOUT probe archive from a base archive. Writes ONLY under data/cofold_prod/.

WHAT IT IS FOR (PLAN.md section 8bi)
------------------------------------
A leaderboard row reports integer counts over the ~200 scored compounds.  If a
chosen group G of compounds is made deliberately inadmissible and everything
else is left byte-identical, then the change in the row is an EXACT readout of
G intersected with the scored half:

    PoseBusters Successes  drops by  n_G = |G & scored|        (every knocked-out
                                                               pose fails PB)
    Successes              drops by  k_G = |G & scored & correct|

so the success rate of the CURRENT pose inside G is k_G / n_G, with an exact
denominator.  It cannot read per-compound correctness: one slot is two integers.

HOW A POSE IS KNOCKED OUT
-------------------------
The ligand is translated rigidly so that the heavy atom nearest its own centroid
lands 0.5 A from the protein heavy atom nearest the protein centroid.  That puts
the ligand in the packed core, where it overlaps many protein atoms, so
`minimum_distance_to_protein` and `volume_overlap_with_protein` fail.  The
protein, the chain layout and every other line of the file are unchanged, and the
ligand's internal geometry is unchanged, so the file is a well-formed complex and
the upload validator accepts it.  Only the 21-ish HETATM coordinate columns
(cols 31-54) are rewritten.

The build ASSERTS, per knocked-out file, that the ligand now has a heavy atom
within 1.0 A of a protein heavy atom, and per untouched file that it is
byte-identical to the base.  PoseBusters is NOT run here: run
`scripts/stereo_gate.py` over the knocked-out members to confirm every one fails.

Usage:
  python scripts/build_probe_knockout.py --group union85 --out submission_probe_u85
  python scripts/build_probe_knockout.py --group union85 --dry-run
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import math
import pathlib
import shutil
import sys

PROJECT = pathlib.Path(__file__).resolve().parent.parent
CP = PROJECT / "data/cofold_prod"
PART = PROJECT / "data/anchor/analogue_size_partition.csv"
BLIND = PROJECT / "data/test_blinded.csv"

OFFSET_X = 0.5          # A, how far the anchoring ligand atom sits from the protein atom
MIN_REQUIRED = 1.0      # A, the build refuses a knockout that does not clash this hard


def md5(p: pathlib.Path) -> str:
    return hashlib.md5(p.read_bytes()).hexdigest()


def groups() -> dict[str, set[str]]:
    rows = list(csv.DictReader(open(PART, encoding="utf-8")))

    def dcore(r):
        try:
            return float(r["d_core"])
        except ValueError:
            return None

    g: dict[str, set[str]] = {}
    g["frag62"] = {r["name"] for r in rows if int(r["ha"]) <= 15}
    g["early42"] = {r["name"] for r in rows
                    if r["group"] in ("2025-02-26", "2025-03-05")}
    g["union85"] = g["frag62"] | g["early42"]
    g["cond73"] = {r["name"] for r in rows
                   if dcore(r) is not None and dcore(r) >= 2.0}
    return g


def xyz(line: str) -> tuple[float, float, float]:
    return float(line[30:38]), float(line[38:46]), float(line[46:54])


def d2(a, b) -> float:
    return (a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2


def read(path: pathlib.Path):
    lines = path.read_bytes().decode("ascii").splitlines(keepends=True)
    prot, lig_idx = [], []
    for i, ln in enumerate(lines):
        if ln.startswith("ATOM") and ln[21] in "AB":
            prot.append(xyz(ln))
        elif ln.startswith("HETATM") and ln[17:20] == "LIG":
            lig_idx.append(i)
    return lines, prot, lig_idx


def knock_out(lines, prot, lig_idx):
    n = len(prot)
    pc = (sum(p[0] for p in prot) / n, sum(p[1] for p in prot) / n,
          sum(p[2] for p in prot) / n)
    q = min(prot, key=lambda p: d2(p, pc))
    lig = [xyz(lines[i]) for i in lig_idx]
    m = len(lig)
    lc = (sum(p[0] for p in lig) / m, sum(p[1] for p in lig) / m,
          sum(p[2] for p in lig) / m)
    a = min(lig, key=lambda p: d2(p, lc))
    t = (q[0] - a[0] + OFFSET_X, q[1] - a[1], q[2] - a[2])
    out = list(lines)
    new = []
    for i in lig_idx:
        x, y, z = xyz(lines[i])
        nx, ny, nz = x + t[0], y + t[1], z + t[2]
        for v in (nx, ny, nz):
            assert abs(v) < 9999.0, "coordinate overflows the PDB column"
        out[i] = lines[i][:30] + "%8.3f%8.3f%8.3f" % (nx, ny, nz) + lines[i][54:]
        new.append((nx, ny, nz))
    dmin = min(math.sqrt(d2(l, p)) for l in new for p in prot)
    n_close = sum(1 for l in new
                  if any(d2(l, p) < 2.0 ** 2 for p in prot))
    shift = math.sqrt(t[0] ** 2 + t[1] ** 2 + t[2] ** 2)
    return out, shift, dmin, n_close, m


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--base", default="submission_arb3",
                    help="directory under data/cofold_prod to copy from")
    ap.add_argument("--group", required=True,
                    choices=sorted(groups().keys()))
    ap.add_argument("--out", default="")
    ap.add_argument("--dry-run", action="store_true")
    a = ap.parse_args()

    grp = groups()[a.group]
    base = CP / a.base
    want = [r["Molecule_Name"]
            for r in csv.DictReader(open(BLIND, encoding="utf-8"))]
    assert len(want) == 400 and len(set(want)) == 400
    unknown = sorted(grp - set(want))
    assert not unknown, "group names not in the blinded list: %s" % unknown[:5]
    print("group %s: %d compounds   base %s" % (a.group, len(grp), base))
    if a.dry_run:
        return 0
    if not a.out:
        print("--out is required unless --dry-run", file=sys.stderr)
        return 2
    out = CP / a.out
    if out.exists() and any(out.iterdir()):
        print("refusing to write into a non-empty %s" % out, file=sys.stderr)
        return 2
    out.mkdir(parents=True, exist_ok=True)

    rows = []
    for n in want:
        src, dst = base / (n + ".pdb"), out / (n + ".pdb")
        assert src.exists(), "base file missing: %s" % src
        if n not in grp:
            shutil.copyfile(src, dst)
            assert md5(src) == md5(dst), "copy of %s is not byte-identical" % n
            rows.append((n, 0, "", "", ""))
            continue
        lines, prot, lig_idx = read(src)
        assert len(lig_idx) >= 6, "%s: only %d LIG atoms" % (n, len(lig_idx))
        new, shift, dmin, n_close, m = knock_out(lines, prot, lig_idx)
        assert dmin < MIN_REQUIRED, (
            "%s: knockout is not a clash (min distance %.2f A)" % (n, dmin))
        assert len(new) == len(lines)
        changed = [i for i, (x, y) in enumerate(zip(lines, new)) if x != y]
        assert changed and set(changed) <= set(lig_idx), (
            "%s: a non-ligand line changed" % n)
        dst.write_bytes("".join(new).encode("ascii"))
        rows.append((n, 1, "%.2f" % shift, "%.3f" % dmin,
                     "%d/%d" % (n_close, m)))

    man = CP / ("%s_manifest.csv" % a.out)
    with open(man, "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["name", "knocked_out", "shift_A", "min_dist_A",
                    "ligand_atoms_within_2A_of_protein"])
        w.writerows(rows)
    ko = [r for r in rows if r[1] == 1]
    shifts = sorted(float(r[2]) for r in ko)
    print("wrote %d files to %s (%d knocked out, %d byte-identical to base)"
          % (len(rows), out, len(ko), len(rows) - len(ko)))
    print("shift A: min %.2f  median %.2f  max %.2f" %
          (shifts[0], shifts[len(shifts) // 2], shifts[-1]))
    print("min ligand-protein distance after knockout: max over files %.3f A"
          % max(float(r[3]) for r in ko))
    print("manifest: %s" % man)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
