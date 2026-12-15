"""Package the 400 poses into the upload .zip, and verify the archive itself.

The Space requires "a .zip archive containing exactly 400 .pdb files, one per
compound, named after the compound identifier (e.g. blind_challenge_001.pdb),
each a full protein-ligand complex with the ligand residue named LIG."

Everything is re-checked against the ARCHIVE's own bytes rather than against the
directory it was built from, because the archive is what gets uploaded:

  * exactly 400 members, all at the archive root, all `*.pdb`
  * names are exactly the 400 blinded compound identifiers -- no extras, none
    missing, no directory prefix, no `__MACOSX`, no nested folder
  * every member parses, has chains A/B/C and exactly one LIG residue
  * every member is byte-identical to the submission file it came from

Usage:
  python scripts/package_submission.py
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import io
import pathlib
import sys
import zipfile

import gemmi

PROJECT = pathlib.Path(__file__).resolve().parent.parent
D = PROJECT / "data/cofold_prod"
SUB = D / "submission"
BLIND = PROJECT / "data/test_blinded.csv"
OUT = D / "openbind_bc1_submission.zip"


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--sub", default="submission")
    ap.add_argument("--zip", dest="zipname",
                    default="openbind_bc1_submission.zip")
    args = ap.parse_args()
    global SUB, OUT
    SUB, OUT = D / args.sub, D / args.zipname
    print(f"packaging {SUB} -> {OUT.name}")
    want = [r["Molecule_Name"] for r in
            csv.DictReader(open(BLIND, encoding="utf-8"))]
    if len(want) != 400 or len(set(want)) != 400:
        print(f"ABORT: blinded list has {len(want)} rows, "
              f"{len(set(want))} unique", file=sys.stderr)
        return 1

    src = {p.stem: p for p in sorted(SUB.glob("*.pdb"))}
    missing = [n for n in want if n not in src]
    extra = sorted(set(src) - set(want))
    if missing or extra:
        print(f"ABORT: missing {len(missing)} {missing[:4]}, "
              f"extra {len(extra)} {extra[:4]}", file=sys.stderr)
        return 1

    if OUT.exists():
        OUT.unlink()
    # deflate, flat, deterministic order; no directory entries
    with zipfile.ZipFile(OUT, "w", zipfile.ZIP_DEFLATED,
                         compresslevel=9) as z:
        for n in want:
            z.write(src[n], arcname=f"{n}.pdb")

    # ---------------- verify the ARCHIVE, not the directory ----------------
    fail = []
    with zipfile.ZipFile(OUT) as z:
        names = z.namelist()
        if len(names) != 400:
            fail.append(f"{len(names)} members, expected 400")
        if sorted(names) != sorted(f"{n}.pdb" for n in want):
            fail.append("member names are not exactly the 400 identifiers")
        for nm in names:
            if "/" in nm or "\\" in nm:
                fail.append(f"{nm}: not at the archive root")
            info = z.getinfo(nm)
            if info.is_dir():
                fail.append(f"{nm}: directory entry")
        for nm in names:
            raw = z.read(nm)
            stem = nm[:-4]
            if hashlib.md5(raw).hexdigest() != \
                    hashlib.md5(src[stem].read_bytes()).hexdigest():
                fail.append(f"{nm}: archive copy differs from the source file")
                continue
            st = gemmi.read_pdb_string(raw.decode("utf-8"))
            chains = [c.name for c in st[0]]
            lig = [r for c in st[0] for r in c if r.name == "LIG"]
            if sorted(chains) != ["A", "B", "C"]:
                fail.append(f"{nm}: chains {chains}, expected A/B/C")
            if len(lig) != 1:
                fail.append(f"{nm}: {len(lig)} LIG residues, expected 1")
            if len(st) != 1:
                fail.append(f"{nm}: {len(st)} models, expected 1")

    size = OUT.stat().st_size
    print(f"wrote {OUT}")
    print(f"  members: 400 .pdb, flat at the archive root")
    print(f"  size   : {size/1e6:.1f} MB")
    if fail:
        print(f"\nABORT: {len(fail)} archive checks failed:", file=sys.stderr)
        for f in fail[:12]:
            print(f"  {f}", file=sys.stderr)
        return 1
    print("  archive checks: 400/400 parse, chains A/B/C, exactly one LIG, "
          "one model, byte-identical to source")
    print("\nREADY TO UPLOAD")
    return 0


if __name__ == "__main__":
    sys.exit(main())
