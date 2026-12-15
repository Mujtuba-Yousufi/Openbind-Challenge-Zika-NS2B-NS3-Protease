#!/usr/bin/env python3
"""Verify the submitted archive from its OWN bytes. Standard library only.

    python scripts/verify_archive.py [predictions/openbind_bc1_arb4.zip]

Everything is read from the zip, never from a directory it was built from:

  1. the zip's md5 and size match the identity filed when it was uploaded
  2. 400 members, all at the root, named blind_challenge_001.pdb .. _400.pdb, CRCs good
  3. every member parses as a single-model complex with chains A, B and C only,
     NS2B (A) = 46 residues, NS3 (B) = 168 residues, and exactly one residue
     named LIG (on chain C)
  4. the per-member md5s match predictions/arb4_member_md5.txt (when present)
  5. the content digest (md5 over each member name plus its raw md5, in name order)
     matches the one filed at upload time

The content digest, not the zip md5, is the identity that survives re-zipping: the
zip is not byte-reproducible (re-compressing identical members moves its md5).

Exit code 0 = every check passed, 1 = at least one failed.
"""
from __future__ import annotations

import hashlib
import pathlib
import sys
import zipfile

HERE = pathlib.Path(__file__).resolve().parent
REPO = HERE.parent
DEFAULT_ZIP = REPO / "predictions" / "openbind_bc1_arb4.zip"
MEMBER_MD5 = REPO / "predictions" / "arb4_member_md5.txt"

# Identity of the archive as uploaded (the entry named `arb4`).
FILED = {
    "openbind_bc1_arb4.zip": {
        "md5": "448440b070115f4c917e6b5b9e129895",
        "size": 13093557,
        "digest": "e62ea22c6db2da225ae3fcc1b0043bde",
    }
}
N_RES = {"A": 46, "B": 168}   # NS2B construct, NS3 construct (challenge FASTA)

ok = True


def check(label: str, cond: bool, extra: str = "") -> bool:
    global ok
    ok = ok and bool(cond)
    print("  %-4s %s %s" % ("OK" if cond else "FAIL", label, extra))
    return bool(cond)


def md5(b: bytes) -> str:
    return hashlib.md5(b).hexdigest()


def shape(text: str) -> dict:
    """Chains, residues per chain, LIG residues and model count of one PDB file."""
    chains: dict[str, set] = {}
    lig = set()
    models = 0
    for line in text.splitlines():
        rec = line[:6].strip()
        if rec == "MODEL":
            models += 1
        if rec in ("ATOM", "HETATM"):
            ch = line[21]
            res = (line[22:26], line[26])
            chains.setdefault(ch, set()).add(res)
            if line[17:20].strip() == "LIG":
                lig.add((ch, res))
    return {"chains": {c: len(r) for c, r in chains.items()}, "lig": lig, "models": models}


def main() -> int:
    zp = pathlib.Path(sys.argv[1]) if len(sys.argv) > 1 else DEFAULT_ZIP
    print("verifying %s (read from the zip's own bytes)" % zp)
    raw = zp.read_bytes()
    filed = FILED.get(zp.name)
    if filed:
        check("zip md5 == the identity filed at upload", md5(raw) == filed["md5"], md5(raw))
        check("zip size == filed", len(raw) == filed["size"], str(len(raw)))
    else:
        print("  note: no filed identity for %r; checking structure only" % zp.name)

    with zipfile.ZipFile(zp) as z:
        bad = z.testzip()
        names = sorted(z.namelist())
        data = {n: z.read(n) for n in names}
    check("zip CRCs all good", bad is None, str(bad))
    check("400 members, flat, all .pdb",
          len(names) == 400 and all("/" not in n and "\\" not in n and n.endswith(".pdb") for n in names), str(len(names)))
    check("names are exactly blind_challenge_001..400",
          names == ["blind_challenge_%03d.pdb" % i for i in range(1, 401)])

    bad_shape = []
    for n in names:
        s = shape(data[n].decode("utf-8", "replace"))
        good = (set(s["chains"]) == {"A", "B", "C"}
                and all(s["chains"][c] == k for c, k in N_RES.items())
                and len(s["lig"]) == 1 and next(iter(s["lig"]))[0] == "C"
                and s["models"] <= 1)
        if not good:
            bad_shape.append((n, s["chains"], len(s["lig"]), s["models"]))
    check("every member: chains A/B/C only, A = %d and B = %d residues, one LIG on chain C, one model"
          % (N_RES["A"], N_RES["B"]), not bad_shape, str(bad_shape[:2]))

    member_md5 = {n: md5(data[n]) for n in names}
    if MEMBER_MD5.is_file():
        want = {}
        for line in MEMBER_MD5.read_text(encoding="utf-8").splitlines():
            if line.strip():
                h, name = line.split()
                want[name] = h
        diff = [n for n in names if want.get(n) != member_md5[n]]
        check("per-member md5 == predictions/arb4_member_md5.txt (%d lines)" % len(want),
              not diff and len(want) == 400, str(diff[:3]))

    agg = hashlib.md5()
    for n in names:
        agg.update(n.encode())
        agg.update(bytes.fromhex(member_md5[n]))
    if filed:
        check("content digest == filed", agg.hexdigest() == filed["digest"], agg.hexdigest())
    else:
        print("  content digest = %s" % agg.hexdigest())

    print("RESULT:", "ALL CHECKS PASSED" if ok else "CHECK FAILED")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
