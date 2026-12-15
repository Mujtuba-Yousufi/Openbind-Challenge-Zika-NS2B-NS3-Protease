"""Read-only verification of the submission directory. Writes nothing.

`assemble_cofold_submission.py` carries the shape and upload-validator checks,
but it also WRITES model_0 and now refuses to run at all (it would revert the
pose selection). That left the submission with no runnable integrity check.
This is that check, with no write path of any kind.

Three things, none of which needs a reference structure:

  1. submission shape -- chains A/B/C, exactly one LIG residue, one model.
  2. the upload validator -- LIG connectivity must match the blinded SMILES
     via AssignBondOrdersFromTemplate, the same call the official validator
     makes. A failure here is a REJECTED UPLOAD, not a low score.
  3. provenance -- every submission file must be byte-identical to the
     prediction file that `selected_poses.csv` says was chosen, from the run
     its `source` column names.

Usage:
  python scripts/verify_submission.py
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import pathlib
import sys
import tempfile

import gemmi

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from score_submission import ligand_mol, split_complex  # noqa: E402

PROJECT = pathlib.Path(__file__).resolve().parent.parent
RUNS = {
    "template-free": pathlib.Path(
        "<WINHOME>/boltz_prod/out/boltz_results_inputs/predictions"
    ),
    "potentials": pathlib.Path(
        "<WINHOME>/boltz_pot/out/boltz_results_inputs/predictions"
    ),
    # the pocket-conditioned repair run for the 10 off-site queries (PLAN.md
    # 8b); a third source, so provenance checks keep working after the swap
    "pocket": pathlib.Path(
        "<WINHOME>/boltz_pocket/out/boltz_results_inputs/predictions"
    ),
}
OUT = PROJECT / "data/cofold_prod"
SUB = OUT / "submission"
BLIND = PROJECT / "data/test_blinded.csv"


def md5(p: pathlib.Path) -> str:
    return hashlib.md5(p.read_bytes()).hexdigest()


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--sub", default="submission",
                    help="directory under data/cofold_prod to verify")
    ap.add_argument("--selected", default="selected_poses.csv",
                    help="selection CSV under data/cofold_prod")
    ap.add_argument("--src-col", default="",
                    help="column holding the source path directly; "
                         "bypasses the RUNS map")
    args = ap.parse_args()
    sub = OUT / args.sub
    smiles = {
        r["Molecule_Name"]: r["SMILES"]
        for r in csv.DictReader(open(BLIND, encoding="utf-8"))
    }
    sel = {
        r["name"]: r
        for r in csv.DictReader(open(OUT / args.selected,
                                     encoding="utf-8"))
    }
    files = sorted(sub.glob("*.pdb"))
    print(f"verifying        : {sub}")
    print(f"submission files : {len(files)}")
    print(f"blinded compounds: {len(smiles)}")
    print(f"selection rows   : {len(sel)}")

    missing = sorted(set(smiles) - {p.stem for p in files})
    extra = sorted({p.stem for p in files} - set(smiles))
    if missing or extra:
        print(f"MISSING {len(missing)} {missing[:5]}", file=sys.stderr)
        print(f"EXTRA   {len(extra)} {extra[:5]}", file=sys.stderr)
        return 1

    bad_shape, bad_val, bad_prov, no_row = [], [], [], []
    src_count: dict[str, int] = {}
    tmp = pathlib.Path(tempfile.mkdtemp(prefix="verify_"))

    for i, pdb in enumerate(files, 1):
        name = pdb.stem
        st = gemmi.read_structure(str(pdb))
        st.remove_waters()
        chains = sorted(c.name for c in st[0])
        n_lig = sum(1 for c in st[0] for r in c if r.name == "LIG")
        if not (chains == ["A", "B", "C"] and n_lig == 1 and len(st) == 1):
            bad_shape.append(
                (name, f"chains={chains} n_LIG={n_lig} models={len(st)}")
            )

        _, lig_pdb = split_complex(pdb, tmp)
        _, err = ligand_mol(lig_pdb, smiles[name])
        if err:
            bad_val.append((name, err))

        row = sel.get(name)
        if row is None:
            no_row.append(name)
        else:
            src = row.get("source") or (
                "direct-path" if args.src_col else "template-free")
            src_count[src] = src_count.get(src, 0) + 1
            if args.src_col:
                orig = pathlib.Path(row[args.src_col])
                if not orig.exists():
                    bad_prov.append((name, f"source missing: {orig}"))
                elif md5(orig) != md5(pdb):
                    bad_prov.append(
                        (name, f"not byte-identical to {orig.name}"))
                root = None
            else:
                root = RUNS.get(src)
            if args.src_col:
                pass
            elif root is None:
                bad_prov.append((name, f"unknown source {src!r}"))
            else:
                orig = root / name / f"{name}_model_{row['sample']}.pdb"
                if not orig.exists():
                    bad_prov.append((name, f"source file missing: {orig}"))
                elif md5(orig) != md5(pdb):
                    bad_prov.append(
                        (name, f"not byte-identical to {src} sample "
                               f"{row['sample']}")
                    )
        if i % 100 == 0:
            print(f"  {i}/{len(files)}", flush=True)

    print("")
    print(f"shape ok      : {len(files) - len(bad_shape)}/{len(files)}")
    print(f"validator ok  : {len(files) - len(bad_val)}/{len(files)}")
    print(f"provenance ok : {len(files) - len(bad_prov) - len(no_row)}"
          f"/{len(files)}")
    print(f"pose source   : "
          + "  ".join(f"{k} {v}" for k, v in sorted(src_count.items())))

    fail = False
    for lab, lst in (("SHAPE", bad_shape), ("VALIDATOR", bad_val),
                     ("PROVENANCE", bad_prov)):
        if lst:
            fail = True
            print(f"\n{lab} failures ({len(lst)}):", file=sys.stderr)
            for name, why in lst[:20]:
                print(f"  {name}: {why}", file=sys.stderr)
    if no_row:
        fail = True
        print(f"\nno selection row ({len(no_row)}): {no_row[:10]}",
              file=sys.stderr)
    if not fail:
        print("\nall checks pass; nothing was written")
    return 1 if fail else 0


if __name__ == "__main__":
    sys.exit(main())
