"""Build pocket-conditioned Boltz-2 inputs for the 10 off-site queries.

Pre-registered in `data/cofold_prod/PREDICTION_offsite_pocket.md`. The 10 poses
in the shipped submission sit 18.8-23.0 A from the catalytic Ser OG, and the
references top out at 9.69 A, so BiSyRMSD < 1.5 A is geometrically impossible
for all ten. This adds the one pocket constraint the references all satisfy.

Each YAML is the production YAML plus:

    constraints:
      - pocket:
          binder: C
          contacts: [[B, <catalytic Ser, 1-based>]]
          max_distance: 6.0

The Ser index is found by the GTSGSP MOTIF in the chain-B sequence of each
YAML, never hard-coded, and asserted to be a serine.

Every YAML is read back and the SMILES compared, because these are built by
dict -> yaml.dump and boltz skips an unparseable record while still exiting 0
(`hand-built-yaml-needs-roundtrip`).

Usage:
  python scripts/pocket_build_inputs.py
"""
from __future__ import annotations

import csv
import pathlib
import shutil
import sys

import yaml

PROJECT = pathlib.Path(__file__).resolve().parent.parent
D = PROJECT / "data/cofold_prod"
SRC = pathlib.Path("<WINHOME>/boltz_prod/inputs")
DEST = pathlib.Path("<WINHOME>/boltz_pocket")
MOTIF, MOTIF_OFF = "GTSGSP", 2
MAX_DIST = 6.0
D_CAT_OFF = 12.0


def main() -> int:
    audit = {r["name"]: r for r in
             csv.DictReader(open(D / "site_audit_all400.csv",
                                 encoding="utf-8"))}
    targets = sorted(n for n, r in audit.items()
                     if float(r["d_cat"]) > D_CAT_OFF)
    print(f"off-site targets: {len(targets)}")
    if len(targets) != 10:
        print(f"ABORT: expected 10 off-site queries, found {len(targets)}",
              file=sys.stderr)
        return 1

    inp = DEST / "inputs"
    inp.mkdir(parents=True, exist_ok=True)

    for name in targets:
        src = SRC / f"{name}.yaml"
        if not src.exists():
            print(f"ABORT: no production YAML at {src}", file=sys.stderr)
            return 1
        doc = yaml.safe_load(src.read_text(encoding="utf-8"))

        # locate chain B and the catalytic serine BY MOTIF
        bchain = next((s["protein"] for s in doc["sequences"]
                       if s.get("protein", {}).get("id") == "B"), None)
        lig = next((s["ligand"] for s in doc["sequences"] if "ligand" in s),
                   None)
        if bchain is None or lig is None:
            print(f"ABORT: {name}: no chain B or no ligand", file=sys.stderr)
            return 1
        seq = bchain["sequence"]
        if seq.count(MOTIF) != 1:
            print(f"ABORT: {name}: {seq.count(MOTIF)} copies of {MOTIF}",
                  file=sys.stderr)
            return 1
        ser0 = seq.index(MOTIF) + MOTIF_OFF
        if seq[ser0] != "S":
            print(f"ABORT: {name}: motif offset hits {seq[ser0]}, not S",
                  file=sys.stderr)
            return 1
        ser1 = ser0 + 1                      # boltz residue indices are 1-based

        doc["constraints"] = [{
            "pocket": {
                "binder": lig["id"],
                "contacts": [[bchain["id"], ser1]],
                "max_distance": MAX_DIST,
            }
        }]

        out = inp / f"{name}.yaml"
        out.write_text(yaml.safe_dump(doc, sort_keys=False, width=10**6),
                       encoding="utf-8")

        # read back: a quoting or dump slip is otherwise invisible until boltz
        # silently skips the record and still exits 0
        back = yaml.safe_load(out.read_text(encoding="utf-8"))
        bl = next(s["ligand"] for s in back["sequences"] if "ligand" in s)
        pc = back["constraints"][0]["pocket"]
        if bl["smiles"] != lig["smiles"]:
            print(f"ABORT: {name}: SMILES did not survive the round-trip\n"
                  f"  wrote {lig['smiles']!r}\n  read  {bl['smiles']!r}",
                  file=sys.stderr)
            return 1
        if pc["contacts"] != [[bchain["id"], ser1]] or \
                pc["max_distance"] != MAX_DIST or pc["binder"] != lig["id"]:
            print(f"ABORT: {name}: constraint did not survive: {pc}",
                  file=sys.stderr)
            return 1
        print(f"  {name}: pocket [B,{ser1}] <= {MAX_DIST} A  "
              f"(shipped d_cat {audit[name]['d_cat']} A)")

    # the MSA paths inside the YAMLs point at boltz_prod/msa, which still
    # exists, so nothing is copied; assert they resolve.
    for s in yaml.safe_load((inp / f"{targets[0]}.yaml")
                            .read_text(encoding="utf-8"))["sequences"]:
        m = s.get("protein", {}).get("msa")
        if m and not pathlib.Path(m).exists():
            print(f"ABORT: MSA missing: {m}", file=sys.stderr)
            return 1

    n = len(list(inp.glob("*.yaml")))
    print(f"\nwrote {n} YAMLs to {inp}")
    if n != len(targets):
        print(f"ABORT: {n} YAMLs for {len(targets)} targets -- stale files?",
              file=sys.stderr)
        return 1
    print(f"\nrun:  boltz predict {inp} --out_dir {DEST / 'out'} "
          f"--diffusion_samples 5 --output_format pdb --no_kernels")
    print(f"then: count prediction dirs -- expect {len(targets)}")
    _ = shutil  # keep the import honest if the copy branch is ever needed
    return 0


if __name__ == "__main__":
    sys.exit(main())
