"""Build the pocket-conditioned bench arm: arm A plus one constraint, nothing else.

Pre-registered in `data/cofold_prod/PREDICTION_pocket_bench.md`.

Built by COPY-AND-PATCH from arm A's own YAMLs rather than regenerated, so the
construct, the MSA paths and every other field are identical by construction
and the arms differ by exactly one knob. The invariant is then ASSERTED per
file: the patched document must equal arm A's with the `constraints` key
removed. A spot check would not be enough -- 150 files.

`8A15_KPO` is the query whose `[H]`-leading SMILES broke silently in 7y
(unquoted, parsed as a YAML flow sequence, skipped while boltz printed
"Number of failed examples: 0"). Its arm A YAML may still be the broken one, so
a file that fails to load is rebuilt from `bench150.csv` and the SMILES is
compared to the CSV. Its presence in the output is asserted.

Usage:
  python scripts/pocket_bench_inputs.py
"""
from __future__ import annotations

import csv
import pathlib
import sys

import yaml

PROJECT = pathlib.Path(__file__).resolve().parent.parent
BENCH = PROJECT / "data/cofold_prod/bench150.csv"
ROOT = pathlib.Path("<WINHOME>/boltz_bench")
ARM_A = [ROOT / "armA/inputs", ROOT / "armA2/inputs"]
DEST = ROOT / "armP/inputs"
MOTIF, MOTIF_OFF = "GTSGSP", 2
MAX_DIST = 6.0


def main() -> int:
    bench = {f"{r['entry']}_{r['lig_code']}": r
             for r in csv.DictReader(open(BENCH, encoding="utf-8"))}
    print(f"bench entries: {len(bench)}")

    srcs: dict[str, pathlib.Path] = {}
    for d in ARM_A:
        for p in sorted(d.glob("*.yaml")):
            if p.stem in srcs:
                print(f"ABORT: {p.stem} in two arm A input dirs",
                      file=sys.stderr)
                return 1
            srcs[p.stem] = p
    print(f"arm A YAMLs found: {len(srcs)}")
    missing = sorted(set(bench) - set(srcs))
    if missing:
        print(f"NOTE: {len(missing)} bench entries have no arm A YAML: "
              f"{missing[:5]}")

    DEST.mkdir(parents=True, exist_ok=True)
    for stale in DEST.glob("*.yaml"):
        stale.unlink()

    rebuilt, written = [], 0
    for name, src in sorted(srcs.items()):
        if name not in bench:
            print(f"ABORT: {name} is not a bench entry", file=sys.stderr)
            return 1
        try:
            doc = yaml.safe_load(src.read_text(encoding="utf-8"))
            if doc is None:
                raise ValueError("empty document")
        except Exception as e:                                # noqa: BLE001
            # the 7y quoting break: rebuild from arm A's construct + the CSV
            print(f"  {name}: arm A YAML does not parse ({e}); rebuilding")
            tmpl = yaml.safe_load(
                next(p for n, p in sorted(srcs.items()) if n != name)
                .read_text(encoding="utf-8"))
            doc = {"version": tmpl["version"], "sequences": []}
            for s in tmpl["sequences"]:
                if "protein" in s:
                    doc["sequences"].append({"protein": dict(s["protein"])})
            doc["sequences"].append(
                {"ligand": {"id": "C", "smiles": bench[name]["smiles"]}})
            rebuilt.append(name)

        lig = next((s["ligand"] for s in doc["sequences"] if "ligand" in s),
                   None)
        bch = next((s["protein"] for s in doc["sequences"]
                    if s.get("protein", {}).get("id") == "B"), None)
        if lig is None or bch is None:
            print(f"ABORT: {name}: no ligand or no chain B", file=sys.stderr)
            return 1
        if lig["smiles"] != bench[name]["smiles"]:
            print(f"ABORT: {name}: SMILES differs from bench150.csv\n"
                  f"  yaml {lig['smiles']!r}\n  csv  "
                  f"{bench[name]['smiles']!r}", file=sys.stderr)
            return 1

        seq = bch["sequence"]
        if seq.count(MOTIF) != 1:
            print(f"ABORT: {name}: {seq.count(MOTIF)} copies of {MOTIF} in "
                  f"chain B", file=sys.stderr)
            return 1
        ser0 = seq.index(MOTIF) + MOTIF_OFF
        if seq[ser0] != "S":
            print(f"ABORT: {name}: motif offset hits {seq[ser0]!r}, not S",
                  file=sys.stderr)
            return 1

        if "constraints" in doc:
            print(f"ABORT: {name}: arm A already carries constraints",
                  file=sys.stderr)
            return 1
        doc["constraints"] = [{"pocket": {
            "binder": lig["id"],
            "contacts": [[bch["id"], ser0 + 1]],     # boltz is 1-based
            "max_distance": MAX_DIST,
        }}]

        out = DEST / f"{name}.yaml"
        out.write_text(yaml.safe_dump(doc, sort_keys=False, width=10**6),
                       encoding="utf-8")

        # ---- the invariant: identical to arm A except the constraints key ----
        back = yaml.safe_load(out.read_text(encoding="utf-8"))
        pc = back.pop("constraints")
        if pc != [{"pocket": {"binder": lig["id"],
                              "contacts": [[bch["id"], ser0 + 1]],
                              "max_distance": MAX_DIST}}]:
            print(f"ABORT: {name}: constraint did not survive: {pc}",
                  file=sys.stderr)
            return 1
        if name not in rebuilt:
            ref = yaml.safe_load(src.read_text(encoding="utf-8"))
            if back != ref:
                print(f"ABORT: {name}: differs from arm A by more than the "
                      f"constraint", file=sys.stderr)
                return 1
        written += 1

    n = len(list(DEST.glob("*.yaml")))
    print(f"\nwrote {n} YAMLs to {DEST}   (patched {written}, "
          f"rebuilt {len(rebuilt)}: {rebuilt})")
    if n != written:
        print(f"ABORT: {n} files for {written} writes", file=sys.stderr)
        return 1
    if not (DEST / "8A15_KPO.yaml").exists():
        print("ABORT: 8A15_KPO.yaml is missing -- the 7y silent skip",
              file=sys.stderr)
        return 1
    print("8A15_KPO present and round-tripped")
    print(f"\nrun:  boltz predict {DEST} --out_dir {DEST.parent / 'out'} "
          f"--diffusion_samples 5 --output_format pdb --no_kernels")
    print(f"then: COUNT prediction dirs -- expect {n}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
