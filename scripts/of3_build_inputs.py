"""Build OpenFold3 / OpenBind-0 inference inputs for the accuracy benchmark.

This is arm C of the benchmark pre-registered in
`data/cofold_prod/PREDICTION_templates.md`, and it is deliberately arm A with
ONE knob changed: the engine.

Held identical to arm A (Boltz-2 2.2.1, 22.5 % / 30.0 % oracle):
  * the same official 46 + 168 construct,
  * the same 40 stratified queries from `bench150.csv`,
  * **the same MSA** -- the cached Boltz MSA is converted to a3m rather than
    re-queried, so a difference between arms cannot be an MSA difference,
  * 5 diffusion samples, one seed,
  * no templates (they were a null, Finding 57),
  * the ligand named `LIG` so the scorer's `rname=LIG` selection works
    unchanged.

Boltz's MSA CSV already stores a3m content: the `sequence` column carries
lowercase insertion columns and varying row lengths (482 of 1034 NS3 rows), so
the conversion is a verbatim re-wrap with FASTA headers, not a re-alignment.
Row `key=0` is the ungapped query and is written first, which OpenFold3
requires.

Usage:
  python scripts/of3_build_inputs.py
  python scripts/of3_build_inputs.py --one 7H1I_VWJ   # smoke-test input
"""
from __future__ import annotations

import argparse
import csv
import json
import pathlib
import sys

PROJECT = pathlib.Path(__file__).resolve().parent.parent
BENCH = PROJECT / "data/cofold_prod/bench150.csv"
BLINDED = PROJECT / "data/test_blinded.csv"
BOLTZ_MSA = pathlib.Path("<WINHOME>/boltz_bench/msa")
# everything OpenFold3 touches lives on the WSL filesystem: /mnt/c has 46 GB
# free, the WSL root has 913 GB, and the weights plus torch are ~5 GB.
WSL_ROOT = "<WSLHOME>/of3_work"
OUT = pathlib.Path("<WINHOME>/boltz_bench/armC")
OB_CUTOFF = "2025-06-30"   # OpenBind-0 / of3-ob structural training cutoff

CHAIN_A = "SMGKSVDMYIERAGDITWEKDAEVTGNSPRLDVALDESGDFSLVEE"
CHAIN_B = ("MKEVKKGETTDGVYRVMTRRLLGSTQVGVGVMQEGVFHTMWHVTKGAALRSGEGRLDPYWGDVKQ"
           "DLVSYCGPWKLDAAWDGLSEVQLLAVPPGERAKNIQTLPGIFKTKDGDIGAVALDYPAGTSGSPI"
           "LDKCGRVIGLYGNGVVIKNGSYVSAITQGKREEETPVE")


def _load_msa(src: pathlib.Path, query: str) -> list[dict]:
    """Read a Boltz MSA CSV, asserting row 0 is the ungapped query."""
    rows = list(csv.DictReader(open(src, encoding="utf-8")))
    if not rows:
        raise SystemExit(f"ABORT: empty MSA {src}")
    q = rows[0]
    if q["key"] != "0":
        raise SystemExit(f"ABORT: {src} first row is key={q['key']!r}, not 0")
    if q["sequence"] != query:
        raise SystemExit(f"ABORT: {src} row 0 is not the query sequence\n"
                         f"  msa: {q['sequence'][:60]}...\n"
                         f"  qry: {query[:60]}...")
    return rows


def _write_a3m(dst: pathlib.Path, rows: list[dict]) -> int:
    """Write rows as a3m. Headers are made unique: OpenFold3 reads .a3m with
    `parse_fasta`, which appends positionally and never keys on the header, so
    duplicates are harmless -- but `>seq-1` repeated 909 times is impossible to
    reason about, and `parse_stockholm` (a different path) WOULD collapse them.
    """
    lines = [">query", rows[0]["sequence"]]
    for i, r in enumerate(rows[1:], start=1):
        lines += [f">seq{i:05d}_k{r['key']}", r["sequence"]]
    dst.write_bytes(("\n".join(lines) + "\n").encode("ascii"))
    return len(rows)


def write_main_and_paired(src: pathlib.Path, chain_dir: pathlib.Path,
                          query: str) -> tuple[int, int]:
    """Split one Boltz MSA CSV into an OpenFold3 main + paired a3m pair.

    ⛔ The `key` column is a PAIRING INDEX, not a row id: keys 0..124 are the
    125 cross-chain paired rows and `key = -1` marks unpaired rows. The
    previous version wrote every row into one `colabfold_main.a3m` with
    `use_paired_msas: False`, discarding the pairing for an obligate
    heterodimer. Row i of chain A's paired file must correspond to row i of
    chain B's, so both are sorted by integer key and both must end at the same
    depth -- OpenFold3's own helper: "every chain gets the same depth, as
    required."
    """
    rows = _load_msa(src, query)
    paired = sorted((r for r in rows if r["key"] != "-1"),
                    key=lambda r: int(r["key"]))
    keys = [int(r["key"]) for r in paired]
    if keys != list(range(len(keys))):
        raise SystemExit(f"ABORT: {src} paired keys are not 0..n-1: "
                         f"{keys[:8]}...{keys[-4:]}")
    n_main = _write_a3m(chain_dir / "colabfold_main.a3m", rows)
    n_paired = _write_a3m(chain_dir / "colabfold_paired.a3m", paired)
    return n_main, n_paired


def _query(smiles: str, paired: bool) -> dict:
    """One OpenFold3 query: the official 46 + 168 construct plus one ligand."""
    def prot(cid: str, seq: str) -> dict:
        rec = {"molecule_type": "protein", "chain_ids": cid, "sequence": seq,
               "main_msa_file_paths": f"{WSL_ROOT}/msa/{cid}/colabfold_main.a3m"}
        if paired:
            rec["paired_msa_file_paths"] = (
                f"{WSL_ROOT}/msa/{cid}/colabfold_paired.a3m")
        return rec

    return {
        "chains": [
            prot("A", CHAIN_A),
            prot("B", CHAIN_B),
            # `LIG` so scripts/ost_score_permissive.py's `rname=LIG`
            # selection needs no change between arms
            {"molecule_type": "ligand", "chain_ids": "C",
             "smiles": smiles, "ligand_name": "LIG"},
        ],
        "use_msas": True,
        "use_main_msas": True,
        "use_paired_msas": paired,
    }


def _write_json(path: pathlib.Path, queries: dict) -> None:
    path.write_bytes(
        (json.dumps({"queries": queries}, indent=2) + "\n").encode("utf-8"))
    print(f"wrote {path}: {len(queries)} queries")


def _write_runner() -> pathlib.Path:
    # PDB output, and the documented low-memory preset: this is an 8 GB card
    # and the docs were written for 32 GB / A100-40GB.
    runner = OUT / "runner.yml"
    runner.write_bytes(b"""\
model_update:
  presets:
  - predict
  - low_mem
output_writer_settings:
  structure_format: pdb
""")
    print(f"wrote {runner}")
    return runner


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--one", default=None, help="build a 1-query smoke input")
    ap.add_argument("--stage", default="pilot")
    # ⛔ bench150 was selected against Boltz-2's 2023-06-01 cutoff, so 135 of
    # its 150 entries sit INSIDE OpenBind-0's 2025-06-30 training window and
    # cannot measure its generalisation. --heldout selects the only subset
    # that is held out from both engines.
    ap.add_argument("--heldout", action="store_true",
                    help="only entries deposited after OpenBind-0's cutoff")
    # the one knob under test: the cached Boltz MSA carries 125 cross-chain
    # paired rows that the previous version threw away
    ap.add_argument("--no-paired", dest="paired", action="store_false",
                    default=True,
                    help="reproduce the old unpaired-MSA behaviour")
    # ⛔ the 400 challenge compounds have NO references, so nothing local can
    # score them. The live leaderboard is the only instrument that can.
    ap.add_argument("--blinded", action="store_true",
                    help="build the 400 challenge compounds, not bench150")
    # OpenFold3 holds one query at a time, but Boltz-2 died at 150 inputs in
    # one call (§8c); chunking also keeps partial progress if a run dies.
    ap.add_argument("--chunk-size", type=int, default=100,
                    help="queries per json under --blinded (0 = single file)")
    args = ap.parse_args()

    OUT.mkdir(parents=True, exist_ok=True)
    msa_dir = OUT / "msa"
    # ⛔ OpenFold3 selects an alignment by its FILE STEM, which must be one of
    # the names in `aln_order`; a stem it does not recognise raises
    # MsaValidationError and the run exits 0 having written no structure at
    # all. `ns2b.a3m` / `ns3.a3m` failed exactly that way. These came from the
    # ColabFold MSA server via Boltz, so `colabfold_main` is the honest slot,
    # and the two chains are separated by directory rather than by file name.
    for sub in ("A", "B"):
        (msa_dir / sub).mkdir(parents=True, exist_ok=True)
    n_a, p_a = write_main_and_paired(BOLTZ_MSA / "ns2b.csv", msa_dir / "A",
                                     CHAIN_A)
    n_b, p_b = write_main_and_paired(BOLTZ_MSA / "ns3.csv", msa_dir / "B",
                                     CHAIN_B)
    print(f"a3m written: ns2b main {n_a} / paired {p_a}, "
          f"ns3 main {n_b} / paired {p_b} "
          f"(row 0 == query verified for both chains)")
    if p_a != p_b:
        raise SystemExit(f"ABORT: paired depths differ ({p_a} vs {p_b}); "
                         f"OpenFold3 requires equal depth across chains")
    print(f"paired MSA: {'ON' if args.paired else 'OFF (old behaviour)'}")

    if args.blinded:
        brows = list(csv.DictReader(open(BLINDED, encoding="utf-8")))
        if len(brows) != 400:
            raise SystemExit(f"ABORT: {BLINDED} has {len(brows)} rows, not 400")
        allq = {r["Molecule_Name"]: _query(r["SMILES"], args.paired)
                for r in brows}
        if len(allq) != 400:
            raise SystemExit(f"ABORT: {len(allq)} unique names, not 400")
        names = sorted(allq)
        size = args.chunk_size or len(names)
        suffix = "" if args.paired else "_nopair"
        written, parts = 0, []
        for ci in range(0, len(names), size):
            part = {n: allq[n] for n in names[ci:ci + size]}
            tag = (f"blinded{ci // size:02d}" if args.chunk_size
                   else "blinded") + suffix
            _write_json(OUT / f"queries_{tag}.json", part)
            written += len(part)
            parts.append(tag)
        if written != 400:
            raise SystemExit(f"ABORT: wrote {written} queries, not 400")
        _write_runner()
        print(f"\nWSL: for t in {' '.join(parts)}; do "
              f"{WSL_ROOT}/run_of3.sh $t of3_$t; done")
        return 0

    allrows = list(csv.DictReader(open(BENCH, encoding="utf-8")))
    if args.heldout:
        rows = [r for r in allrows if r["deposit_date"] > OB_CUTOFF]
        print(f"held-out subset: {len(rows)} entries deposited after "
              f"{OB_CUTOFF} (of {len(allrows)})")
    else:
        rows = [r for r in allrows if r["stage"] == args.stage]
    if args.one:
        rows = [r for r in rows
                if f"{r['entry']}_{r['lig_code']}" == args.one]
        if not rows:
            print(f"ABORT: {args.one} is not in stage {args.stage}",
                  file=sys.stderr)
            return 1

    queries = {f"{r['entry']}_{r['lig_code']}": _query(r["smiles"], args.paired)
               for r in rows}

    tag = "smoke" if args.one else ("heldout" if args.heldout else args.stage)
    if not args.paired:
        tag += "_nopair"
    _write_json(OUT / f"queries_{tag}.json", queries)
    _write_runner()
    print(f"\nWSL paths: {WSL_ROOT}/queries_{tag}.json  {WSL_ROOT}/runner.yml")
    return 0


if __name__ == "__main__":
    sys.exit(main())
