"""Build arm A / arm B inputs for the held-out accuracy benchmark.

Pre-registered in `data/cofold_prod/PREDICTION_templates.md`.

  arm A (control): SMILES, no templates -- the current production pipeline
                   transplanted onto the OFFICIAL construct.
  arm B          : SMILES + top-`K_TEMPLATES` leave-one-out holo templates,
                   ranked by Morgan-fingerprint Tanimoto between the template's
                   ligand and the query's ligand.

Everything else is held identical between the arms: same construct, same cached
MSA, same seed, same sample count. One knob.

Why analogue-ranked templates: Boltz-2's template feature carries **protein**
structure only (`chain_id` / `template_id` map protein chains), so a template
supplies a holo pocket conformation, not a ligand. For a protease whose closed
pocket is shaped by what is bound, the useful template is the one bound to the
most similar compound. The template's own ligand chain is STRIPPED, so the arm
cannot be an accidental pose transplant -- it is pocket conformation only.

Leave-one-out comes from `bench150.csv`'s `loo_exclude`: the query's own entry
plus every entry sharing its ligand code. Analogues are kept on purpose; see the
pre-registration.

Usage:
  python scripts/bench_build_inputs.py --stage pilot
  python scripts/bench_build_inputs.py --stage pilot --arms A
"""
from __future__ import annotations

import argparse
import csv
import pathlib
import shutil
import sys

import gemmi
import yaml
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import rdFingerprintGenerator

RDLogger.DisableLog("rdApp.*")

PROJECT = pathlib.Path(__file__).resolve().parent.parent
BENCH = PROJECT / "data/cofold_prod/bench150.csv"
ALIGNED = PROJECT / "data/library/aligned"
RAW_DIRS = [PROJECT / "data/structures_pool", PROJECT / "data/structures"]


def raw_cif(entry: str) -> pathlib.Path:
    """The raw PDB deposition mmCIF -- the only template source that parses."""
    for d in RAW_DIRS:
        p = d / f"{entry}.cif"
        if p.exists():
            return p
    raise FileNotFoundError(f"no raw CIF for {entry}")
ROOT = pathlib.Path("<WINHOME>/boltz_bench")
MSA_DIR = ROOT / "msa"

CHAIN_A = "SMGKSVDMYIERAGDITWEKDAEVTGNSPRLDVALDESGDFSLVEE"
CHAIN_B = ("MKEVKKGETTDGVYRVMTRRLLGSTQVGVGVMQEGVFHTMWHVTKGAALRSGEGRLDPYWGDVKQ"
           "DLVSYCGPWKLDAAWDGLSEVQLLAVPPGERAKNIQTLPGIFKTKDGDIGAVALDYPAGTSGSPI"
           "LDKCGRVIGLYGNGVVIKNGSYVSAITQGKREEETPVE")
K_TEMPLATES = 4          # the AF3 baseline used 4 PDB templates per chain

_GEN = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)


def fp(smiles: str):
    m = Chem.MolFromSmiles(smiles)
    return None if m is None else _GEN.GetFingerprint(m)


def strip_ligand(src: pathlib.Path, dst: pathlib.Path) -> tuple[int, int]:
    """Write a protein-only mmCIF template from a raw PDB deposition CIF.

    Three traps, all hit in sequence on 2026-11-27, each of which boltz reports
    while **still exiting 0** (it logs a per-input traceback, skips the input,
    and finishes):

    1. ⛔ Never reference a template as `pdb:`. Boltz-2's
       `boltz/data/parse/pdb.py::parse_pdb` converts via
       `NamedTemporaryFile(suffix=".cif")` and then asks gemmi to write to that
       path; on Windows the handle is held exclusively, so every template dies
       with `PermissionError: [Errno 13] ... The data is invalid`.
    2. ⛔ Never hand it a CIF produced by gemmi from a **PDB** file. That route
       emits `_entity_poly.pdbx_seq_one_letter_code` but no `_entity_poly_seq`
       table and no `label_seq_id`, so `parse_mmcif::parse_polymer` indexes an
       empty sequence: `IndexError: list index out of range`. Calling
       `assign_label_seq_id()` does not fix it.
    3. ⛔ The template must contain **no non-polymer residues**. Boltz resolves
       every component against its CCD cache, and these depositions carry
       5-character ligand codes minted after that cache
       (`ValueError: CCD component A1BGU not found!`).

    So: start from the raw deposition mmCIF, which has proper entity tables,
    and let gemmi remove the non-polymer residues. The result keeps all 214
    `_entity_poly_seq` rows -- the official 46 + 168 construct -- with chains
    A (NS2B) and B (NS3) and nothing else.
    """
    st = gemmi.read_structure(str(src))
    st.setup_entities()
    before = sum(1 for ch in st[0] for r in ch for _ in r)
    st.remove_ligands_and_waters()
    st.remove_empty_chains()
    st.remove_alternative_conformations()
    st.remove_hydrogens()
    st.setup_entities()
    kept = sum(1 for ch in st[0] for r in ch for _ in r)
    leftover = [r.name for ch in st[0] for r in ch
                if not ((t := gemmi.find_tabulated_residue(r.name))
                        and t.is_amino_acid())]
    if leftover:
        raise AssertionError(f"{src.name}: non-polymer residues survive: "
                             f"{sorted(set(leftover))}")
    st.make_mmcif_document().write_file(str(dst))
    return kept, before - kept


def template_chains(p: pathlib.Path) -> tuple[str, str] | None:
    """(NS2B chain name, NS3 chain name) in this template.

    Several depositions carry two copies of the complex in the asymmetric unit
    (7IAW has chains A-D), so the pair is named explicitly in `template_id`
    rather than cut out of the file -- no structural surgery, no entity tables
    to break. Chains are identified by modelled length: NS2B is the ~39-residue
    cofactor, NS3 the ~156-residue protease domain.
    """
    st = gemmi.read_structure(str(p))
    st.setup_entities()
    ns2b = ns3 = None
    for ch in st[0]:
        n = len(ch)
        if ns2b is None and 30 <= n <= 60:
            ns2b = ch.name
        elif ns3 is None and 140 <= n <= 185:
            ns3 = ch.name
    return None if (ns2b is None or ns3 is None) else (ns2b, ns3)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", default="pilot", choices=["pilot", "stage2", "all"])
    ap.add_argument("--arms", default="AB")
    # the subset held out from OpenBind-0 too, for an engine comparison that
    # is not reading one engine's training set back to it
    ap.add_argument("--heldout", action="store_true",
                    help="only entries deposited after 2025-06-30")
    # ⛔ this script rmtree's arm<X>/inputs before rebuilding it. On 2026-11-28
    # a `--heldout --arms A` call therefore replaced arm A's 40 pilot YAMLs
    # with 15 held-out ones. Pass --suffix to write arm<X><suffix>/inputs and
    # leave the existing arm directory untouched.
    ap.add_argument("--suffix", default="",
                    help="write to arm<X><suffix>/ instead of arm<X>/")
    args = ap.parse_args()

    msa_a, msa_b = MSA_DIR / "ns2b.csv", MSA_DIR / "ns3.csv"
    for p in (msa_a, msa_b):
        if not p.exists():
            print(f"ABORT: cached MSA missing: {p}\n"
                  f"  run the msa_seed fetch first and copy the two CSVs here",
                  file=sys.stderr)
            return 1

    rows = list(csv.DictReader(open(BENCH, encoding="utf-8")))
    eligible = rows                      # the whole 150 is the template pool
    if args.heldout:
        queries = [r for r in rows if r["deposit_date"] > "2025-06-30"]
        print(f"held-out subset: {len(queries)} entries after 2025-06-30")
    else:
        queries = [r for r in rows
                   if args.stage == "all" or r["stage"] == args.stage]
    print(f"queries: {len(queries)} ({args.stage})   template pool: {len(eligible)}")

    fps = {}
    for r in eligible:
        f = fp(r["smiles"])
        if f is None:
            print(f"  WARNING unparseable template SMILES: {r['entry']} "
                  f"{r['lig_code']}")
            continue
        fps[(r["entry"], r["lig_code"])] = f

    manifest = []
    for arm in args.arms:
        inp = ROOT / f"arm{arm}{args.suffix}" / "inputs"
        tpl = ROOT / f"arm{arm}{args.suffix}" / "templates"
        if inp.exists():
            shutil.rmtree(inp)
        inp.mkdir(parents=True)
        tpl.mkdir(parents=True, exist_ok=True)

        for r in queries:
            name = f"{r['entry']}_{r['lig_code']}"
            lines = [
                "version: 1",
                "sequences:",
                "- protein:",
                "    id: A",
                f"    sequence: {CHAIN_A}",
                f"    msa: {msa_a.as_posix()}",
                "- protein:",
                "    id: B",
                f"    sequence: {CHAIN_B}",
                f"    msa: {msa_b.as_posix()}",
                "- ligand:",
                "    id: C",
                # ⛔ 2026-11-29: this was emitted UNQUOTED, so a SMILES
                # starting with '[' (e.g. 8A15_KPO's "[H]/N=C(/N)\\N...")
                # parsed as a YAML flow sequence and boltz skipped the query
                # in BOTH arms with a ParserError -- while still exiting 0 and
                # printing "Number of failed examples: 0". Single-quote it.
                "    smiles: '{}'".format(r['smiles'].replace("'", "''")),
            ]
            picks = []
            if arm == "B":
                excl = set(r["loo_exclude"].split())
                q = fps.get((r["entry"], r["lig_code"]))
                if q is None:
                    print(f"ABORT: query SMILES unparseable: {name}",
                          file=sys.stderr)
                    return 1
                cands = []
                for t in eligible:
                    if t["entry"] in excl:
                        continue
                    f = fps.get((t["entry"], t["lig_code"]))
                    if f is None:
                        continue
                    cands.append((DataStructs.TanimotoSimilarity(q, f), t))
                cands.sort(key=lambda c: (-c[0], c[1]["entry"]))
                seen_entries = set()
                for sim, t in cands:
                    if t["entry"] in seen_entries:
                        continue
                    seen_entries.add(t["entry"])
                    picks.append((sim, t))
                    if len(picks) == K_TEMPLATES:
                        break
                if len(picks) < K_TEMPLATES:
                    print(f"ABORT: only {len(picks)} templates for {name}",
                          file=sys.stderr)
                    return 1
                lines.append("templates:")
                for sim, t in picks:
                    src = raw_cif(t["entry"])
                    dst = tpl / f"{t['entry']}.cif"
                    if not dst.exists():
                        kept, dropped = strip_ligand(src, dst)
                        if kept < 1000 or dropped < 1:
                            print(f"ABORT: {t['entry']} strip looks wrong "
                                  f"(kept {kept}, dropped {dropped})",
                                  file=sys.stderr)
                            return 1
                    pair = template_chains(dst)
                    if pair is None:
                        print(f"ABORT: {t['entry']} has no NS2B/NS3 chain pair",
                              file=sys.stderr)
                        return 1
                    lines += [
                        f"- cif: {dst.as_posix()}",
                        "  chain_id: [A, B]",
                        f"  template_id: [{pair[0]}, {pair[1]}]",
                    ]
            yp = inp / f"{name}.yaml"
            yp.write_bytes(("\n".join(lines) + "\n").encode("utf-8"))
            # ⛔ read back and verify, the way make_production.py does. These
            # YAMLs are built by string concatenation, so a quoting slip is
            # invisible until boltz skips the query mid-run and still exits 0.
            back = yaml.safe_load(yp.read_text(encoding="utf-8"))
            got = back["sequences"][2]["ligand"]["smiles"]
            if got != r["smiles"]:
                print(f"ABORT: {name} SMILES did not survive YAML round-trip\n"
                      f"  wrote {r['smiles']!r}\n  read  {got!r}",
                      file=sys.stderr)
                return 1
            if arm == "B":
                manifest.append({
                    "query": name,
                    "excluded": r["loo_exclude"],
                    "templates": " ".join(t["entry"] for _, t in picks),
                    "tanimoto": " ".join(f"{s:.3f}" for s, _ in picks),
                    "best_tanimoto": f"{picks[0][0]:.3f}",
                })
        n = len(list(inp.glob("*.yaml")))
        print(f"  arm {arm}: {n} YAMLs in {inp}")
        if n != len(queries):
            print(f"ABORT: wrote {n}, expected {len(queries)}", file=sys.stderr)
            return 1

    if manifest:
        path = PROJECT / f"data/cofold_prod/bench_templates_{args.stage}.csv"
        with open(path, "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(manifest[0].keys()))
            w.writeheader(); w.writerows(manifest)
        sims = sorted(float(m["best_tanimoto"]) for m in manifest)
        print()
        print(f"arm B template similarity (best of {K_TEMPLATES} per query): "
              f"min {sims[0]:.3f}  median {sims[len(sims)//2]:.3f}  "
              f"max {sims[-1]:.3f}")
        leak = [m for m in manifest
                if set(m["templates"].split()) & set(m["excluded"].split())]
        print(f"leave-one-out violations: {len(leak)}")
        if leak:
            print("ABORT: a query was offered its own structure", file=sys.stderr)
            return 1
        print(f"manifest: {path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
