"""⛔⛔ SUPERSEDED 2026-12-04 — DO NOT USE. Its 193 outputs in
`data/library/templates_cif/` are INERT as OpenFold3 templates: they are parsed,
rejected, and the run then completes with EXIT=0, the right pose count, and
poses bit-identical to templates-off (PLAN.md Finding 156).

Three defects, all from gemmi's writer, any one of them fatal:
  1. `_entity.id` / `_entity_poly.entity_id` are `A`,`B` -- of3 does
     `as_array(dtype=int)` on them and raises.
  2. `_pdbx_poly_seq_scheme` is absent entirely -- of3 reads that category
     directly to build the asym_id -> sequence map.
  3. `_struct_asym.id` are `Axp`,`Bxp`, so a `template_cif_chain_ids: ["A"]`
     can never match.
Use the RAW RCSB deposition instead (`files.rcsb.org/download/<ID>.cif`), which
has all three right and parses first try. The alignment this script was written
to preserve is also not needed: the raw deposition, in its own unaligned frame,
produced the better receptor of the two arms (Finding 157). (That shows the raw
frame works; it is not a measured claim of frame-invariance.)

Kept only as the record of the defect.

Convert the 193 aligned ZIKV holo structures to mmCIF templates for
OpenFold3's CIF-direct template mode.

Template features are POLYMER-only (template_restype / aatype / pseudo-beta),
so the ligand and waters are stripped: they cannot contribute a template
feature, and leaving a HETATM chain in risks the parser treating it as a
polymer chain. This also mirrors the Boltz lesson that a template wants a clean
deposition with the ligand removed ([[boltz2-template-windows-traps]]).

mmCIF, not PDB: `Chain.template_cif_paths` is typed `list[Path]` and the
preprocessor reads them as CIF.

Usage:
  python scripts/tmpl_make_cifs.py            # all 193
  python scripts/tmpl_make_cifs.py 7I9J       # one, for the smoke test
"""
from __future__ import annotations

import pathlib
import sys

import gemmi

PROJ = pathlib.Path(__file__).resolve().parent.parent
SRC = PROJ / "data/library/aligned"
OUT = PROJ / "data/library/templates_cif"

AA3 = {"ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
       "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL"}


def convert(pdb: pathlib.Path, out: pathlib.Path) -> dict:
    """Rebuild the structure from scratch with ONLY standard-AA polymer chains.

    Editing in place left two defects that would have broken template
    alignment silently: a stale non-polymer `LIG` entity, and
    `_entity_poly.pdbx_seq_one_letter_code = ?` with no `_entity_poly_seq`
    loop at all -- i.e. a template carrying no SEQUENCE for the parser to
    align to the query. Building fresh and setting `full_sequence` per entity
    fixes both.
    """
    src = gemmi.read_structure(str(pdb))
    src.remove_alternative_conformations()
    src.remove_hydrogens()

    st = gemmi.Structure()
    st.name = src.name
    st.cell = src.cell
    st.spacegroup_hm = src.spacegroup_hm
    model = gemmi.Model("1")

    for ch in src[0]:
        keep = [r for r in ch if r.name in AA3]
        if len(keep) < 5:
            continue
        nch = gemmi.Chain(ch.name)
        for r in keep:
            nch.add_residue(r)
        model.add_chain(nch)
    if not len(model):
        raise ValueError("no polymer chain survived")
    st.add_model(model)

    st.setup_entities()
    # setup_entities leaves full_sequence empty, which writes '?' for the
    # one-letter code and omits _entity_poly_seq entirely.
    for ent in st.entities:
        if ent.entity_type != gemmi.EntityType.Polymer:
            continue
        seq = []
        for sub in ent.subchains:
            for ch in st[0]:
                for r in ch:
                    if r.subchain == sub:
                        seq.append(r.name)
        if seq:
            ent.full_sequence = seq
    st.assign_label_seq_id()

    chains = {ch.name: len(ch) for ch in st[0]}
    doc = st.make_mmcif_document()
    doc.write_file(str(out))
    return chains


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    only = sys.argv[1] if len(sys.argv) > 1 else None
    srcs = sorted(SRC.glob("*.pdb"))
    if only:
        srcs = [p for p in srcs if p.stem == only]
        if not srcs:
            print("no such structure: %s" % only, file=sys.stderr)
            return 1

    ok = bad = 0
    for p in srcs:
        dst = OUT / (p.stem + ".cif")
        try:
            chains = convert(p, dst)
        except Exception as e:                                 # noqa: BLE001
            print("  FAIL %-8s %s: %s" % (p.stem, type(e).__name__, e))
            bad += 1
            continue
        ok += 1
        if only or ok <= 3:
            print("  %-8s -> %s   chains %s"
                  % (p.stem, dst.name,
                     ", ".join("%s:%d" % kv for kv in sorted(chains.items()))))
    print("\nconverted %d, failed %d  ->  %s" % (ok, bad, OUT))
    return 0 if ok else 1


raise SystemExit(main())
