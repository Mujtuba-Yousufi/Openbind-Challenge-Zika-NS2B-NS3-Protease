"""Convert a crystal mmCIF into an OpenBind-submission-format PDB.

Submission format (challenge README + validation script):
  - protein chains present
  - exactly one ligand residue, named `LIG`
  - one complex per file

Two cleanup decisions, both load-bearing:

1. **One complex only.** Many public ZIKV NS2B-NS3 crystals hold two copies in
   the asymmetric unit (e.g. 7IB3, 7IAW: chains A,B + C,D). Handing all four
   chains to the official scorer makes SCRMSDScorer and LDDTPLIScorer choose
   chain mappings of *different sizes* -- e.g. {'D':'D'} vs {'C':'C','D':'D'} --
   and the challenge's own `score_single_structure` raises
   `ValueError("Chain mapping mismatch")` on that, returning NaN for every
   metric. NaN is scored as a hard failure (BiSyRMSD -> 20 A penalty,
   LDDT-PLI -> 0), so an extra protein copy costs the compound outright,
   independently of pose quality. We therefore emit exactly one NS2B+NS3 pair:
   the NS3 chain nearest the chosen ligand, plus the NS2B chain most in contact
   with that NS3.

2. **No waters or buffer heteroatoms.** PoseBusters checks
   `minimum_distance_to_waters` and `volume_overlap_with_waters`, so shipping
   crystallographic waters can only cost us.

Chain layout follows the challenge construct: A = NS2B cofactor (46 aa),
B = NS3 protease domain (168 aa), C = LIG.

Usage:
  python make_submission_pdb.py --cif in.cif --out out.pdb [--lig A1JHN]
                                [--copy auto|0|1|...] [--all-chains]
"""
from __future__ import annotations

import argparse
import sys

import gemmi
import numpy as np

SOLVENT = {
    "HOH", "DOD", "WAT", "DMS", "GOL", "EDO", "SO4", "PO4", "CL", "NA", "MG",
    "ZN", "K", "CA", "ACT", "PEG", "TRS", "IOD", "BR", "MPD", "FMT", "NO3",
    "ACY", "1PE", "PGE", "CIT", "EPE", "IMD", "BME", "SCN", "MES", "NH4",
    "FLC", "OXL", "TAR", "MLI", "CAC", "BCT", "AZI", "F", "LI", "CD", "NI",
    "CO", "CU", "MN", "FE", "HG", "PB", "CS", "RB", "SR", "BA", "P6G", "2PE",
    "PG4", "PGO", "DIO", "SIN", "BU3", "12P", "XPE", "7PE", "MYR", "PGR",
}

# NS2B cofactor is ~46 aa, NS3 protease domain ~168 aa in this construct.
NS2B_MAX_LEN = 90


def heavy(res) -> list[list[float]]:
    return [[a.pos.x, a.pos.y, a.pos.z] for a in res
            if a.element != gemmi.Element("H")]


def pick_ligand_name(model, want: str | None) -> str:
    sizes: dict[str, int] = {}
    for chain in model:
        for res in chain:
            if res.het_flag != "H" or res.name in SOLVENT:
                continue
            n = len(heavy(res))
            if n >= 6:
                sizes[res.name] = max(sizes.get(res.name, 0), n)
    if want:
        if want not in sizes:
            raise SystemExit(
                f"ligand {want!r} not found; candidates: "
                + ", ".join(f"{k}({v})" for k, v in sizes.items())
            )
        return want
    if not sizes:
        raise SystemExit("no drug-like ligand found")
    return max(sizes, key=lambda k: sizes[k])


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--cif", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--lig", default=None)
    ap.add_argument("--copy", default="auto",
                    help="'auto' (most buried copy) or a 0-based index")
    ap.add_argument("--all-chains", action="store_true",
                    help="keep every protein chain (will likely NaN the scorer)")
    ap.add_argument("--protein-chains", choices=["auto", "ns3"], default="auto",
                    help="'auto' = NS2B+NS3 (construct); 'ns3' = NS3 only, which "
                         "avoids the scorer's chain-mapping-mismatch NaN for "
                         "ligands that do not contact NS2B")
    args = ap.parse_args()

    st = gemmi.read_structure(args.cif)
    st.setup_entities()
    st.remove_alternative_conformations()
    st.remove_waters()
    while len(st) > 1:
        del st[1]
    model = st[0]

    lig_name = pick_ligand_name(model, args.lig)

    # Protein chains and ligand copies
    prot: list[tuple[str, list, int]] = []   # (chain name, residues, n_res)
    ligs: list[tuple[str, object]] = []      # (chain name, residue)
    for chain in model:
        residues = [r for r in chain
                    if r.het_flag != "H" and r.name not in SOLVENT]
        for res in chain:
            if res.name == lig_name:
                ligs.append((chain.name, res))
        if residues:
            prot.append((chain.name, residues, len(residues)))

    if not ligs:
        raise SystemExit(f"ligand {lig_name} not present after cleanup")

    # Per-chain heavy-atom clouds
    clouds = {name: np.array([c for r in residues for c in heavy(r)])
              for name, residues, _ in prot}

    def contacts(coords: np.ndarray, cloud: np.ndarray, cutoff: float) -> int:
        if not len(coords) or not len(cloud):
            return 0
        d = np.linalg.norm(cloud[:, None, :] - coords[None, :, :], axis=2)
        return int((d.min(axis=1) <= cutoff).sum())

    # Choose the ligand copy
    lig_coords = [np.array(heavy(r)) for _, r in ligs]
    if args.copy == "auto":
        burial = [sum(contacts(lc, clouds[n], 4.5) for n in clouds)
                  for lc in lig_coords]
        idx = int(np.argmax(burial))
    else:
        idx = int(args.copy)
        if not 0 <= idx < len(ligs):
            raise SystemExit(f"--copy {idx} out of range (0..{len(ligs)-1})")
    lig_chain_name, lig_res = ligs[idx]
    lc = lig_coords[idx]

    # Pick the single complex around that ligand copy
    if args.all_chains:
        keep = [(n, r) for n, r, _ in prot]
        note = "all chains"
    else:
        long_ch = [(n, r) for n, r, L in prot if L > NS2B_MAX_LEN]
        short_ch = [(n, r) for n, r, L in prot if L <= NS2B_MAX_LEN]
        if not long_ch:
            raise SystemExit("no chain long enough to be the NS3 protease domain")
        ns3 = max(long_ch, key=lambda nr: contacts(lc, clouds[nr[0]], 8.0))
        if args.protein_chains == "ns3":
            keep = [ns3]
            note = f"NS3={ns3[0]} only (NS2B dropped)"
        elif short_ch:
            ns3_cloud = clouds[ns3[0]]
            ns2b = max(short_ch,
                       key=lambda nr: contacts(ns3_cloud, clouds[nr[0]], 5.0))
            keep = [ns2b, ns3]
            note = f"NS2B={ns2b[0]} NS3={ns3[0]}"
        else:
            keep = [ns3]
            note = f"NS3={ns3[0]} (no NS2B chain found)"

    # Build output: A = NS2B, B = NS3, C = LIG
    out = gemmi.Structure()
    out.name = st.name
    out.spacegroup_hm = st.spacegroup_hm
    out.cell = st.cell
    om = gemmi.Model("1")
    labels = "ABCDEFGHIJKLMNOPQRSTUVWXYZ"
    for i, (_, residues) in enumerate(keep):
        ch = gemmi.Chain(labels[i])
        for res in residues:
            ch.add_residue(res)
        om.add_chain(ch)

    lig = gemmi.Residue()
    lig.name = "LIG"
    lig.seqid = gemmi.SeqId(1, " ")
    lig.het_flag = "H"
    for atom in lig_res:
        lig.add_atom(atom)
    lch = gemmi.Chain(labels[len(keep)])
    lch.add_residue(lig)
    om.add_chain(lch)

    out.add_model(om)
    out.setup_entities()
    out.write_pdb(args.out)

    print(
        f"{args.out}: ligand {lig_name} -> LIG ({len(lc)} heavy atoms, "
        f"copy {idx} of {len(ligs)} from chain {lig_chain_name}); "
        f"kept {len(keep)} protein chain(s) [{note}] -> "
        f"{[labels[i] for i in range(len(keep))]}"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
