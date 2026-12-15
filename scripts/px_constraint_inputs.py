"""Build Protenix v0.5.0-constraint inputs for the bench150 conditioning probe.

Pre-registered in data/cofold_prod/PREREG_px_constraint_probe.md.

Three arms, identical in everything except the `constraint` block:

  B0  no constraint                         (the null for the constraint model)
  B1  pocket: catalytic Ser only            (site conditioning, trained form)
  B2  pocket: Ser + ANALOGUE contact residues (orientation conditioning)

Why this is non-circular on bench150: every bench entry was deposited
2023-06 .. 2026-04, AFTER protenix_base_constraint_v0.5.0's 2021-09-30 training
cutoff, so the references are genuinely held out for THIS model (unlike
v1.0.0, where 135 of 150 sit inside the training window).

B2 contacts come from analogue crystals that are NOT the query: the query's own
entry is excluded, and so is any library entry with the same stereo-stripped
canonical SMILES. They are RESIDUE sets, never ligand coordinates, so the model
keeps all the geometry.

Constraint schema read off protenix/data/constraint/constraint_featurizer.py:
  {"pocket": {"binder_chain": {"entity": 3, "copy": 1},
              "contact_residues": [{"entity": 2, "copy": 1, "position": N}],
              "max_distance": D}}
Trained pocket range for ligand-protein is max_distance in [3, 10] A.

Usage:
  python scripts/px_constraint_inputs.py            # all three arms
  python scripts/px_constraint_inputs.py --limit 6  # smoke
"""
from __future__ import annotations

import argparse
import csv
import json
import pathlib
import sys

import gemmi
import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, DataStructs

RDLogger.DisableLog("rdApp.*")
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from of3_build_inputs import BENCH, CHAIN_A, CHAIN_B  # noqa: E402
from px_build_inputs import _job  # noqa: E402
from mcs_pairing import mcs_pattern  # noqa: E402

PROJECT = pathlib.Path(__file__).resolve().parent.parent
LIB = PROJECT / "data/library"
OUT = PROJECT / "data/px_constraint"
MOTIF, MOTIF_OFF = "GTSGSP", 2

POCKET_MAX_D = 6.0          # inside the trained [3, 10] A ligand-pocket range
CONTACT_CUT = 4.0           # A, analogue MCS atom -> residue atom
N_ANALOGUES = 3
MIN_MCS = 8
MIN_MCS_FRAC = 0.5          # of the QUERY's heavy atoms
MAX_RESIDUES = 8            # analogue residues, on top of the Ser
TOPK_TANIMOTO = 12

AA3 = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
       "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
       "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
       "TYR": "Y", "VAL": "V"}


def ser_position() -> int:
    """1-based position of the catalytic Ser in CHAIN_B, by motif."""
    if CHAIN_B.count(MOTIF) != 1:
        raise SystemExit(f"ABORT: motif {MOTIF} occurs {CHAIN_B.count(MOTIF)}x")
    p = CHAIN_B.index(MOTIF) + MOTIF_OFF
    if CHAIN_B[p] != "S":
        raise SystemExit("ABORT: motif offset does not land on a Ser")
    return p + 1


def canon(smi: str) -> str | None:
    m = Chem.MolFromSmiles(smi)
    if m is None:
        return None
    Chem.RemoveStereochemistry(m)
    return Chem.MolToSmiles(m)


def map_chain(res: list, ref: str):
    """res = [(resseq, 1-letter)] -> {resseq: 1-based construct position}.

    Best ungapped offset; REFUSES (returns None) under 90 % identity, so a
    wrong construct cannot be mapped silently.
    """
    if len(res) < 15:
        return None
    best = None
    for off in range(-120, 121):
        n = sum(1 for rs, aa in res
                if 0 <= rs + off - 1 < len(ref) and ref[rs + off - 1] == aa)
        if best is None or n > best[0]:
            best = (n, off)
    n, off = best
    if n / len(res) < 0.9:
        return None
    return {rs: rs + off for rs, aa in res
            if 0 <= rs + off - 1 < len(ref) and ref[rs + off - 1] == aa}


def load_library():
    rows = {}
    for r in csv.DictReader(open(LIB / "library.csv", encoding="utf-8")):
        rows[r["entry"]] = r
    sup = Chem.SDMolSupplier(str(LIB / "ligands/template_ligands.sdf"),
                             removeHs=True, sanitize=True)
    mols = {}
    for m in sup:
        if m is not None:
            mols[m.GetProp("entry")] = m
    return rows, mols


def analogue_residues(entry: str, tmol: Chem.Mol, patt: Chem.Mol):
    """{(entity, construct_pos): min_dist} of residues within CONTACT_CUT of
    the analogue's MCS atoms, in construct numbering. Raises if the entry's
    protein cannot be mapped (never returns an empty set for a failure)."""
    st = gemmi.read_structure(str(LIB / "aligned" / f"{entry}.pdb"))
    model = st[0]
    match = tmol.GetSubstructMatch(patt)
    if not match:
        raise RuntimeError(f"{entry}: MCS pattern does not match its own ligand")
    pos = tmol.GetConformer().GetPositions()[list(match)]
    out = {}
    for chain in model:
        if chain.name not in ("A", "B"):
            continue
        ref, ent = (CHAIN_A, 1) if chain.name == "A" else (CHAIN_B, 2)
        res = [(r.seqid.num, AA3.get(r.name, "X")) for r in chain
               if r.name in AA3]
        mp = map_chain(res, ref)
        if mp is None:
            raise RuntimeError(f"{entry} chain {chain.name}: <90% identity")
        for r in chain:
            if r.name not in AA3 or r.seqid.num not in mp:
                continue
            xyz = np.array([[a.pos.x, a.pos.y, a.pos.z] for a in r])
            d = np.sqrt(((xyz[:, None, :] - pos[None, :, :]) ** 2).sum(-1)).min()
            if d <= CONTACT_CUT:
                out[(ent, mp[r.seqid.num])] = float(d)
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--limit", type=int, default=0)
    a = ap.parse_args()
    if len(CHAIN_A) != 46 or len(CHAIN_B) != 168:
        raise SystemExit("ABORT: construct is not the official 46+168")
    ser = ser_position()
    print(f"catalytic Ser = chain B position {ser} ({CHAIN_B[ser-1]})")

    rows = list(csv.DictReader(open(BENCH, encoding="utf-8")))
    if a.limit:
        rows = rows[:a.limit]
    lib, tmols = load_library()
    usable = [e for e, r in lib.items() if r["site"] == "0" and e in tmols]
    print(f"library: {len(lib)} entries, {len(usable)} site-0 with a ligand mol")
    lfp = {e: AllChem.GetMorganFingerprintAsBitVect(tmols[e], 2, 2048)
           for e in usable}
    lcan = {e: canon(Chem.MolToSmiles(tmols[e])) for e in usable}

    OUT.mkdir(parents=True, exist_ok=True)
    jobs = {"B0": [], "B1": [], "B2": []}
    audit = []
    for r in rows:
        name = f"{r['entry']}_{r['lig_code']}"
        q = Chem.MolFromSmiles(r["smiles"])
        qc = canon(r["smiles"])
        nq = q.GetNumHeavyAtoms()
        qfp = AllChem.GetMorganFingerprintAsBitVect(q, 2, 2048)
        cands = [e for e in usable
                 if e != r["entry"] and e != r["loo_exclude"] and lcan[e] != qc]
        cands.sort(key=lambda e: -DataStructs.TanimotoSimilarity(qfp, lfp[e]))
        chosen = []
        for e in cands[:TOPK_TANIMOTO]:
            patt, n = mcs_pattern(q, tmols[e])
            if patt is None or n < MIN_MCS or n / nq < MIN_MCS_FRAC:
                continue
            try:
                res = analogue_residues(e, tmols[e], patt)
            except RuntimeError as ex:
                audit.append((name, e, "SKIP", str(ex)))
                continue
            chosen.append((e, n, res))
            if len(chosen) == N_ANALOGUES:
                break

        # vote: residues contacted in >= 2 analogues if we have >= 2, else all
        votes = {}
        for _e, _n, res in chosen:
            for k, d in res.items():
                votes.setdefault(k, []).append(d)
        need = 2 if len(chosen) >= 2 else 1
        keep = sorted(((np.mean(v), k) for k, v in votes.items()
                       if len(v) >= need))[:MAX_RESIDUES]
        extra = [k for _d, k in keep if not (k[0] == 2 and k[1] == ser)]

        base = _job(name, r["smiles"])
        b0 = base
        b1 = json.loads(json.dumps(base))
        b2 = json.loads(json.dumps(base))

        def pocket(res_keys):
            return {"pocket": {
                "binder_chain": {"entity": 3, "copy": 1},
                "contact_residues": [{"entity": e, "copy": 1, "position": p}
                                     for e, p in res_keys],
                "max_distance": POCKET_MAX_D}}

        b1["constraint"] = pocket([(2, ser)])
        # no analogue passed -> B2 degrades to B1 on purpose and is FLAGGED
        b2["constraint"] = pocket([(2, ser)] + extra)
        jobs["B0"].append(b0)
        jobs["B1"].append(b1)
        jobs["B2"].append(b2)
        audit.append((name, ";".join(e for e, _n, _r in chosen),
                      "B2_RES", len(extra)))

    for arm, js in jobs.items():
        p = OUT / f"px_bench_{arm}.json"
        p.write_text(json.dumps(js, indent=1), encoding="utf-8")
        back = json.loads(p.read_text(encoding="utf-8"))
        if len(back) != len(js):
            raise SystemExit(f"ABORT: {p} round-tripped {len(back)} of {len(js)}")
        for o, b in zip(js, back):
            if (o["sequences"][2]["ligand"]["ligand"]
                    != b["sequences"][2]["ligand"]["ligand"]):
                raise SystemExit(f"ABORT: SMILES changed on round trip {o['name']}")
        print(f"wrote {p}  ({len(js)} jobs)")

    with open(OUT / "px_bench_audit.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["name", "analogues", "tag", "n_or_msg"])
        w.writerows(audit)
    n_with = sum(1 for x in audit if x[2] == "B2_RES" and x[3] > 0)
    n_skip = sum(1 for x in audit if x[2] == "SKIP")
    print(f"B2 carries analogue residues for {n_with}/{len(rows)} queries; "
          f"{n_skip} analogue protein maps refused")
    return 0


if __name__ == "__main__":
    sys.exit(main())
