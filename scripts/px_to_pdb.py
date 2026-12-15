"""Convert Protenix `*_sample_N.cif` output into the project's PDB convention,
then apply the `d_cat` gate — Stage 1 gates S1a and S1b of
`data/cofold_prod/PREREG_second_engine.md`.

⭐ The point of the naming here is that the EXISTING, validated scorer consumes
the result unchanged: files land as `<name>/<name>_sample_N_model.pdb`, which is
exactly what `of3_score.py --run-dir` globs for, so arm PX is scored by the same
instrument as arms A/C with no second code path
([[comparison-needs-one-instrument]]).

⛔ Every structural assumption is asserted rather than trusted, because
Protenix exits 0 on a skipped query just as Boltz and OpenFold3 do:

  * chain A is the official 46 aa NS2B and chain B the official 168 aa NS3 —
    compared as sequences, not as residue counts, since a count matches a wrong
    construct too (`CLAUDE.md` defect 2 was exactly that);
  * exactly one ligand residue, in its own chain, carrying no hydrogens;
  * its heavy-atom count equals RDKit's count for that query's SMILES, so a
    truncated or substituted ligand cannot pass silently;
  * atom names are unique, because `pose_spread.py` pairs atoms BY NAME and a
    duplicate would mispair rather than fail ([[float32-hides-atom-addressing]]);
  * the written PDB is re-read and its ligand re-checked.

Usage:
  python scripts/px_to_pdb.py --run-dir <protenix out tree> --out <dir>
"""
from __future__ import annotations

import argparse
import collections
import csv
import json
import pathlib
import re
import shutil
import sys

import gemmi
import numpy as np
from rdkit import Chem, RDLogger

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from of3_build_inputs import (  # noqa: E402
    BENCH, BLINDED, CHAIN_A, CHAIN_B)
from site_audit_all400 import catalytic_atoms, load  # noqa: E402

RDLogger.DisableLog("rdApp.*")
PROJECT = pathlib.Path(__file__).resolve().parent.parent
DCAT_CUT = 11.83                      # proven bound, dcat_bound_slack.py
SAMPLE_RE = re.compile(r"_sample_(\d+)\.cif$", re.I)


def heavy_from_smiles(smi: str) -> int:
    m = Chem.MolFromSmiles(smi)
    if m is None:
        raise SystemExit("ABORT: unparseable SMILES " + smi)
    return Chem.RemoveAllHs(m).GetNumHeavyAtoms()


def convert(cif: pathlib.Path, dest: pathlib.Path, n_heavy_want: int) -> dict:
    """Write one PDB in project convention; raise on any violated assumption."""
    st = gemmi.read_structure(str(cif))
    st.setup_entities()
    st.remove_waters()
    if len(st) != 1:
        raise SystemExit("ABORT: %s has %d models" % (cif.name, len(st)))
    model = st[0]

    prot, ligres = {}, []
    for ch in model:
        names = [r.name for r in ch]
        aa = gemmi.one_letter_code(names).upper()
        # a chain is protein iff every residue is a standard amino acid
        if aa and "X" not in aa:
            prot[ch.name] = (ch, aa)
        else:
            for r in ch:
                ligres.append((ch, r))

    for cid, want in (("A", CHAIN_A), ("B", CHAIN_B)):
        if cid not in prot:
            raise SystemExit("ABORT: %s has no protein chain %s (chains %s)"
                             % (cif.name, cid, sorted(prot)))
        got = prot[cid][1]
        if got != want.upper():
            raise SystemExit(
                "ABORT: %s chain %s is not the official construct "
                "(len %d vs %d; first difference at %d)"
                % (cif.name, cid, len(got), len(want),
                   next((i for i, (x, y) in enumerate(zip(got, want.upper()))
                         if x != y), min(len(got), len(want)))))

    if len(ligres) != 1:
        raise SystemExit("ABORT: %s has %d non-protein residues, expected 1 (%s)"
                         % (cif.name, len(ligres),
                            [r.name for _, r in ligres][:6]))
    lch, lres = ligres[0]

    nh = sum(1 for a in lres if a.element == gemmi.Element("H"))
    if nh:
        raise SystemExit("ABORT: %s ligand carries %d hydrogens; the "
                         "submission format is heavy atoms only"
                         % (cif.name, nh))
    if len(lres) != n_heavy_want:
        raise SystemExit("ABORT: %s ligand has %d heavy atoms, SMILES says %d"
                         % (cif.name, len(lres), n_heavy_want))
    anames = [a.name for a in lres]
    dup = [k for k, v in collections.Counter(anames).items() if v > 1]
    if dup:
        raise SystemExit("ABORT: %s ligand has duplicate atom names %s — "
                         "pose_spread.py pairs atoms by name"
                         % (cif.name, dup[:5]))

    lres.name = "LIG"
    lres.het_flag = "H"
    lch.name = "C"
    st.setup_entities()
    dest.parent.mkdir(parents=True, exist_ok=True)
    st.write_pdb(str(dest))

    # re-read, because a write that silently dropped the ligand must not pass
    back = gemmi.read_structure(str(dest))
    back.remove_waters()
    got_lig = [r for ch in back[0] for r in ch if r.name == "LIG"]
    if len(got_lig) != 1 or len(got_lig[0]) != n_heavy_want:
        raise SystemExit("ABORT: %s re-read gives %d LIG residues"
                         % (dest.name, len(got_lig)))

    # d_cat on the written file, through the project's own primitives
    lig, _ca, bres = load(dest)
    cat, err = catalytic_atoms(bres)
    if cat is None:
        raise SystemExit("ABORT: %s catalytic Ser not located: %s"
                         % (dest.name, err))
    og_pos, og_num = cat["ser"]      # (xyz array, residue number)
    cen = np.asarray(lig, dtype=float).mean(axis=0)
    d = float(np.linalg.norm(cen - og_pos))

    # ⭐ Carry Protenix's confidence across under the name of3_score.py already
    # looks for, so arm PX is ranked by the SAME code as arms A/C. Protenix
    # calls it `ranking_score`, which that function reads directly.
    conf = {}
    m = SAMPLE_RE.search(cif.name)
    if m:
        src = cif.with_name(cif.name.replace(
            "_sample_%s.cif" % m.group(1),
            "_summary_confidence_sample_%s.json" % m.group(1)))
        if src.exists():
            try:
                conf = json.loads(src.read_text("utf-8"))
            except Exception:                                  # noqa: BLE001
                conf = {}
            shutil.copyfile(
                src, dest.with_name(
                    dest.name.replace("_model.pdb",
                                      "_confidences_aggregated.json")))
    return {"d_cat": d, "n_heavy": len(lres), "ser_num": og_num,
            "ranking_score": conf.get("ranking_score"),
            "plddt": conf.get("plddt"), "iptm": conf.get("iptm"),
            "has_clash": conf.get("has_clash")}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run-dir", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--expect-queries", type=int, default=0)
    ap.add_argument("--expect-samples", type=int, default=5)
    ap.add_argument("--blinded", action="store_true",
                    help="the 400 challenge compounds (no references)")
    a = ap.parse_args()

    run, out = pathlib.Path(a.run_dir), pathlib.Path(a.out)
    if not run.is_dir():
        print("ABORT: no run dir " + str(run), file=sys.stderr)
        return 1

    if a.blinded:
        ref = {r["Molecule_Name"]: {"smiles": r["SMILES"]}
               for r in csv.DictReader(open(BLINDED, encoding="utf-8"))}
    else:
        ref = {r["entry"] + "_" + r["lig_code"]: r
               for r in csv.DictReader(open(BENCH, encoding="utf-8"))}

    cifs = sorted(run.rglob("*_sample_*.cif"))
    if not cifs:
        print("ABORT: no *_sample_*.cif under " + str(run), file=sys.stderr)
        return 1

    # ⛔ Attribution is the DIRECTORY Protenix created for the job, not a
    # substring search over query names. A substring match mis-attributes
    # silently whenever one name contains another, and a wrong pairing is
    # invisible downstream ([[residue-number-pairing-blind-to-offset]]).
    byq: dict[str, list[pathlib.Path]] = {}
    for c in cifs:
        parts = c.relative_to(run).parts
        if not parts:
            print("ABORT: " + str(c) + " is not under the run dir",
                  file=sys.stderr)
            return 1
        name = parts[0]
        if name not in ref:
            print("ABORT: output dir %r is not a known query (%d known)"
                  % (name, len(ref)), file=sys.stderr)
            return 1
        if not c.name.startswith(name + "_sample_"):
            print("ABORT: %s sits in dir %r but is not named for it"
                  % (c.name, name), file=sys.stderr)
            return 1
        byq.setdefault(name, []).append(c)

    rows = []
    for name in sorted(byq):
        want = heavy_from_smiles(ref[name]["smiles"])
        if ref[name].get("n_heavy") and int(ref[name]["n_heavy"]) != want:
            print("  WARNING %s csv n_heavy=%s but SMILES gives %d"
                  % (name, ref[name]["n_heavy"], want))
        for c in sorted(byq[name]):
            m = SAMPLE_RE.search(c.name)
            if not m:
                print("ABORT: no sample index in " + c.name, file=sys.stderr)
                return 1
            idx = int(m.group(1))
            dest = out / name / ("%s_sample_%d_model.pdb" % (name, idx))
            r = convert(c, dest, want)
            def f(k, fmt="%.4f"):
                return "" if r.get(k) is None else fmt % r[k]
            rows.append({"name": name, "sample": idx,
                         "d_cat": "%.3f" % r["d_cat"],
                         "n_heavy": r["n_heavy"], "ser_num": r["ser_num"],
                         "dcat_pass": int(r["d_cat"] <= DCAT_CUT),
                         "ranking_score": f("ranking_score"),
                         "plddt": f("plddt", "%.3f"),
                         "iptm": f("iptm"),
                         "has_clash": f("has_clash", "%d"),
                         "pdb": str(dest)})

    csv_path = out / "px_dcat.csv"
    with open(csv_path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    ns = sorted({len(v) for v in byq.values()})
    npass = sum(r["dcat_pass"] for r in rows)
    ds = sorted(float(r["d_cat"]) for r in rows)
    print("converted %d poses over %d queries -> %s"
          % (len(rows), len(byq), out))
    print("wrote " + str(csv_path))
    print("\nS1a  queries %d, samples per query %s"
          % (len(byq), ns))
    if a.expect_queries:
        ok = (len(byq) == a.expect_queries
              and ns == [a.expect_samples])
        print("     %s expected %d x %d"
              % ("PASS" if ok else "FAIL",
                 a.expect_queries, a.expect_samples))
    print("S1b  d_cat <= %.2f A : %d/%d  %s"
          % (DCAT_CUT, npass, len(rows),
             "PASS" if npass == len(rows) else "FAIL"))
    print("     d_cat min %.2f  median %.2f  max %.2f"
          % (ds[0], ds[len(ds) // 2], ds[-1]))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
