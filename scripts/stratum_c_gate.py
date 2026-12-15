"""PREREG_stratum_c_rejudged.md: gate the 8 never-gated stratum-C transplants.

⛔ Stratum C was rejected by series consistency and **never offered to
PoseBusters** (`crystal_work/pb.csv` holds A u B only). CLAUDE.md records that
the rejection carries no information where a compound's evaluators themselves
triggered -- the `7H1H_NZ1` family had 100 % co-triggering evaluators and so
structurally could not pass.

Candidate set and acceptance rule are fixed in the prereg and reproduced here as
constants so they cannot drift: `n_clash == 0` (6 of 6 predictive in §8ag) and
`mcs_frac >= 0.70`; accept iff `pb22 == 1` and `d_cat <= 11.83 A`.

Check logic is the production one (`score_submission.py`), so pb18/pb22 mean
here exactly what they mean on the board
([[posebusters-full-report-verdict-trap]]).

Usage:
  .venv/Scripts/python.exe scripts/stratum_c_gate.py
"""
from __future__ import annotations

import collections
import csv
import io
import pathlib
import sys
import tempfile

import numpy as np
from posebusters import PoseBusters
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from site_audit_all400 import catalytic_atoms, load  # noqa: E402
from score_submission import (  # noqa: E402
    IDENTITY_CHECKS,
    PB_EXCLUDE_SUBSTR,
    ligand_mol,
    split_complex,
)

RDLogger.DisableLog("rdApp.*")
PROJECT = pathlib.Path(__file__).resolve().parent.parent
CP = PROJECT / "data/cofold_prod"
POSES = CP / "crystal_work/pdb"
DCAT_MAX = 11.83


def d_cat(pdb: pathlib.Path):
    """Verbatim from crystal_gate.py: ligand CENTROID to the catalytic Ser OG,
    with the triad located BY MOTIF and verified by residue name.

    ⛔ My first version of this hard-coded ("B", 135, "OG") and took a MINIMUM
    distance. Both are wrong: the construct numbering is not PDB numbering, and
    the production rule is centroid-based. It returned NaN rather than a
    plausible-looking number, which is the only reason the error surfaced
    ([[openbind-consensus-site-instrument]]: find the triad by motif).
    """
    lig, _, bres = load(pdb)
    cat, _err = catalytic_atoms(bres)
    if cat is None or lig.size == 0:
        return None
    og, _resnum = cat["ser"]
    return float(np.linalg.norm(lig.mean(axis=0) - og))


def main() -> int:
    tr = {r["name"]: r for r in csv.DictReader(
        io.open(CP / "crystal_transplant.csv", encoding="utf-8"))}
    smiles = {r["Molecule_Name"]: r["SMILES"] for r in csv.DictReader(
        io.open(PROJECT / "data/test_blinded.csv", encoding="utf-8"))}

    # rebuild the candidate set from the filed rules, then assert it
    cand = sorted(
        n for n, r in tr.items()
        if r["stratum"] == "C" and r["status"] == "built"
        and r["n_clash"] == "0" and float(r["frac"]) >= 0.70)
    print("candidates from the filed rules (stratum C, n_clash==0, "
          "frac>=0.70): %d" % len(cand))
    assert len(cand) == 8, "candidate set drifted: %s" % cand
    print("  " + ", ".join(c[-3:] for c in cand))
    print()

    # --- write the poses with the VALIDATED writer -------------------------
    # Stratum C was never written out (crystal_work/pdb holds A u B only), so
    # the poses are reconstructed from crystal_transplant.json's sdf through
    # `stereo_write_pdb.py` -- the same writer crystal_gate.py used, which
    # enforces stereochemistry rather than trusting the sdf.
    import json
    import subprocess
    recs = json.loads(io.open(CP / "crystal_transplant.json",
                              encoding="utf-8").read())
    sel = [r for r in recs if r["name"] in set(cand)]
    assert len(sel) == len(cand), (len(sel), len(cand))
    work = CP / "stratum_c_work"
    # ⛔ Do NOT rmtree here: OneDrive holds a lock on a freshly written
    # directory and `shutil.rmtree` dies with WinError 5. Clear the files and
    # reuse the directory instead, then assert the count afterwards.
    (work / "pdb").mkdir(parents=True, exist_ok=True)
    for old_f in (work / "pdb").glob("*.pdb"):
        old_f.unlink()
    cjson = work / "candidates.json"
    io.open(cjson, "w", encoding="utf-8").write(json.dumps(sel, indent=1))
    w = subprocess.run(
        [sys.executable, str(PROJECT / "scripts/stereo_write_pdb.py"),
         "--rebuilt", str(cjson), "--out-dir", str(work / "pdb"),
         "--report", str(work / "write.csv")],
        capture_output=True, text=True)
    written = sorted((work / "pdb").glob("*.pdb"))
    print("written by the validated writer: %d of %d (exit %d)"
          % (len(written), len(cand), w.returncode))
    if len(written) < len(cand):
        for ln in (w.stdout + w.stderr).strip().splitlines()[-8:]:
            print("    " + ln)
    if not written:
        print("⛔ writer produced nothing -- cannot judge the arm")
        return 1
    print()

    buster = PoseBusters(config="dock", max_workers=0)
    buster_id = PoseBusters(config="redock", max_workers=0)
    rows, fails = [], collections.Counter()
    with tempfile.TemporaryDirectory() as td:
        tmp = pathlib.Path(td)
        for name in cand:
            pose = work / "pdb" / ("%s.pdb" % name)
            rec = {"name": name, "donor": tr[name]["template"],
                   "d_core_before": tr[name]["d_core_before"],
                   "frac": tr[name]["frac"], "pb18": 0, "pb22": 0,
                   "d_cat": "", "accepted": 0, "note": ""}
            if not pose.is_file():
                rec["note"] = "pose missing"
                rows.append(rec)
                continue
            try:
                _dc = d_cat(pose)
                rec["d_cat"] = "" if _dc is None else "%.3f" % _dc
                prot_p, lig_p = split_complex(pose, tmp)
                mol, err = ligand_mol(lig_p, smiles[name])
                if mol is None:
                    rec["note"] = "ligand build failed: %s" % err
                    rows.append(rec)
                    continue
                row = buster.bust([mol], None, str(prot_p)).iloc[0].to_dict()
                base = [k for k in row if k not in IDENTITY_CHECKS
                        and PB_EXCLUDE_SUBSTR not in k.lower()]
                bad = [k for k in base if not bool(row[k])]
                rec["pb18"] = int(not bad)
                for k in bad:
                    fails[k] += 1
                if bad:
                    rec["note"] = "PB18: " + ",".join(bad)
                ref = Chem.AddHs(Chem.MolFromSmiles(smiles[name]))
                if AllChem.EmbedMolecule(ref, randomSeed=0xC0FFEE) == 0:
                    ref = Chem.RemoveAllHs(ref)
                    idrow = buster_id.bust(
                        [mol], ref, str(prot_p)).iloc[0].to_dict()
                    present = [k for k in IDENTITY_CHECKS if k in idrow]
                    if len(present) == len(IDENTITY_CHECKS):
                        idbad = [k for k in present if not bool(idrow[k])]
                        rec["pb22"] = int(not bad and not idbad)
                        for k in idbad:
                            fails[k] += 1
                        if not bad and idbad:
                            rec["note"] = "PB22: " + ",".join(idbad)
                    else:
                        rec["note"] += "; identity checks absent"
                else:
                    rec["note"] += "; identity embedding failed"
                if not rec["d_cat"]:
                    rec["note"] += "; d_cat unavailable -> NOT accepted"
                    rec["accepted"] = 0
                else:
                    rec["accepted"] = int(rec["pb22"] == 1
                                          and float(rec["d_cat"]) <= DCAT_MAX)
            except Exception as e:  # noqa: BLE001
                rec["note"] = "%s: %s" % (type(e).__name__, e)
            rows.append(rec)

    print("%-22s %-14s %-9s %-6s %-6s %-8s %-4s %s"
          % ("compound", "donor", "d_core", "frac", "pb22", "d_cat", "acc",
             "note"))
    for r in rows:
        print("%-22s %-14s %-9s %-6s %-6d %-8s %-4d %s"
              % (r["name"], r["donor"], r["d_core_before"], r["frac"],
                 r["pb22"], r["d_cat"], r["accepted"], r["note"][:34]))
    acc = [r for r in rows if r["accepted"]]
    print()
    if fails:
        print("failing checks:")
        for ck, n in fails.most_common():
            print("  %-42s %d" % (ck, n))
        print()
    print("ACCEPTED: %d of %d (prereg rule: pb22 == 1 and d_cat <= %.2f)"
          % (len(acc), len(rows), DCAT_MAX))

    # the prereg's donor-concentration stop rule
    don = collections.Counter(r["donor"] for r in acc)
    print()
    print("DONOR CONCENTRATION (prereg stop rule -- report with the count):")
    for d, n in don.most_common():
        print("  %-16s %d compound(s)" % (d, n))
    if acc and don.most_common(1)[0][1] > len(acc) / 2:
        d, n = don.most_common(1)[0]
        print("  ⛔⛔ %d of %d accepted compounds come from ONE donor (%s)."
              % (n, len(acc), d))
        print("     This is ONE bet on one template, not %d independent bets."
              % len(acc))

    with io.open(CP / "stratum_c_gate.csv", "w", encoding="utf-8",
                 newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print()
    print("-> %s" % (CP / "stratum_c_gate.csv"))
    if len(acc) < 3:
        print()
        print("⛔ PREREG: fewer than 3 accepted -- do not spend a slot on this")
        print("   alone; stack with the banked 350 (§8ao F216) or hold.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
