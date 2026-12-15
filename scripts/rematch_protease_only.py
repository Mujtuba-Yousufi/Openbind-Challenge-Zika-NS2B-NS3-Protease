#!/usr/bin/env python
"""Re-match the unreadable compounds against PROTEASE-ONLY templates.

WHY (PLAN.md sec 8az, Finding 239)
----------------------------------
`data/template_coverage.csv` picks each compound's "best template" by ligand
MCS and ECFP4 Tanimoto **and nothing else**. For 16 of the 400 it picked an
**NS3 helicase** structure -- a different domain of the same polyprotein, with a
different binding site. A fragment that binds both is unremarkable, so the
ligand match looked excellent (their Tanimoto is *above* the covered set's
median). Those compounds must not be given a helicase reading; they need a
protease analogue or none at all.

⛔ This script does NOT touch `data/template_coverage.csv`. It writes a new
table, so the 377 readings already measured against it stay reproducible
([[comparison-needs-one-instrument]]). Only the rows it re-matches differ.

⛔ It does not reimplement the matcher either. It restricts the candidate set
and then shells out to `scripts/template_coverage.py` -- the same MCS
parameters, the same fingerprint, the same top-12 prefilter that produced every
existing row ([[never-retype-a-call-you-can-copy]]).

The restriction is defined by what is actually USABLE, not by a guess about
which entries are the protease:

  * the entry has an aligned receptor in `data/library/aligned/`, and
  * `<entry>_<lig>` is a key in `ligands/template_ligands.sdf`.

Both conditions were enforced by a receptor fit gate, so a helicase cannot be
in that set -- a different protein cannot fit the frame at <= 1.0 A.

Usage:
  python scripts/rematch_protease_only.py --sub submission_c9relief
  python scripts/rematch_protease_only.py --sub submission_c9relief --all
"""

from __future__ import annotations

import argparse
import csv
import io
import json
import pathlib
import subprocess
import sys

from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")

PROJECT = pathlib.Path(__file__).resolve().parent.parent
PY = PROJECT / ".venv/Scripts/python.exe"
ALIGNED = PROJECT / "data/library/aligned"
SDF = PROJECT / "data/library/ligands/template_ligands.sdf"
COV_IN = PROJECT / "data/template_coverage.csv"
COV_OUT = PROJECT / "data/template_coverage_protease.csv"
WORK = PROJECT / "data/library/rematch_work"

# below this the analogue is too partial for the core comparison to mean
# anything; the instrument's own strata start at 0.5
MIN_FRAC_USABLE = 0.5


def main_site_entries() -> set[str]:
    """Entries whose ligand sits in the MAIN (catalytic) site.

    [STOP] Finding 241. Restricting to the protease is NOT enough: the library
    carries 13 entries whose ligand binds a SECONDARY site of the same protein
    (`site != 0` in library.csv -- 7 at site 4, 2 at site 1, 2 at site 2, one
    each at 3 and 5). A core comparison against one of those measures the
    distance between two different pockets, which is ~22-24 A and says nothing
    about the pose. Every reading above 10 A in the live instrument was one of
    these, and all four were artifacts.
    [STOP] An entry MISSING from library.csv must raise, never read as
    "not the main site". extend_template_library.py writes aligned/ and the
    SDF but not library.csv, so the four entries added on 2026-12-07 were
    absent from the table -- and the first version of this gate silently
    dropped all four, which were the templates for 39 of the 400 compounds.
    A lookup that cannot find its value is an ERROR.
    """
    labelled, out = set(), set()
    for r in csv.DictReader(io.open(PROJECT / "data/library/library.csv",
                                    encoding="utf-8")):
        labelled.add(r["entry"])
        if r["site"] == "0":
            out.add(r["entry"])
    unlabelled = {p.stem for p in ALIGNED.glob("*.pdb")} - labelled
    assert not unlabelled, (
        "aligned/ holds entries with no site label in library.csv: %s"
        "  --  run: python scripts/library_csv_sync.py --write"
        % ", ".join(sorted(unlabelled)))
    return out


def usable_keys() -> tuple[set[str], set[str]]:
    """(entry_lig keys, ligand codes) that the instrument can actually read."""
    aligned = {p.stem for p in ALIGNED.glob("*.pdb")} & main_site_entries()
    keys, codes = set(), set()
    for m in Chem.SDMolSupplier(str(SDF), removeHs=True, sanitize=True):
        if m is None:
            continue
        e, c = m.GetProp("entry"), m.GetProp("lig_code")
        if e in aligned:
            keys.add("%s_%s" % (e, c))
            codes.add(c)
    return keys, codes


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--sub", default="submission_c9relief",
                    help="archive whose crystal_core_* run names the "
                         "unreadable compounds")
    ap.add_argument("--all", action="store_true",
                    help="re-match all 400 instead of only the unreadable")
    a = ap.parse_args()

    WORK.mkdir(parents=True, exist_ok=True)
    keys, codes = usable_keys()
    print("usable entry_lig keys : %d over %d ligand codes" % (len(keys), len(codes)))

    # ---- which compounds need re-matching ------------------------------
    cov = {r["Molecule_Name"]: r for r in csv.DictReader(
        io.open(COV_IN, encoding="utf-8"))}
    smiles = {r["Molecule_Name"]: r["SMILES"] for r in csv.DictReader(
        io.open(PROJECT / "data/test_blinded.csv", encoding="utf-8"))}

    if a.all:
        todo = sorted(cov)
    else:
        cc = PROJECT / ("data/cofold_prod/crystal_core_%s.csv" % a.sub)
        assert cc.is_file(), "run crystal_core_check.py --sub %s first" % a.sub
        site0 = main_site_entries()
        cur = list(csv.DictReader(io.open(cc, encoding="utf-8")))
        bad_site = [r["name"] for r in cur if r["status"] == "ok"
                    and r["template"].split("_")[0] not in site0]
        todo = sorted({r["name"] for r in cur if r["status"] != "ok"}
                      | set(bad_site))
        print("  unreadable           : %d" % sum(1 for r in cur
                                                  if r["status"] != "ok"))
        print("  on a SECONDARY site  : %d  (those readings are artifacts)"
              % len(bad_site))
    print("compounds to re-match : %d" % len(todo))

    # ---- restricted candidate set --------------------------------------
    tj = json.load(io.open(PROJECT / "data/templates.json", encoding="utf-8"))
    aligned = {p.stem for p in ALIGNED.glob("*.pdb")}
    aligned = aligned & main_site_entries()
    pairs = [[e, d, c] for e, d, c in tj["pairs"]
             if e in aligned and "%s_%s" % (e, c) in keys]
    sm = {c: s for c, s in tj["smiles"].items() if c in codes}
    restricted = WORK / "templates_protease_only.json"
    json.dump({"pairs": pairs, "smiles": sm},
              io.open(restricted, "w", encoding="utf-8"))
    print("restricted candidate set: %d pairs, %d smiles  (was %d / %d)"
          % (len(pairs), len(sm), len(tj["pairs"]), len(tj["smiles"])))

    sub_csv = WORK / "challenge_subset.csv"
    with io.open(sub_csv, "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["Molecule_Name", "SMILES"])
        w.writeheader()
        for n in todo:
            w.writerow({"Molecule_Name": n, "SMILES": smiles[n]})

    # ---- the SAME matcher, restricted ----------------------------------
    frag = WORK / "coverage_fragment.csv"
    print("\n--- scripts/template_coverage.py (unmodified) ---")
    r = subprocess.run(
        [str(PY), str(PROJECT / "scripts/template_coverage.py"),
         "--challenge", str(sub_csv), "--templates", str(restricted),
         "--out", str(frag)],
        capture_output=True, text=True)
    sys.stdout.write(r.stdout[-1500:])
    if r.returncode != 0:
        sys.stderr.write(r.stderr[-2000:])
        return 1

    new = {x["Molecule_Name"]: x for x in csv.DictReader(
        io.open(frag, encoding="utf-8"))}

    # ---- report, then merge --------------------------------------------
    print("\n%-22s %-26s %-26s" % ("compound", "WAS (helicase etc.)", "NOW (protease only)"))
    kept = weak = 0
    for n in todo:
        o, w2 = cov[n], new.get(n)
        if w2 is None:
            print("  %-22s %-26s %s" % (n, o["best_template_lig"], "no match returned"))
            continue
        ofrac, nfrac = float(o["mcs_frac"] or 0), float(w2["mcs_frac"] or 0)
        e = (w2["template_entries"].split(";")[0] or "?").strip()
        flag = ""
        if nfrac < MIN_FRAC_USABLE:
            flag = "  <- below %.1f, NOT usable" % MIN_FRAC_USABLE
            weak += 1
        else:
            kept += 1
        print("  %-22s %-8s frac %-5.3f  ->  %-6s %-8s frac %-5.3f tan %-5s%s"
              % (n, o["best_template_lig"], ofrac, e,
                 w2["best_template_lig"], nfrac, w2["tanimoto"], flag))
    print("\nusable protease analogue found: %d   too partial to use: %d"
          % (kept, weak))

    merged = dict(cov)
    for n, row in new.items():
        merged[n] = {k: row.get(k, "") for k in cov[n]}
    with io.open(COV_OUT, "w", encoding="utf-8", newline="") as fh:
        w3 = csv.DictWriter(fh, fieldnames=list(next(iter(cov.values())).keys()))
        w3.writeheader()
        for n in sorted(merged):
            w3.writerow(merged[n])
    print("\n-> %s  (%d rows; %d re-matched, the rest copied verbatim)"
          % (COV_OUT.name, len(merged), len(new)))
    print("[STOP] data/template_coverage.csv is UNTOUCHED, so every reading")
    print("       already measured against it stays reproducible.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
