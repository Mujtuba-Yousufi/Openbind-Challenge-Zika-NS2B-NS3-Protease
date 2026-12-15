#!/usr/bin/env python
"""Keep library.csv and library.json in step with aligned/.

WHY (PLAN.md sec 8ba, Findings 241-242)
---------------------------------------
`extend_template_library.py` used to write `aligned/<entry>.pdb` and the ligand
SDF and NOTHING else, so after the 2026-12-07 extension the library held **197
aligned entries and 193 labelled rows**. `library.csv` is where the `site`
column lives, and 11 scripts read it.

[STOP] That turned a missing row into a wrong ANSWER. A site gate written as

    site0 = {r["entry"] for r in library.csv if r["site"] == "0"}
    ...  if entry in site0  ...

reads "absent" as "not the main site", silently, with no error. It dropped all
four new entries, which were the best template for 39 of the 400 compounds, and
so DEGRADED the instrument it was written to repair. A lookup that cannot find
its value is an ERROR, not a False
([[missing-row-must-raise-not-return-false]]).

The site label is recomputed with the library's OWN rule -- single linkage at
`SITE_LINK = 6.0` A on the aligned ligand centroid -- never guessed. On the four
entries added 2026-12-07:

  9RM4 / 9RM6 / 9RM7 : 0.11-0.22 A from the nearest site-0 centroid  -> site 0
  6L4Z               : 35.50 A from EVERY labelled centroid          -> new site 6

[STOP] 6L4Z is the lesson in miniature: right protein, fits the reference frame
at 0.622 A over 154 CA pairs at identity 1.000, and its ligand binds 35-45 A
from the catalytic pocket. A receptor fit gate cannot see a wrong pocket; only
the ligand centroid can ([[site-gate-right-protein-wrong-pocket]]).

`library.json` is synced too even though nothing currently READS it, because
sec 8az used `library.json["rejected"] == []` as the evidence that 59 entries
were never seen rather than ever judged. A stale `entries` map would let the
next reader repeat that diagnosis against the wrong denominator.

Usage:
  python scripts/library_csv_sync.py              # report only
  python scripts/library_csv_sync.py --write      # append the rows
`extend_template_library.py --commit` calls `sync(write=True, smiles=...)`
directly, so the two indexes can no longer drift apart in the first place.
"""

from __future__ import annotations

import argparse
import csv
import io
import json
import pathlib
import sys

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from build_template_library import (LIG, POCKET_R, SITE_LINK, protein_heavy,
                                    read_complex)

PROJECT = pathlib.Path(__file__).resolve().parent.parent
LIBRARY = PROJECT / "data/library"
ALIGNED = LIBRARY / "aligned"
LIBCSV = LIBRARY / "library.csv"
LIBJSON = LIBRARY / "library.json"
REPORT = LIBRARY / "extend_report.csv"
SDFS = ("ligands/template_ligands.sdf", "ligands/template_ligands_extended.sdf")


def lig_xyz(entry: str):
    """Ligand heavy atoms and the whole structure, from the ALIGNED complex."""
    st = read_complex(ALIGNED / ("%s.pdb" % entry))[0]
    xyz = [[a.pos.x, a.pos.y, a.pos.z]
           for ch in st[0] if ch.name == LIG
           for res in ch for a in res if a.element.name != "H"]
    return np.array(xyz, dtype=float), st


def pocket_of(entry: str):
    """(chain, seqid) within POCKET_R of a ligand heavy atom.

    [STOP] Frame-invariant: protein and ligand were transformed together, so
    taking this from the aligned complex gives the same answer as
    build_template_library.py taking it from the deposition frame.
    """
    L, st = lig_xyz(entry)
    P, lab = protein_heavy(st)
    dmin = np.linalg.norm(P[:, None, :] - L[None, :, :], axis=2).min(1)
    return sorted({(lab[i][0], lab[i][1]) for i in np.nonzero(dmin <= POCKET_R)[0]})


def scan_sdfs() -> dict:
    """entry_lig -> SMILES, over every SDF the library might hold them in."""
    from rdkit import Chem, RDLogger
    RDLogger.DisableLog("rdApp.*")
    out = {}
    for rel in SDFS:
        p = LIBRARY / rel
        if not p.is_file():
            continue
        for m in Chem.SDMolSupplier(str(p), removeHs=True, sanitize=True):
            if m is not None:
                out["%s_%s" % (m.GetProp("entry"), m.GetProp("lig_code"))] = \
                    Chem.MolToSmiles(m)
    return out


def sync(write: bool = False, smiles: dict | None = None, quiet: bool = False):
    """Append every aligned/ entry that library.csv does not label.

    `smiles` maps "<entry>_<lig>" to a SMILES string. Pass it when the new
    ligands are not in the live SDF yet -- which is the case inside
    extend_template_library.py's commit, because that script deliberately
    writes the extended SDF BESIDE the old one. Omitted, every SDF is scanned.

    Returns the list of entries added (empty when already in step).
    """
    say = (lambda *a: None) if quiet else print

    rows = list(csv.DictReader(io.open(LIBCSV, encoding="utf-8")))
    fields = list(rows[0].keys())
    labelled = {r["entry"] for r in rows}
    on_disk = {p.stem for p in ALIGNED.glob("*.pdb")}
    missing = sorted(on_disk - labelled)
    stale = sorted(labelled - on_disk)
    say("library.csv %d labelled | aligned/ %d on disk | missing %d | "
        "labelled-but-absent %d"
        % (len(rows), len(on_disk), len(missing), len(stale)))
    assert not stale, ("library.csv labels entries with no aligned/ pdb: %s"
                       % ", ".join(stale))
    if not missing:
        return []

    rep = {r["entry"]: r for r in csv.DictReader(io.open(REPORT, encoding="utf-8"))}
    smi = dict(smiles) if smiles else scan_sdfs()
    cents = {r["entry"]: np.array([float(x) for x in r["lig_centroid"].split()])
             for r in rows}
    sites = {r["entry"]: r["site"] for r in rows}
    next_site = max(int(s) for s in sites.values()) + 1

    new_rows, new_json, pockets = [], {}, {}
    for e in missing:
        r = rep.get(e)
        assert r is not None, (
            "%s is in aligned/ but not in extend_report.csv, so its fit "
            "statistics are unknown -- re-run extend_template_library.py "
            "rather than inventing them" % e)
        assert r["status"] == "ready", (e, r["status"])
        L, _st = lig_xyz(e)
        c = L.mean(0)
        d = {k: float(np.linalg.norm(v - c)) for k, v in cents.items()}
        near = min(d, key=d.get)
        if d[near] <= SITE_LINK:
            site, how = sites[near], "within %.2f A of %s" % (d[near], near)
        else:
            site = str(next_site)
            next_site += 1
            how = "%.2f A from the nearest (%s) -> NEW site" % (d[near], near)
        pk = pocket_of(e)
        key = "%s_%s" % (e, r["lig_code"])
        say("  %-6s %-8s n_heavy %3d  site %-3s  pocket %2d res   %s"
            % (e, r["lig_code"], len(L), site, len(pk), how))

        common = {
            "entry": e, "lig_code": r["lig_code"], "deposit_date": "",
            "n_heavy": len(L), "site": site,
            "fit_rmsd_all": r["fit_rmsd"], "fit_rmsd_core": r["fit_core"],
            "fit_n_kept": r["note"].split("/")[0].replace("kept ", ""),
            "seq_mismatches": 0,
            "ns3_modelled": r["ns3"], "ns2b_modelled": r["ns2b"],
            "n_pocket_res": len(pk),
            "pocket_ns2b_res": sum(1 for ch, _s in pk if ch == "A"),
            "lig_centroid": " ".join("%.2f" % v for v in c),
            "smiles": smi.get(key, ""),
        }
        row = {k: "" for k in fields}
        row.update({k: v for k, v in common.items() if k in fields})
        new_rows.append(row)

        j = dict(common)
        j.pop("smiles", None)
        j.update({"lig_centroid": [round(float(v), 2) for v in c],
                  "pair_method": r["method"], "n_paired": int(r["n_pairs"]),
                  "pair_identity": float(r["identity"]),
                  "nan": "", "ns2b_contacts": "",
                  "added_by": "extend_template_library"})
        new_json[e] = j
        pockets[e] = [[ch, s] for ch, s in pk]
        cents[e], sites[e] = c, site      # visible to later entries this loop

    if not write:
        say("\n(report only; pass --write to append)")
        return missing

    for p in (LIBCSV, LIBJSON):
        bak = p.with_suffix(p.suffix + ".pre_sync")
        if not bak.exists():
            bak.write_bytes(p.read_bytes())
            say("backed up -> %s" % bak.name)

    with io.open(LIBCSV, "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        for r in sorted(rows + new_rows, key=lambda r: (int(r["site"]), r["entry"])):
            w.writerow(r)

    jj = json.load(io.open(LIBJSON, encoding="utf-8"))
    jj["entries"].update(new_json)
    jj["pocket_by_entry"].update(pockets)
    # [STOP] canonical_pocket is NOT recomputed. It is defined over the
    # dominant site at build time and is quoted in the record; silently
    # redefining it would change a published quantity. Re-run
    # build_template_library.py if it ever needs to move.
    jj.setdefault("extended", []).extend(sorted(new_json))
    json.dump(jj, io.open(LIBJSON, "w", encoding="utf-8"), indent=1)

    say("-> library.csv %d entries | library.json entries %d, pocket_by_entry %d"
        % (len(rows) + len(new_rows), len(jj["entries"]), len(jj["pocket_by_entry"])))
    return missing


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--write", action="store_true",
                    help="append the rows (default: report only)")
    a = ap.parse_args()
    sync(write=a.write)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
