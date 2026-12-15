"""Assemble the Protenix-constraint B2 GROUP-SWAP payload (PREREG_px_b2_group_swap.md).

The rule, the sets and the stop rules were filed BEFORE any constrained pose for a
blinded compound existed. This script applies them and widens nothing. It packages
and sends nothing unless `swap` is run without --no-package, and it NEVER uploads:
a send is `scripts/send_slot_safe.py` after the user's explicit go-ahead.

Phases (each aborts on a violated assumption):

  select   gate-and-select the B2 pools with the PRODUCTION rule, by calling
           `of3_gate_select` itself (tag `pxb2`): d_cat <= 11.83 A, then pb22, then
           argmax `ranking_score` among the survivors. Only tier `gated` can swap.
  donor    the donor archive = `submission_arb3` with each gated B2 pick in place of
           its shipped pose (all other files byte-identical), so ONE instrument
           reads shipped and donor alike.
  core     `crystal_core_check.py` on the donor archive (site-gated coverage table).
  swap     derive the swap set from both core tables and the filed rule, assemble the
           payload on `submission_arb3`, and run the stop rules.

THE RULE (per compound in the 33-compound run set; see the prereg)

    shipped pose: d_core >= 3.0 A (T1) or in [2.0, 3.0) A (T2), frac_measured >= 0.6
    B2 pose     : gated (tier `gated`), d_core < 1.5 A, frac_measured >= 0.6,
                  on the SAME template as the shipped reading

⛔ `d_core` of a B2 pose is a GATE here, never evidence of accuracy: the constraint's
residues come from the same analogues the crystal template is drawn from, so the
agreement is partly manufactured. Only the board adjudicates.

Usage:
  .venv/Scripts/python.exe scripts/b2_group_swap.py --phase select --root data/px_constraint/stage2_pdb
  .venv/Scripts/python.exe scripts/b2_group_swap.py --phase donor
  .venv/Scripts/python.exe scripts/b2_group_swap.py --phase core
  .venv/Scripts/python.exe scripts/b2_group_swap.py --phase swap --tier T1 --out-name submission_b2t1 --zip openbind_bc1_b2t1.zip
Dry run of the whole path with an existing archive standing in for the B2 poses:
  ... --tag b2dry --source archive:submission_of3 --phase donor   (then core, then
      swap --tier T1T2 --out-name submission_b2dry --no-package --skip-gate)
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import io
import pathlib
import shutil
import subprocess
import sys

PROJECT = pathlib.Path(__file__).resolve().parent.parent
CP = PROJECT / "data/cofold_prod"
PY = PROJECT / ".venv/Scripts/python.exe"
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
# [STOP] imported, never re-derived ([[never-retype-a-call-you-can-copy]])
from build_corroborated9 import DCAT_CUT, d_cat  # noqa: E402

BASE = "submission_arb3"   # default; --base = whichever archive is (or will be) live
BASES = {"submission_arb3": "bf6b19032c8d7a95c4946a6312c5a5a9",   # names+md5s of the 400 members
         "submission_arb4": "e62ea22c6db2da225ae3fcc1b0043bde",
         # Added 2026-12-11 ~16:20 UTC, BEFORE any constrained pose existed (prereg section 9):
         # the two Group D archives, so B can be built on whatever is live once D has been
         # read. A registry entry only: the rule, the sets and the stop rules are untouched.
         "submission_arb3_poolD": "fed83eb6f236886cd42aadb108412ad0",
         "submission_arb4_poolD": "450710bc9bb394ca6769529c0fbba9a0"}
TARGETS = PROJECT / "data/px_constraint/px_stage2_targets.csv"
BLIND = PROJECT / "data/test_blinded.csv"
COVERAGE = "data/template_coverage_protease.csv"

# THE FILED RULE (PREREG_px_b2_group_swap.md). Do not edit after a pose exists.
T1_CUT = 3.0        # shipped d_core >= this -> tier T1
T2_CUT = 2.0        # shipped d_core in [T2_CUT, T1_CUT) -> tier T2
AGREE = 1.5         # B2 pose d_core must be below this
MIN_FRAC = 0.6      # both cores must be measured over at least this fraction
FILED = (52, 33, 21, 12)   # targets, run set, T1, T2


def md5(p: pathlib.Path) -> str:
    h = hashlib.md5()
    with io.open(p, "rb") as fh:
        for c in iter(lambda: fh.read(1 << 20), b""):
            h.update(c)
    return h.hexdigest()


def content_digest(d: pathlib.Path) -> str:
    agg = hashlib.md5()
    for q in sorted(d.glob("*.pdb")):
        agg.update(q.name.encode())
        agg.update(bytes.fromhex(md5(q)))
    return agg.hexdigest()


def read_targets():
    rows = list(csv.DictReader(io.open(TARGETS, encoding="utf-8")))
    run = {r["name"]: r for r in rows if r["eligible"] == "1"}
    t1 = sum(1 for r in run.values() if r["tier"] == "T1")
    t2 = sum(1 for r in run.values() if r["tier"] == "T2")
    got = (len(rows), len(run), t1, t2)
    if got != FILED:
        raise SystemExit("ABORT: targets table reads %s, prereg filed %s" % (got, FILED))
    return run


def read_core(path: pathlib.Path) -> dict:
    if not path.is_file():
        raise SystemExit("ABORT: missing %s -- run the `core` phase" % path)
    return {r["name"]: r for r in csv.DictReader(io.open(path, encoding="utf-8"))}


def fresh_dir(d: pathlib.Path) -> None:
    """Empty in place (OneDrive keeps a handle, so rmdir can fail with WinError 5)
    and assert it is empty: a LEFTOVER file would silently join the archive."""
    if d.exists():
        for p in d.iterdir():
            p.unlink()
        try:
            d.rmdir()
        except OSError:
            pass
    d.mkdir(parents=True, exist_ok=True)
    assert not any(d.iterdir()), "dir not empty: %s" % d


def need_base(name: str = BASE) -> pathlib.Path:
    if name not in BASES:
        raise SystemExit("ABORT: unknown base %s (known: %s)" % (name, sorted(BASES)))
    base = CP / name
    got = content_digest(base)
    if got != BASES[name] or len(list(base.glob("*.pdb"))) != 400:
        raise SystemExit("ABORT: %s content digest %s != %s (or not 400 files)"
                         % (name, got, BASES[name]))
    return base


# ----------------------------------------------------------------- select
def phase_select(root: pathlib.Path, tag: str, force: bool) -> int:
    import of3_gate_select as G  # the production gate-and-select, unchanged
    run = read_targets()
    full = {r["Molecule_Name"]: r["SMILES"]
            for r in csv.DictReader(io.open(BLIND, encoding="utf-8"))}
    G.set_tag(tag)
    G.SMILES_SOURCE = "blinded"
    G.N_SAMPLES = 5
    G.smiles_map = lambda: {n: full[n] for n in sorted(run)}
    if G.DCAT_CSV.is_file() and not force:
        raise SystemExit("ABORT: %s exists (provenance of a previous run)" % G.DCAT_CSV.name)
    for fn, args in ((G.phase_dcat, (root,)), (G.phase_pb, (root, 0)),
                     (G.phase_select, (root,))):
        rc = fn(*args)
        if rc:
            raise SystemExit("ABORT: %s returned %s" % (fn.__name__, rc))
    sel = list(csv.DictReader(io.open(G.SEL_CSV, encoding="utf-8")))
    tiers = {}
    for r in sel:
        tiers[r["tier"]] = tiers.get(r["tier"], 0) + 1
    print("\nselected %d compounds; tiers %s" % (len(sel), tiers))
    if len(sel) != len(run):
        raise SystemExit("ABORT: %d selected, run set is %d" % (len(sel), len(run)))
    return 0


# ------------------------------------------------------------------ donor
def phase_donor(tag: str, source: str, base_name: str) -> int:
    base = need_base(base_name)
    run = read_targets()
    donor = CP / ("submission_%s_donor" % tag)
    if source == "selected":
        sel = list(csv.DictReader(io.open(CP / ("%s_selected.csv" % tag),
                                          encoding="utf-8")))
        picks = {}
        for r in sel:
            if r["name"] not in run:
                raise SystemExit("ABORT: %s is not in the run set" % r["name"])
            if r["tier"] == "gated":
                picks[r["name"]] = (pathlib.Path(r["pdb"]), r["sample"], r["ranking"])
        casualties = sorted(r["name"] for r in sel if r["tier"] != "gated")
    else:
        arch = CP / source.split(":", 1)[1]
        picks = {n: (arch / (n + ".pdb"), "archive", "") for n in sorted(run)}
        casualties = []
    for n, (p, _s, _r) in picks.items():
        if not p.is_file():
            raise SystemExit("ABORT: donor pose missing for %s: %s" % (n, p))
    fresh_dir(donor)
    for q in sorted(base.glob("*.pdb")):
        src = picks[q.stem][0] if q.stem in picks else q
        shutil.copyfile(src, donor / q.name)
    out = sorted(donor.glob("*.pdb"))
    assert len(out) == 400, "donor has %d files" % len(out)
    diff = sorted(p.stem for p in out if md5(p) != md5(base / p.name))
    print("donor %s: %d gated picks in place; differing from %s: %d"
          % (donor.name, len(picks), base_name, len(diff)))
    if source == "selected" and diff != sorted(picks):
        # a pick byte-identical to the shipped pose would be a no-op, which is
        # legitimate only if it is named
        print("  differing set != picks; picks identical to shipped: %s"
              % sorted(set(picks) - set(diff)))
    if casualties:
        print("  no gated sample (keep shipped): %d %s" % (len(casualties), casualties))
    with io.open(CP / ("submission_%s_donor_manifest.csv" % tag), "w",
                 encoding="utf-8", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["name", "source", "sample", "ranking", "md5_donor"])
        for n in sorted(picks):
            w.writerow([n, source, picks[n][1], picks[n][2], md5(donor / (n + ".pdb"))])
    return 0


# ------------------------------------------------------------------- core
def phase_core(tag: str) -> int:
    donor = "submission_%s_donor" % tag
    out = CP / ("crystal_core_%s_site0.csv" % donor)
    r = subprocess.run([str(PY), str(PROJECT / "scripts/crystal_core_check.py"),
                        "--sub", donor, "--coverage", COVERAGE, "--out", str(out)],
                       capture_output=True, text=True)
    print((r.stdout + r.stderr)[-900:])
    if r.returncode or not out.is_file():
        raise SystemExit("ABORT: crystal_core_check failed")
    return 0


# ------------------------------------------------------------------- swap
def phase_swap(tag: str, tier: str, out_name: str, zip_name: str,
               skip_gate: bool, no_package: bool, base_name: str) -> int:
    base = need_base(base_name)
    run = read_targets()
    donor_dir = CP / ("submission_%s_donor" % tag)
    ship = read_core(CP / ("crystal_core_%s_site0.csv" % base_name))
    don = read_core(CP / ("crystal_core_submission_%s_donor_site0.csv" % tag))
    man = {r["name"]: r for r in csv.DictReader(io.open(
        CP / ("submission_%s_donor_manifest.csv" % tag), encoding="utf-8"))}

    # one instrument: every compound that is NOT a donor pick is the same file in both
    # archives, so its reading must be identical
    same = [n for n in ship if n not in man]
    drift = [n for n in same if (ship[n]["status"], ship[n]["d_core"]) !=
             (don[n]["status"], don[n]["d_core"])]
    print("instrument self-check: %d non-donor compounds, %d readings differ"
          % (len(same), len(drift)))
    if drift:
        raise SystemExit("ABORT: the instrument reads identical files differently: %s"
                         % drift[:5])

    rows, fired = [], []
    for name in sorted(man):
        rs, rd = ship[name], don[name]
        row = {"name": name, "filed_tier": run[name]["tier"],
               "ship_status": rs["status"], "don_status": rd["status"],
               "ship_d_core": rs.get("d_core", ""), "don_d_core": rd.get("d_core", ""),
               "ship_frac": rs.get("frac_measured", ""),
               "don_frac": rd.get("frac_measured", ""),
               "template": rs["template"], "swap": 0, "why": ""}
        if rs["status"] != "ok" or rd["status"] != "ok":
            row["why"] = "unmeasurable (%s / %s)" % (rs["status"], rd["status"])
        elif rs["template"] != rd["template"]:
            raise SystemExit("ABORT: %s read against different templates (%s vs %s)"
                             % (name, rs["template"], rd["template"]))
        else:
            ds, dd = float(rs["d_core"]), float(rd["d_core"])
            fs, fd = float(rs["frac_measured"]), float(rd["frac_measured"])
            ct = "T1" if ds >= T1_CUT else ("T2" if ds >= T2_CUT else "")
            if ct != row["filed_tier"] and base_name == "submission_arb3":
                raise SystemExit("ABORT: %s reads tier %r but the prereg filed %r"
                                 % (name, ct, row["filed_tier"]))
            if ct != row["filed_tier"]:
                # on a later base a compound Group A already moved reads differently
                row["why"] = ("not a candidate on %s: shipped d_core %.2f A (tier %r, "
                              "filed %r)" % (base_name, ds, ct, row["filed_tier"]))
            elif fs < MIN_FRAC or fd < MIN_FRAC:
                row["why"] = "frac %.3f / %.3f < %.1f" % (fs, fd, MIN_FRAC)
            elif dd >= AGREE:
                row["why"] = "B2 pose does not agree with the analogue (%.2f A)" % dd
            else:
                row["why"] = "agrees (%.2f A)" % dd
                row["swap"] = 1
        rows.append(row)
        if row["swap"] and (tier == "T1T2" or row["filed_tier"] == tier):
            fired.append(name)

    print()
    print("%-22s %4s %8s %8s %6s %6s  %s" % ("compound", "tier", "shipped", "B2",
                                              "f_shp", "f_b2", "decision"))
    for r in rows:
        print("%-22s %4s %8s %8s %6s %6s  %s%s"
              % (r["name"], r["filed_tier"], r["ship_d_core"], r["don_d_core"],
                 r["ship_frac"], r["don_frac"],
                 "SWAP  " if r["name"] in fired else "keep  ", r["why"]))
    dec_csv = CP / ("%s_decisions.csv" % out_name)
    with io.open(dec_csv, "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    n_ag = sum(r["swap"] for r in rows)
    print("\nagreeing B2 poses: %d of %d decided; swapped in this payload (%s): %d"
          % (n_ag, len(rows), tier, len(fired)))
    print("-> %s" % dec_csv.name)
    if not fired:
        print("STOP: the rule fires on nothing -- no payload, nothing to send")
        return 2

    # --- assemble -------------------------------------------------------
    arch = CP / out_name
    fresh_dir(arch)
    for p in sorted(base.glob("*.pdb")):
        src = (donor_dir / p.name) if p.stem in fired else p
        shutil.copyfile(src, arch / p.name)
    out = sorted(arch.glob("*.pdb"))
    assert len(out) == 400, "archive has %d files" % len(out)
    diff = sorted(p.stem for p in out if md5(p) != md5(base / p.name))
    print("\ndiffering from %s: %d  == the swap set: %s"
          % (base_name, len(diff), diff == sorted(fired)))
    if diff != sorted(fired):
        print("STOP: change set is not the derived set: %s"
              % sorted(set(diff) ^ set(fired)))
        return 1
    print("d_cat re-read off the ASSEMBLED archive (cut %.2f A):" % DCAT_CUT)
    for n in sorted(fired):
        dc = d_cat(arch / (n + ".pdb"))
        ok = dc is not None and dc <= DCAT_CUT
        print("  %-22s %6.3f A%s" % (n, dc if dc is not None else -1,
                                     "" if ok else "  ** OUTSIDE **"))
        if not ok:
            print("STOP: %s outside d_cat" % n)
            return 1
    with io.open(CP / ("%s_manifest.csv" % out_name), "w", encoding="utf-8",
                 newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["name", "tier", "ship_d_core", "b2_d_core", "md5_before",
                    "md5_after", "sample", "ranking"])
        by = {r["name"]: r for r in rows}
        for n in sorted(fired):
            w.writerow([n, by[n]["filed_tier"], by[n]["ship_d_core"],
                        by[n]["don_d_core"], md5(base / (n + ".pdb")),
                        md5(arch / (n + ".pdb")), man[n]["sample"], man[n]["ranking"]])

    if skip_gate:
        print("\n--skip-gate: full-400 pb gate NOT run; archive is not cleared")
        return 0
    gate_csv = CP / ("pb_full400_%s.csv" % out_name)
    print("\nfull-400 pb18/pb22 re-gate ...")
    g = subprocess.run([str(PY), str(PROJECT / "scripts/stereo_gate.py"),
                        "--dir", str(arch), "--out", str(gate_csv)],
                       capture_output=True, text=True)
    grows = list(csv.DictReader(io.open(gate_csv, encoding="utf-8"))) \
        if gate_csv.is_file() else []
    if not grows:
        print("GATE ERROR: %s" % (g.stdout + g.stderr)[-600:])
        return 1
    p18 = sum(1 for r in grows if r["pb18"] == "1")
    p22 = sum(1 for r in grows if r["pb22"] == "1")
    print("  pb18 %d/%d   pb22 %d/%d" % (p18, len(grows), p22, len(grows)))
    bad = [r["name"] for r in grows if r["pb22"] != "1"]
    if bad:
        print("  FAILING pb22: %s" % ", ".join(bad))
    ok = len(grows) == 400 and p18 == 400 and p22 == 400
    print("\nSTOP RULES")
    print("  derived set == the filed rule   : True")
    print("  change set == swap set (md5)    : True")
    print("  swapped poses inside d_cat      : True")
    print("  full-400 pb18 == 400/400        : %s" % (p18 == 400 and len(grows) == 400))
    print("  full-400 pb22 == 400/400        : %s" % (p22 == 400 and len(grows) == 400))
    if not ok:
        print("  -> STOP, do not package")
        return 1
    if no_package:
        print("  -> gate cleared; --no-package: nothing packaged")
        return 0
    r = subprocess.run([str(PY), str(PROJECT / "scripts/package_submission.py"),
                        "--sub", out_name, "--zip", zip_name],
                       capture_output=True, text=True)
    print((r.stdout + r.stderr)[-700:])
    if r.returncode:
        print("  -> STOP, packaging failed")
        return 1
    z = CP / zip_name
    print("zip %s  md5 %s  %d bytes" % (z.name, md5(z), z.stat().st_size))
    print("content digest %s" % content_digest(arch))
    print("  -> CLEARED (packaged, NOT sent; a send needs the user's go-ahead)")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--phase", required=True,
                    choices=["select", "donor", "core", "swap"])
    ap.add_argument("--tag", default="pxb2")
    ap.add_argument("--base", default=BASE, choices=sorted(BASES),
                    help="the archive that is (or will be) live: arb3, arb4 (A kept), "
                         "arb3_poolD (D kept, A not) or arb4_poolD (both kept)")
    ap.add_argument("--root", default="")
    ap.add_argument("--source", default="selected",
                    help="selected | archive:<name under data/cofold_prod> (dry run)")
    ap.add_argument("--tier", default="T1", choices=["T1", "T1T2"])
    ap.add_argument("--out-name", default="submission_b2t1")
    ap.add_argument("--zip", default="openbind_bc1_b2t1.zip")
    ap.add_argument("--skip-gate", action="store_true")
    ap.add_argument("--no-package", action="store_true")
    ap.add_argument("--force", action="store_true")
    a = ap.parse_args()
    if a.phase == "select":
        if not a.root:
            raise SystemExit("--root is required for select")
        return phase_select(pathlib.Path(a.root), a.tag, a.force)
    if a.phase == "donor":
        return phase_donor(a.tag, a.source, a.base)
    if a.phase == "core":
        return phase_core(a.tag)
    return phase_swap(a.tag, a.tier, a.out_name, a.zip, a.skip_gate, a.no_package, a.base)


if __name__ == "__main__":
    raise SystemExit(main())
