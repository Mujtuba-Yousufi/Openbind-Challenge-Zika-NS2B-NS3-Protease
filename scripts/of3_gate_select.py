"""Gate and select the OpenBind-0 400 x 10 pool. Pre-registered in
`data/cofold_prod/PREREG_of3_400_selection.md`.

Rule, in this order and fixed before any number was computed:

  1. d_cat <= 11.83 A  -- ligand centroid to catalytic Ser OG, located by the
     GTSGSP motif and verified by residue name. A PROVEN zero: beyond this a
     pose cannot reach BiSyRMSD < 1.5 A (dcat_bound_slack.py).
  2. full PoseBusters pb22 (18-check `dock` verdict + the 4 identity checks
     against an ETKDG conformer of the input SMILES; the embedded conformer's
     own RMSD columns are excluded).
  3. tie-break: argmax `sample_ranking_score` among survivors.

Step 1 runs BEFORE step 2 deliberately: an off-site pose trivially passes
`minimum_distance_to_protein` (Finding 84), so PoseBusters-first is what
produced the 10 off-site poses in the Boltz-2 submission.

Three phases, because phase `pb` is hours and must be resumable:

  python scripts/of3_gate_select.py --phase dcat   --root <pool>
  python scripts/of3_gate_select.py --phase pb     --root <pool> [--limit N]
  python scripts/of3_gate_select.py --phase select --root <pool>
"""
from __future__ import annotations

import argparse
import collections
import csv
import json
import pathlib
import shutil
import sys
import tempfile
import time

import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from score_submission import (  # noqa: E402
    IDENTITY_CHECKS,
    PB_EXCLUDE_SUBSTR,
    ligand_mol,
    split_complex,
)
from site_audit_all400 import catalytic_atoms, load  # noqa: E402

RDLogger.DisableLog("rdApp.*")

PROJECT = pathlib.Path(__file__).resolve().parent.parent
OUT = PROJECT / "data/cofold_prod"
BLIND = PROJECT / "data/test_blinded.csv"

DCAT_CUT = 11.83          # A, proven bound (dcat_bound_slack.py)
# ⛔ These are set from --tag, which defaults to "of3" so existing invocations
# behave exactly as before. A second engine MUST pass its own tag: the of3_400_*
# files are the provenance of the scored 60.0 % entry, and a run that overwrote
# them would destroy the record of what was actually submitted.
DCAT_CSV = OUT / "of3_400_dcat.csv"
PB_CSV = OUT / "of3_400_pb.csv"
SEL_CSV = OUT / "of3_400_selected.csv"
SUB_DIR = OUT / "submission_of3"


def set_tag(tag: str) -> None:
    """`of3` keeps the existing of3_400_* names; any other tag gets plain
    <tag>_* names, because a count baked into a filename is a claim about the
    contents and a dry-run on 15 compounds must not be called `_400_`
    ([[printed-number-is-not-a-computed-number]])."""
    global DCAT_CSV, PB_CSV, SEL_CSV, SUB_DIR
    base = "of3_400" if tag == "of3" else tag
    DCAT_CSV = OUT / (base + "_dcat.csv")
    PB_CSV = OUT / (base + "_pb.csv")
    SEL_CSV = OUT / (base + "_selected.csv")
    SUB_DIR = OUT / ("submission_" + tag)


SMILES_SOURCE = "blinded"
N_SAMPLES = 10


def smiles_map() -> dict:
    """{compound: SMILES}. The bench source exists so the whole gate-and-select
    path can be dry-run on a reference-bearing pool before it is pointed at the
    400, where a mistake costs a submission slot."""
    if SMILES_SOURCE == "bench":
        return {r["entry"] + "_" + r["lig_code"]: r["smiles"]
                for r in csv.DictReader(
                    open(OUT / "bench150.csv", encoding="utf-8"))}
    return {r["Molecule_Name"]: r["SMILES"]
            for r in csv.DictReader(open(BLIND, encoding="utf-8"))}


def pool(root: pathlib.Path) -> dict:
    """{compound: [(sample_int, pdb_path, conf_path), ...]} sorted by sample."""
    out: dict = {}
    for d in sorted(p for p in root.iterdir() if p.is_dir()):
        got = []
        for pdb in d.rglob("*_model.pdb"):
            stem = pdb.name[: -len("_model.pdb")]
            if "_sample_" not in stem:
                continue
            s = int(stem.rsplit("_sample_", 1)[1])
            conf = pdb.with_name(stem + "_confidences_aggregated.json")
            got.append((s, pdb, conf if conf.is_file() else None))
        if got:
            out[d.name] = sorted(got)
    return out


# --------------------------------------------------------------- phase: dcat
def phase_dcat(root: pathlib.Path) -> int:
    want = set(smiles_map())
    cmpd = pool(root)
    if SMILES_SOURCE == "bench":
        # a bench dry-run is a SUBSET of bench150 by construction
        want &= set(cmpd)
    print(f"pool: {len(cmpd)} compounds, "
          f"{sum(len(v) for v in cmpd.values())} samples")
    missing = sorted(want - set(cmpd))
    extra = sorted(set(cmpd) - want)
    if missing or extra:
        print(f"ABORT: {len(missing)} missing, {len(extra)} extra; "
              f"e.g. {missing[:3]} {extra[:3]}", file=sys.stderr)
        return 1
    bad_n = {k: len(v) for k, v in cmpd.items() if len(v) != N_SAMPLES}
    if bad_n:
        print(f"WARN {len(bad_n)} compounds not at {N_SAMPLES} samples: "
              f"{sorted(bad_n.items())[:5]}", file=sys.stderr)

    rows, errs = [], []
    t0 = time.time()
    for i, (name, samples) in enumerate(sorted(cmpd.items()), 1):
        for s, pdb, conf in samples:
            rec = {"name": name, "sample": s, "pdb": str(pdb),
                   "n_lig": 0, "d_cat": "", "d_cat_min": "",
                   "ranking": "", "has_clash": "", "note": ""}
            try:
                lig, ca, bres = load(pdb)
                if lig.size == 0:
                    rec["note"] = "no LIG"
                    errs.append((name, s, rec["note"]))
                    rows.append(rec)
                    continue
                rec["n_lig"] = len(lig)
                cat, err = catalytic_atoms(bres)
                if cat is None:
                    rec["note"] = f"triad: {err}"
                    errs.append((name, s, rec["note"]))
                    rows.append(rec)
                    continue
                ser = cat["ser"][0]
                rec["d_cat"] = round(float(np.linalg.norm(lig.mean(0) - ser)), 3)
                rec["d_cat_min"] = round(
                    float(np.linalg.norm(lig - ser, axis=1).min()), 3)
            except Exception as exc:                       # noqa: BLE001
                rec["note"] = f"load failed: {type(exc).__name__}: {exc}"
                errs.append((name, s, rec["note"]))
            if conf is not None:
                try:
                    d = json.loads(conf.read_text(encoding="utf-8"))
                    rec["ranking"] = d.get(
                        "sample_ranking_score", d.get("ranking_score", ""))
                    rec["has_clash"] = d.get("has_clash", "")
                except (OSError, json.JSONDecodeError):
                    rec["note"] = (rec["note"] + "; " if rec["note"] else "") \
                        + "confidence unreadable"
            else:
                rec["note"] = (rec["note"] + "; " if rec["note"] else "") \
                    + "no confidence file"
            rows.append(rec)
        if i % 50 == 0:
            print(f"  {i}/{len(cmpd)} compounds, {time.time() - t0:.0f}s")

    with open(DCAT_CSV, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

    ok = [r for r in rows if r["d_cat"] != ""]
    passed = [r for r in ok if float(r["d_cat"]) <= DCAT_CUT]
    by = collections.defaultdict(list)
    for r in ok:
        by[r["name"]].append(float(r["d_cat"]) <= DCAT_CUT)
    none_pass = sorted(k for k, v in by.items() if not any(v))
    print()
    print(f"measurable        : {len(ok)}/{len(rows)}")
    print(f"d_cat <= {DCAT_CUT}   : {len(passed)}/{len(ok)} samples "
          f"= {100 * len(passed) / max(1, len(ok)):.1f}%")
    print(f"compounds with 0  : {len(none_pass)}  {none_pass[:8]}")
    if errs:
        print(f"errors            : {len(errs)}  {errs[:5]}")
    print(f"-> {DCAT_CSV.name}")
    return 0


# ----------------------------------------------------------------- phase: pb
def phase_pb(root: pathlib.Path, limit: int) -> int:
    from posebusters import PoseBusters

    smi = smiles_map()
    todo = [r for r in csv.DictReader(open(DCAT_CSV, encoding="utf-8"))
            if r["d_cat"] != "" and float(r["d_cat"]) <= DCAT_CUT]
    done = set()
    if PB_CSV.is_file():
        for r in csv.DictReader(open(PB_CSV, encoding="utf-8")):
            done.add((r["name"], r["sample"]))
    todo = [r for r in todo if (r["name"], r["sample"]) not in done]
    if limit:
        todo = todo[:limit]
    print(f"PoseBusters on {len(todo)} samples "
          f"({len(done)} already done)")
    if not todo:
        return 0

    buster = PoseBusters(config="dock", max_workers=0)
    buster_id = PoseBusters(config="redock", max_workers=0)
    fields = ["name", "sample", "pb18", "pb22", "id_ok", "note"]
    new = not PB_CSV.is_file()
    fh = open(PB_CSV, "a", newline="", encoding="utf-8")
    w = csv.DictWriter(fh, fieldnames=fields)
    if new:
        w.writeheader()

    t0 = time.time()
    with tempfile.TemporaryDirectory() as td:
        tmp = pathlib.Path(td)
        for i, r in enumerate(todo, 1):
            name, pdb = r["name"], pathlib.Path(r["pdb"])
            rec = {"name": name, "sample": r["sample"],
                   "pb18": 0, "pb22": 0, "id_ok": 0, "note": ""}
            try:
                prot_p, lig_p = split_complex(pdb, tmp)
                mol, err = ligand_mol(lig_p, smi[name])
                if mol is None:
                    rec["note"] = err or "ligand build failed"
                else:
                    row = buster.bust([mol], None, str(prot_p)).iloc[0].to_dict()
                    base = [k for k in row
                            if k not in IDENTITY_CHECKS
                            and PB_EXCLUDE_SUBSTR not in k.lower()]
                    bad = [k for k in base if not bool(row[k])]
                    rec["pb18"] = int(not bad)
                    if bad:
                        rec["note"] = "PB18: " + ",".join(bad)
                    ref = Chem.AddHs(Chem.MolFromSmiles(smi[name]))
                    if AllChem.EmbedMolecule(ref, randomSeed=0xC0FFEE) != 0:
                        rec["note"] += "; identity unavailable"
                    else:
                        ref = Chem.RemoveAllHs(ref)
                        idrow = buster_id.bust(
                            [mol], ref, str(prot_p)).iloc[0].to_dict()
                        present = [k for k in IDENTITY_CHECKS if k in idrow]
                        if len(present) != len(IDENTITY_CHECKS):
                            rec["note"] += "; identity checks absent"
                        else:
                            rec["id_ok"] = 1
                            idbad = [k for k in present if not bool(idrow[k])]
                            rec["pb22"] = int(not bad and not idbad)
                            if idbad:
                                rec["note"] += "; ID: " + ",".join(idbad)
            except Exception as exc:                       # noqa: BLE001
                rec["note"] = f"{type(exc).__name__}: {exc}"
            w.writerow(rec)
            if i % 25 == 0:
                fh.flush()
                el = time.time() - t0
                print(f"  {i}/{len(todo)}  {el:.0f}s  "
                      f"{el / i:.2f}s/pose  eta {(len(todo) - i) * el / i / 60:.0f}m")
    fh.close()
    print(f"-> {PB_CSV.name}")
    return 0


# ------------------------------------------------------------- phase: select
def phase_select(root: pathlib.Path) -> int:
    dc = list(csv.DictReader(open(DCAT_CSV, encoding="utf-8")))
    pb = {(r["name"], r["sample"]): r
          for r in csv.DictReader(open(PB_CSV, encoding="utf-8"))}
    by = collections.defaultdict(list)
    for r in dc:
        r["ok_dcat"] = r["d_cat"] != "" and float(r["d_cat"]) <= DCAT_CUT
        p = pb.get((r["name"], r["sample"]))
        r["ok_pb22"] = bool(p) and p["pb22"] == "1"
        r["ok_pb18"] = bool(p) and p["pb18"] == "1"
        r["pb_note"] = p["note"] if p else "not busted"
        by[r["name"]].append(r)

    def rank(r):
        try:
            return float(r["ranking"])
        except (TypeError, ValueError):
            return float("-inf")

    rows, tiers = [], collections.Counter()
    g3 = []
    for name, samples in sorted(by.items()):
        full = [r for r in samples if r["ok_dcat"] and r["ok_pb22"]]
        site = [r for r in samples if r["ok_dcat"]]
        if full:
            pick, tier = max(full, key=rank), "gated"
        elif site:
            pick, tier = max(site, key=rank), "pb22_casualty"
        else:
            pick, tier = max(samples, key=rank), "offsite_casualty"
        tiers[tier] += 1
        # G3: would a 5-sample run have had any fully-gated sample?
        if full:
            idx = sorted(int(r["sample"]) for r in full)
            if min(idx) > 5:
                g3.append((name, idx))
        rows.append({
            "name": name, "sample": pick["sample"], "tier": tier,
            "d_cat": pick["d_cat"], "ranking": pick["ranking"],
            "n_gated": len(full), "n_onsite": len(site),
            "n_samples": len(samples), "pdb": pick["pdb"],
            "note": "" if tier == "gated" else pick["pb_note"],
        })

    with open(SEL_CSV, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

    n = len(rows)
    meas = [r for r in dc if r["d_cat"] != ""]
    s_dcat = sum(1 for r in meas if r["ok_dcat"])
    busted = [r for r in dc if (r["name"], r["sample"]) in pb]
    s_pb22 = sum(1 for r in busted if r["ok_pb22"])
    s_pb18 = sum(1 for r in busted if r["ok_pb18"])
    print(f"compounds              : {n}")
    print(f"samples measurable     : {len(meas)}")
    print()
    print(f"G1 sample d_cat pass   : {s_dcat}/{len(meas)} "
          f"= {100 * s_dcat / max(1, len(meas)):.1f}%   (predicted >= 90%)")
    print(f"G1 offsite casualties  : {tiers['offsite_casualty']} "
          f"(predicted <= 15)")
    print(f"G2 pb22 casualties     : {tiers['pb22_casualty']} "
          f"(predicted <= 28, i.e. >= 93% clean)")
    print(f"G2 fully gated         : {tiers['gated']}/{n} "
          f"= {100 * tiers['gated'] / n:.1f}%")
    print(f"G3 gated only in 6-10  : {len(g3)} (predicted 10-60)")
    print()
    print(f"   busted samples      : {len(busted)}")
    print(f"   pb18 pass           : {s_pb18}/{len(busted)} "
          f"= {100 * s_pb18 / max(1, len(busted)):.1f}%")
    print(f"   pb22 pass           : {s_pb22}/{len(busted)} "
          f"= {100 * s_pb22 / max(1, len(busted)):.1f}%")
    if g3[:6]:
        print(f"   G3 examples         : {g3[:6]}")

    fails = collections.Counter()
    for r in busted:
        if not r["ok_pb22"] and r["pb_note"]:
            for part in r["pb_note"].replace("PB18:", "").replace("ID:", "").split(";"):
                for k in part.split(","):
                    k = k.strip()
                    if k:
                        fails[k] += 1
    print(f"   top failed checks   : {fails.most_common(6)}")

    SUB_DIR.mkdir(parents=True, exist_ok=True)
    for old in SUB_DIR.glob("*.pdb"):
        old.unlink()
    for r in rows:
        shutil.copyfile(r["pdb"], SUB_DIR / f"{r['name']}.pdb")
    print(f"\n-> {SEL_CSV.name} and {len(list(SUB_DIR.glob('*.pdb')))} "
          f"poses in {SUB_DIR.name}/")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--phase", required=True,
                    choices=["dcat", "pb", "select"])
    ap.add_argument("--root", required=True)
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--tag", default="of3",
                    help="names the output CSVs and submission dir; use a new "
                         "tag per engine so one run cannot clobber another's "
                         "provenance")
    ap.add_argument("--smiles-source", default="blinded",
                    choices=["blinded", "bench"],
                    help="bench = dry-run on a reference-bearing pool")
    ap.add_argument("--n-samples", type=int, default=10,
                    help="expected samples per compound; only a warning")
    ap.add_argument("--force", action="store_true",
                    help="allow phase dcat to overwrite an existing inventory")
    args = ap.parse_args()
    set_tag(args.tag)
    global SMILES_SOURCE, N_SAMPLES
    SMILES_SOURCE = args.smiles_source
    N_SAMPLES = args.n_samples
    root = pathlib.Path(args.root)
    if not root.is_dir():
        print(f"ABORT: {root} is not a directory", file=sys.stderr)
        return 1
    print(f"tag {args.tag}: {DCAT_CSV.name}, {PB_CSV.name}, "
          f"{SEL_CSV.name}, {SUB_DIR.name}/")
    if args.phase == "dcat" and DCAT_CSV.is_file() and not args.force:
        print(f"ABORT: {DCAT_CSV.name} exists. It is the provenance of a "
              f"previous run; pass --tag <new> for a different engine, or "
              f"--force to overwrite deliberately.", file=sys.stderr)
        return 1
    if args.phase == "dcat":
        return phase_dcat(root)
    if args.phase == "pb":
        return phase_pb(root, args.limit)
    return phase_select(root)


if __name__ == "__main__":
    sys.exit(main())
