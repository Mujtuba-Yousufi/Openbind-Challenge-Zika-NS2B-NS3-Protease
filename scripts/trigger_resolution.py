"""Group B's resolution gate: is the correction bigger than the method's noise?

PREREG_lower_trigger.md sec 2. This decides whether the 13 compounds in the
`2.0 <= d_core < 3.0 A` band get built for shipping AT ALL. It reads no `pb22`
and no score; it measures one continuous displacement.

THE QUESTION

A crystal transplant pins the mapped CORE to 0.008-0.055 A but its PERIPHERY is
an unconstrained embed. sec 8ar measured the consequence: `359` reached a 0.105 A
graft -- the best in that set -- and was still wrong where it mattered. So
before replacing a pose whose core is only 2.0-3.0 A off, ask how far the
method's own output wanders between builds. If the peripheral spread is as big
as the correction, the replacement is inside the noise.

[*] This is sec 8as's lesson run FORWARDS: match the method's step size to the
margin you are trying to close. And it is the sec 8am/sec 8an instrument -- a
continuous displacement, no threshold, no hit rate -- which is the sensitive one.

METHOD

Per candidate, build the transplant N times with different embedding seeds
(monkeypatching `transplant.RANDOM_SEED`, the module global `_pose_one` reads),
then measure median PAIRWISE RMSD between builds over the heavy atoms OUTSIDE
the mapped core.

[STOP][STOP] SYMMETRY. Comparing two poses of one molecule index-by-index
measures the RELABELLING, not a displacement -- it once read 1.05 A where the
truth was 0.22 A, a 5x overstatement. That bias would push this test toward
KILLING group B, so it is not a safe error. There is no superposition here (both
builds are already in our receptor's frame), so `CalcRMS` is not what we want
either. Instead every automorphism of the molecule is enumerated and the
MINIMUM peripheral RMSD over them is taken: symmetry-aware, no superposition,
and restricted to the atoms we care about.

[*] MECHANISM CHECK, read even if the primary kills the arm: the CORE spread is
reported in the same frame. The pin is supposed to hold the core to ~0.0x A. If
the core spread is also large, the apparatus is broken and the primary is
unreadable -- a negative would then be uninterpretable rather than bounded.

Usage:
  .venv/Scripts/python.exe scripts/trigger_resolution.py
"""
from __future__ import annotations

import argparse
import csv
import io
import itertools
import pathlib
import statistics
import sys

import numpy as np
from rdkit import Chem, RDLogger

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import crystal_core_check as CC  # noqa: E402
import mcs_pairing as MP  # noqa: E402
import series_reconstruct as SR  # noqa: E402
import transplant as tp  # noqa: E402
from build_template_library import apply_rt  # noqa: E402

RDLogger.DisableLog("rdApp.*")

PROJECT = pathlib.Path(__file__).resolve().parent.parent
CP = PROJECT / "data/cofold_prod"

N_BUILD = 8              # independent seeds per compound
MAX_AUTO = 2000          # cap on enumerated automorphisms
D_LO, D_HI = 2.0, 3.0    # the band, from the prereg
FRAC_MIN = 0.6

# the three kill-rule tiers, fixed in PREREG_lower_trigger.md sec 2
KILL = 2.0
PARTIAL = 1.0


def automorphisms(mol: Chem.Mol, cap: int = MAX_AUTO):
    """Every self-match of the molecule, as index permutations."""
    ms = mol.GetSubstructMatches(mol, uniquify=False, useChirality=True,
                                 maxMatches=cap)
    return [np.asarray(m, dtype=int) for m in ms] or [
        np.arange(mol.GetNumAtoms())]


def sym_rmsd(pa: np.ndarray, pb: np.ndarray, autos, sel: np.ndarray):
    """Min-over-automorphism RMSD on `sel` atoms. No superposition."""
    best = float("inf")
    for perm in autos:
        # perm[i] is the atom of the "pattern" (= mol) matching atom i
        d = pa[sel] - pb[perm[sel]]
        r = float(np.sqrt(np.mean(np.sum(d * d, axis=1))))
        if r < best:
            best = r
    return best


def candidates(core_csv: pathlib.Path, base: pathlib.Path,
               ref: pathlib.Path) -> list[tuple]:
    """The band, restricted to compounds no arm has replaced."""
    import hashlib

    def md5(p):
        h = hashlib.md5()
        h.update(p.read_bytes())
        return h.hexdigest()

    out = []
    for r in csv.DictReader(io.open(core_csv, encoding="utf-8")):
        if r["status"] != "ok" or not r["d_core"]:
            continue
        d, fr = float(r["d_core"]), float(r["mcs_frac"])
        if not (D_LO <= d < D_HI and fr >= FRAC_MIN):
            continue
        # [STOP] a transplanted compound reads d_core ~ 0 BY CONSTRUCTION; the
        # band can only be read on poses no arm has touched
        p = base / ("%s.pdb" % r["name"])
        if md5(p) != md5(ref / p.name):
            continue
        out.append((d, fr, r["name"], r["template"]))
    out.sort(reverse=True)
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--base", default="data/cofold_prod/submission_relief")
    ap.add_argument("--ref", default="data/cofold_prod/submission_186")
    ap.add_argument("--core-csv",
                    default="data/cofold_prod/crystal_core_submission_relief.csv")
    ap.add_argument("--out", default="data/cofold_prod/trigger_resolution.csv")
    ap.add_argument("--n", type=int, default=N_BUILD)
    a = ap.parse_args()

    base, ref = PROJECT / a.base, PROJECT / a.ref
    cand = candidates(PROJECT / a.core_csv, base, ref)
    print("band %.1f-%.1f A at frac >= %.1f, untreated: %d compounds"
          % (D_LO, D_HI, FRAC_MIN, len(cand)))
    assert len(cand) == 13, "candidate set drifted: %d %s" % (
        len(cand), [c[2][-3:] for c in cand])
    print("  " + ", ".join(c[2][-3:] for c in cand))
    print()

    smiles = SR.load_smiles()
    tmpl = CC.load_templates()
    seed0 = tp.RANDOM_SEED
    rows = []

    for d_core, fr, name, key in cand:
        rec = {"name": name, "donor": key, "d_core": round(d_core, 3),
               "frac": round(fr, 3), "n_ok": 0, "n_core": "",
               "n_periph": "", "s_periph": "", "s_core": "",
               "margin": "", "admit": 0, "note": ""}
        tm = tmpl.get(key)
        tpdb = CC.ALIGNED / ("%s.pdb" % key.split("_")[0])
        ours = base / ("%s.pdb" % name)
        if tm is None or not tpdb.is_file():
            rec["note"] = "missing_template"
            rows.append(rec)
            continue
        join = CC.join_frames(ours, tpdb)
        if join is None:
            rec["note"] = "fit_failed"
            rows.append(rec)
            continue
        R, t, _fit, _np, _m, _id = join
        donor = Chem.Mol(tm)
        conf = donor.GetConformer()
        P = apply_rt(conf.GetPositions(), R, t)
        for i in range(donor.GetNumAtoms()):
            conf.SetAtomPosition(i, [float(v) for v in P[i]])
        prot = tp.receptor_cloud(ours)

        # which query atoms are the CORE? take the pairing graft itself scores
        q0 = Chem.RemoveAllHs(Chem.MolFromSmiles(smiles[name]))
        det = MP.mcs_map_detail(q0, donor)
        if not det["pairs"]:
            rec["note"] = "no_mcs"
            rows.append(rec)
            continue

        builds = []
        for b in range(a.n):
            tp.RANDOM_SEED = seed0 + 100003 * (b + 1)
            try:
                g = tp.graft(smiles[name], donor, prot)
            except Exception as e:  # noqa: BLE001
                g = {"ok": False, "why": type(e).__name__}
            if g.get("ok"):
                builds.append(g)
        tp.RANDOM_SEED = seed0
        rec["n_ok"] = len(builds)
        if len(builds) < 2:
            rec["note"] = "fewer than 2 builds"
            print("  %-22s d_core %5.2f  builds %d/%d  -> SKIPPED: %s"
                  % (name, d_core, len(builds), a.n, rec["note"]), flush=True)
            rows.append(rec)
            continue

        mol0 = builds[0]["mol"]
        nat = mol0.GetNumAtoms()
        # core indices for the pairing each build actually used may differ by
        # tied rank, so take the union over the ranks seen: an atom that is core
        # in ANY chosen pairing is not peripheral evidence
        core_idx = set()
        for g in builds:
            rk = g.get("pairing_rank", 0)
            prs = det["tied"][rk] if 0 <= rk < len(det["tied"]) else det["pairs"]
            core_idx |= {qi for qi, _ti in prs}
        heavy = [i for i in range(nat) if mol0.GetAtomWithIdx(i).GetAtomicNum() > 1]
        sel_p = np.array([i for i in heavy if i not in core_idx], dtype=int)
        sel_c = np.array([i for i in heavy if i in core_idx], dtype=int)
        rec["n_core"], rec["n_periph"] = len(sel_c), len(sel_p)
        if sel_p.size == 0:
            rec["note"] = "no peripheral heavy atoms (frac 1.0)"
            print("  %-22s d_core %5.2f  builds %d/%d  core %2d periph  0"
                  "  -> rigid crystal placement, no embed freedom"
                  % (name, d_core, len(builds), a.n, len(sel_c)), flush=True)
            rows.append(rec)
            continue

        autos = automorphisms(mol0)
        pos = [g["mol"].GetConformer().GetPositions() for g in builds]
        dp, dc = [], []
        for i, j in itertools.combinations(range(len(pos)), 2):
            dp.append(sym_rmsd(pos[i], pos[j], autos, sel_p))
            if sel_c.size:
                dc.append(sym_rmsd(pos[i], pos[j], autos, sel_c))
        rec["s_periph"] = round(statistics.median(dp), 3)
        rec["s_core"] = round(statistics.median(dc), 3) if dc else ""
        rec["margin"] = round(d_core - rec["s_periph"], 3)
        rec["admit"] = int(rec["margin"] >= 1.0)
        print("  %-22s d_core %5.2f  builds %d/%d  core %2d periph %2d"
              "  s_periph %6.3f  s_core %6.3f  margin %+6.3f"
              % (name, d_core, len(builds), a.n, len(sel_c), len(sel_p),
                 rec["s_periph"],
                 (rec["s_core"] if rec["s_core"] != "" else float("nan")),
                 rec["margin"]), flush=True)
        rows.append(rec)

    out = PROJECT / a.out
    with io.open(out, "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print()
    print("-> %s" % out)

    got = [r for r in rows if r["s_periph"] != ""]
    if not got:
        print("no compound produced a spread -- the test did not run")
        return 1
    s_med = statistics.median(r["s_periph"] for r in got)
    c_med = statistics.median(r["s_core"] for r in got if r["s_core"] != "")
    print()
    print("MECHANISM CHECK (read first, per sec 6 of CLAUDE.md)")
    print("  median CORE spread      %.3f A   (the pin; expected ~0.0x)" % c_med)
    if c_med > 0.5:
        print("  [STOP] the core pin did NOT hold -- the primary is UNREADABLE,")
        print("     a negative here would be a botched apparatus, not a bound.")
    else:
        print("  OK: the pin engages, so the peripheral number is interpretable")
    print()
    print("PRIMARY")
    print("  median PERIPHERAL spread  %.3f A   over %d compounds" % (s_med, len(got)))
    print("  band correction magnitude %.1f-%.1f A" % (D_LO, D_HI))
    rich = [r for r in got if r["n_periph"] != "" and int(r["n_periph"]) >= 5]
    if rich:
        r_med = statistics.median(r["s_periph"] for r in rich)
        print("  [*] of which the INFORMATIVE subset (>= 5 peripheral heavy")
        print("      atoms, i.e. enough freedom for the spread to be real):")
        print("      n=%d, median %.3f A  [%s]"
              % (len(rich), r_med,
                 ", ".join("%s %.3f" % (r["name"][-3:], r["s_periph"])
                           for r in sorted(rich, key=lambda x: x["s_periph"]))))
        print("      [STOP] a ~0 spread over 1-4 peripheral atoms is near-")
        print("      automatic, not evidence of precision. The filed median is")
        print("      reported as filed; this subset is what carries information.")
    print()
    print("KILL RULE (filed in PREREG_lower_trigger.md sec 2, before this ran)")
    if s_med >= KILL:
        print("  s_med >= %.1f  ->  [STOP][STOP] GROUP B IS DEAD." % KILL)
        print("     The spread equals or exceeds the whole correction, so a")
        print("     replacement cannot be distinguished from a coin flip against")
        print("     poses already ~72%% likely to be hits. Do not build to ship.")
        verdict = "DEAD"
    elif s_med >= PARTIAL:
        adm = [r for r in got if r["admit"]]
        print("  %.1f <= s_med < %.1f  ->  PARTIAL." % (PARTIAL, KILL))
        print("     admit only d_core >= s_periph + 1.0: %d of %d survive%s"
              % (len(adm), len(got),
                 (" (" + ", ".join(r["name"][-3:] for r in adm) + ")") if adm else ""))
        verdict = "PARTIAL"
    else:
        print("  s_med < %.1f  ->  GROUP B PROCEEDS IN FULL." % PARTIAL)
        verdict = "FULL"
    print()
    print("VERDICT: %s" % verdict)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
