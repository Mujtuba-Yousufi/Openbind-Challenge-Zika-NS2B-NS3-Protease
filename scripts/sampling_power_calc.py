"""What effect size can the crystal instrument actually resolve on a SAMPLING knob?

⭐⭐⭐ Run this BEFORE spending GPU on a `gamma0` / `step_scale_eta` sweep, not
after. [[sample-size-does-not-buy-resolution]] is the rule being obeyed:
compute the power first, because a discordance rate caps the effect an
experiment can show, and n alone does not buy resolution.

THE DESIGN BEING COSTED

The gamma0 experiment would be paired: the same 400 compounds, two sampling
settings, one shipped pose each, scored by `d_core < 2.0 A` against an aligned
experimental crystal core. A paired comparison is read by **McNemar** on the
discordant pairs only -- compounds that are a hit under both settings, or a miss
under both, carry no information whatever the n.

So the resolution is set by **b + c**, the number of compounds a sampling change
flips across the threshold. This script measures that from poses already on
disk: Protenix **seed 42** (`pdb400`) vs **seed 101** (`pdb400s2`), one sample
each, which is exactly "same model, same inputs, different stochastic draw".

⚠️ **The known limitation, stated before the number is read.** A seed change is
a different draw from the *same* distribution; a `gamma0` change alters the
sampling regime itself. So seed discordance is a **reference bound, not an
equality** -- and most likely a *lower* bound on what a regime change produces.
More discordance means more power, so this calc is **conservative**: if it says
the effect is detectable, it is; if it says it is not, a regime change might
still clear it. Do not quote it as the gamma0 discordance.

⛔ `d_core` is a proxy, not `BiSyRMSD` -- it scores the shared MCS core against
a *different* molecule's crystal pose. Valid for a PAIRED relative read of two
settings; never read as an absolute score.

Usage:
  .venv/Scripts/python.exe scripts/sampling_power_calc.py
"""
from __future__ import annotations

import argparse
import csv
import io
import math
import pathlib
import sys

import numpy as np
from rdkit import Chem, RDLogger

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import crystal_core_check as CC  # noqa: E402
import mcs_pairing as MP  # noqa: E402
from build_template_library import apply_rt, read_complex  # noqa: E402
from pool_oracle_probe import same_frame_rt  # noqa: E402
from stereo_rebuild import split_lig  # noqa: E402

RDLogger.DisableLog("rdApp.*")
PROJECT = pathlib.Path(__file__).resolve().parent.parent
CP = PROJECT / "data/cofold_prod"
SEED42 = pathlib.Path("<WINHOME>/px_prod/pdb400")
SEED101 = pathlib.Path("<WINHOME>/px_prod/pdb400s2")
SAME_FIT_GATE = 1.5
FRAC_MIN = 0.6
HIT = 2.0


def binom_two_sided_p(b: int, n: int) -> float:
    """Exact two-sided sign test on b of n discordant pairs (no scipy here)."""
    if n == 0:
        return 1.0
    pmf = [math.comb(n, k) * 0.5 ** n for k in range(n + 1)]
    obs = pmf[b]
    return min(1.0, sum(p for p in pmf if p <= obs + 1e-15))


def min_detectable(n_disc: int, alpha: float = 0.05):
    """Smallest |b-c| over n_disc discordant pairs that reaches significance."""
    if n_disc == 0:
        return None
    for d in range(1, n_disc + 1):
        # b and c split as (n+d)/2, (n-d)/2
        if (n_disc + d) % 2:
            continue
        b = (n_disc + d) // 2
        if binom_two_sided_p(b, n_disc) <= alpha:
            return d
    return None


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--sample", type=int, default=0)
    ap.add_argument("--out", default="data/cofold_prod/sampling_power.csv")
    a = ap.parse_args()
    for d in (SEED42, SEED101):
        if not d.is_dir():
            print("STOP: pool missing at %s" % d)
            return 1

    smiles = {r["Molecule_Name"]: r["SMILES"] for r in csv.DictReader(
        io.open(PROJECT / "data/test_blinded.csv", encoding="utf-8"))}
    cov = {r["Molecule_Name"]: r for r in csv.DictReader(
        io.open(PROJECT / "data/template_coverage.csv", encoding="utf-8"))}
    tmpl = CC.load_templates()

    rows = []
    for i, name in enumerate(sorted(cov), 1):
        c = cov[name]
        entry = c["template_entries"].split(";")[0].strip()
        tm = tmpl.get("%s_%s" % (entry, c["best_template_lig"]))
        tpdb = CC.ALIGNED / ("%s.pdb" % entry)
        anchor = CP / "submission_186" / ("%s.pdb" % name)
        row = {"name": name, "status": ""}
        if tm is None or not tpdb.is_file() or not anchor.is_file():
            row["status"] = "missing_input"
            rows.append(row)
            continue
        join = CC.join_frames(anchor, tpdb)
        if join is None:
            row["status"] = "fit_failed"
            rows.append(row)
            continue
        R, t, _f, _n, _m, _i = join
        q = Chem.RemoveAllHs(Chem.MolFromSmiles(smiles[name]))
        ref, _ = split_lig(anchor, q)
        if ref is None:
            row["status"] = "anchor_unreadable"
            rows.append(row)
            continue
        tmoved = Chem.Mol(tm)
        cf = tmoved.GetConformer()
        P = apply_rt(cf.GetPositions(), R, t)
        for k in range(tmoved.GetNumAtoms()):
            cf.SetAtomPosition(k, [float(v) for v in P[k]])
        patt, n_mcs = MP.mcs_pattern(ref, tmoved)
        if patt is None or n_mcs < 6:
            row["status"] = "no_mcs"
            rows.append(row)
            continue
        cands, _meta = MP.correspondences(ref, tmoved, patt)
        B = tmoved.GetConformer().GetPositions()
        elem_ref = [at.GetAtomicNum() for at in ref.GetAtoms()]
        row.update(status="ok", frac=round(n_mcs / ref.GetNumAtoms(), 3))

        _s, dst_chains, _l = read_complex(anchor)

        def d_of(pool: pathlib.Path):
            p = pool / name / ("%s_sample_%d_model.pdb" % (name, a.sample))
            if not p.is_file():
                return None
            rt = same_frame_rt(p, dst_chains)
            if rt is None:
                return None
            Rp, tp, fr, _np = rt
            if fr > SAME_FIT_GATE:
                return None
            lig, _ = split_lig(p, q)
            if lig is None:
                return None
            if [at.GetAtomicNum() for at in lig.GetAtoms()] != elem_ref:
                return None
            lc = lig.GetConformer()
            Pp = apply_rt(lc.GetPositions(), Rp, tp)
            A = Pp
            return min(float(np.sqrt(((A[[x for x, _ in pr]]
                                      - B[[y for _, y in pr]]) ** 2)
                                     .sum(axis=1).mean())) for pr in cands)

        d42, d101 = d_of(SEED42), d_of(SEED101)
        row["d_seed42"] = None if d42 is None else round(d42, 3)
        row["d_seed101"] = None if d101 is None else round(d101, 3)
        if d42 is not None and d101 is not None:
            row["hit42"] = int(d42 < HIT)
            row["hit101"] = int(d101 < HIT)
            row["shift"] = round(abs(d42 - d101), 3)
        rows.append(row)
        if i % 100 == 0:
            print("  %d/%d" % (i, len(cov)))

    keys = ["name", "status", "frac", "d_seed42", "d_seed101", "hit42",
            "hit101", "shift"]
    with io.open(PROJECT / a.out, "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=keys, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)

    ok = [r for r in rows if r.get("hit42") is not None
          and r.get("frac", 0) >= FRAC_MIN]
    n = len(ok)
    print()
    print("PAIRED on %d compounds (frac >= %.1f), one sample per seed" % (n, FRAC_MIN))
    if n < 50:
        print("STOP: too few pairs")
        return 1
    both = sum(1 for r in ok if r["hit42"] and r["hit101"])
    neither = sum(1 for r in ok if not r["hit42"] and not r["hit101"])
    b = sum(1 for r in ok if r["hit42"] and not r["hit101"])
    cc = sum(1 for r in ok if not r["hit42"] and r["hit101"])
    print()
    print("McNemar table on the d_core < %.1f A threshold" % HIT)
    print("  hit under both settings   %3d   <- carries NO information" % both)
    print("  miss under both           %3d   <- carries NO information" % neither)
    print("  flips 42->miss (b)        %3d" % b)
    print("  flips 101->hit  (c)       %3d" % cc)
    nd = b + cc
    print("  DISCORDANT (b + c)        %3d  = %.1f %% of pairs"
          % (nd, 100 * nd / n))
    print("  observed |b-c| = %d, two-sided p = %.4f"
          % (abs(b - cc), binom_two_sided_p(max(b, cc), nd) if nd else 1.0))
    print()
    mde = min_detectable(nd)
    print("RESOLUTION OF THIS INSTRUMENT")
    if mde is None:
        print("  %d discordant pairs cannot reach p <= 0.05 at ANY split." % nd)
        print("  -> the paired design is BLIND to a sampling knob. Do not spend")
        print("     GPU on gamma0 expecting to read it here.")
    else:
        print("  smallest resolvable |b-c| at alpha=0.05 : %d of %d discordant"
              % (mde, nd))
        print("  => minimum detectable effect            : %.2f pp (%d of %d)"
              % (100.0 * mde / n, mde, n))
        print("  maximum POSSIBLE effect (all discordant one way): %.2f pp"
              % (100.0 * nd / n))
        print()
        print("  for reference, the gaps this project cares about:")
        print("    always-px vs consensus (measured)  = 10 compounds = 3.3 pp")
        print("    shipped vs cross-engine oracle     = 14 compounds = 4.7 pp")
        # ⛔⛔ Comparing the MDE to a target effect is NOT enough. When the MDE
        # approaches n_disc, the only detectable outcome is a near-perfect
        # sweep, so the test has essentially no power however small the MDE
        # looks in pp ([[sample-size-does-not-buy-resolution]]: a discordance
        # rate caps the effect it can show). Report that case explicitly --
        # an earlier version of this script called 2.67 pp "resolvable" and
        # would have sent someone to buy GPU for a test needing 8 of 8.
        if mde >= 0.9 * nd:
            print("  -> ⛔ UNDERPOWERED. Detection requires %d of %d discordant"
                  % (mde, nd))
            print("     pairs to move the SAME way -- a near-perfect sweep, which")
            print("     one contrary compound destroys. The knob is not readable")
            print("     here on a hit-rate test, whatever the pp figure says.")
            print("     ⭐ Measure a CONTINUOUS displacement instead: it needs no")
            print("     threshold and no McNemar, so it is far more sensitive.")
        elif 100.0 * mde / n <= 3.5:
            print("  -> the instrument CAN resolve effects of the size that")
            print("     matter here. A sweep is worth the GPU.")
        else:
            print("  -> the instrument resolves only effects LARGER than the")
            print("     gaps that matter. A sweep would likely come back")
            print("     ambiguous; treat that as a reason not to spend.")
    sh = sorted(r["shift"] for r in ok)
    print()
    print("  median |d_core| shift between seeds: %.3f A  (p90 %.3f)"
          % (sh[len(sh) // 2], sh[int(.9 * len(sh))]))
    print("-> %s" % (PROJECT / a.out))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
