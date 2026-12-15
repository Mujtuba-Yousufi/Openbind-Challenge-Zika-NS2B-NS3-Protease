"""Why does the contact-profile score fail within a query?

`cfp` correlates with pose error when pooled across molecules (rho -0.33) but
is worthless within a query (mean rho +0.000, correct sign in 5/12 -- chance).
Two candidate explanations, and they imply different fixes:

  A. RECEPTOR CONFOUND. Each candidate ships a different template's receptor, so
     part of cfp's variation is side-chain differences rather than the ligand
     moving. Test: recompute cfp against ONE fixed reference receptor. If the
     within-query signal appears, the score is sound and the harness was noisy.

  B. INSENSITIVE PROFILE. The pocket is small and every candidate touches the
     same 8 residues, so a 5 A whole-body shift barely changes the min-distance
     vector. Test: compare the within-query spread of each profile element
     against the ensemble's own IQR. If the spread is far smaller, there is
     nothing for the score to read and no fix to the harness helps.

These are distinguishable, so the answer is a fact rather than a preference.
"""
from __future__ import annotations

import argparse
import csv
import pathlib
import sys

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from evaluate_rerank import spearman  # noqa: E402
from rerank_consistency import (CANON_POCKET, cfp_score, contact_profile,  # noqa: E402
                                load_field, read_complex, to_reference_frame)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--npz", required=True)
    ap.add_argument("--library-csv", required=True)
    ap.add_argument("--sdf", required=True)
    ap.add_argument("--aligned-dir", required=True)
    ap.add_argument("--pred-dir", required=True)
    ap.add_argument("--candidates", required=True)
    ap.add_argument("--truth", required=True)
    ap.add_argument("--reference", default="6KK4")
    args = ap.parse_args()

    field, _gen = load_field(args.npz, args.library_csv, args.sdf)
    adir = pathlib.Path(args.aligned_dir)
    _l, _c, ref_rec, ref_cas = read_complex(adir / f"{args.reference}.pdb")

    profs = []
    for e in field:
        p = adir / f"{e}.pdb"
        if not p.exists():
            continue
        lig, _lc, rec, _ca = read_complex(p)
        if len(lig):
            profs.append(contact_profile(lig, rec))
    P = np.array(profs)
    with np.errstate(all="ignore"):
        med = np.nanmedian(P, axis=0)
        iqr = (np.nanpercentile(P, 75, axis=0)
               - np.nanpercentile(P, 25, axis=0))

    truth = {r["Molecule_Name"]: r for r in
             csv.DictReader(open(args.truth, encoding="utf-8"))}
    cands = [c for c in csv.DictReader(open(args.candidates, encoding="utf-8"))
             if c["status"] == "ok"]

    per_q: dict[str, list] = {}
    for c in cands:
        cid = c["cand_id"]
        t = truth.get(cid)
        if not t or t["evaluable"] != "True":
            continue
        pdb = pathlib.Path(args.pred_dir) / f"{cid}.pdb"
        if not pdb.exists():
            continue
        lig, _lc, rec, cas = read_complex(pdb)
        R, tt, frmsd, _n = to_reference_frame(cas, ref_cas)
        if R is None or frmsd > 1.0:
            continue
        lig = (R @ lig.T).T + tt
        rec = {k: (R @ v.T).T + tt for k, v in rec.items()}
        per_q.setdefault(c["entry"], []).append({
            "cid": cid,
            "rmsd": float(t["BiSyRMSD"]),
            # as shipped: the candidate's own template receptor
            "prof_own": contact_profile(lig, rec),
            # confound control: ONE fixed receptor for every candidate
            "prof_ref": contact_profile(lig, ref_rec),
        })

    qs = [q for q in per_q if len(per_q[q]) >= 3]
    print(f"queries with >= 3 evaluable candidates: {len(qs)}")

    print("\n=== A. receptor confound? cfp against own vs one fixed receptor ===")
    for tag in ("prof_own", "prof_ref"):
        rr = []
        for q in qs:
            v = [cfp_score(r[tag], med, iqr) for r in per_q[q]]
            rr.append(spearman(v, [r["rmsd"] for r in per_q[q]]))
        rr = [v for v in rr if not np.isnan(v)]
        lab = ("candidate's own template receptor (as shipped)"
               if tag == "prof_own" else f"fixed {args.reference} receptor")
        print(f"  {lab:<48} mean rho {np.mean(rr):+.3f}, "
              f"correct sign {sum(1 for v in rr if v < 0)}/{len(rr)}")

    print("\n=== B. is the profile sensitive to the pose at all? ===")
    print(f"{'residue':>8} {'within-query SD':>16} {'ensemble IQR':>13} "
          f"{'ratio':>7}")
    for i, k in enumerate(CANON_POCKET):
        sds = []
        for q in qs:
            v = np.array([r["prof_ref"][i] for r in per_q[q]], float)
            v = v[~np.isnan(v)]
            if len(v) >= 3:
                sds.append(v.std(ddof=1))
        if not sds:
            continue
        sd = float(np.median(sds))
        print(f"{k:>8} {sd:>16.2f} {iqr[i]:>13.2f} {sd / iqr[i]:>7.2f}")
    print("  ratio >> 1 means candidates move a lot relative to what the "
          "ensemble pins down, so the profile IS sensitive and B is refuted.")

    print("\n=== how far do the candidates actually move? ===")
    cm = [np.linalg.norm(np.nanmax([r["prof_ref"] for r in per_q[q]], axis=0)
                         - np.nanmin([r["prof_ref"] for r in per_q[q]], axis=0))
          for q in qs]
    rs = [max(r["rmsd"] for r in per_q[q]) - min(r["rmsd"] for r in per_q[q])
          for q in qs]
    print(f"  profile range per query (L2 over residues): "
          f"median {np.median(cm):.2f} A")
    print(f"  BiSyRMSD range per query: median {np.median(rs):.2f} A")
    print(f"  Spearman(profile range, BiSyRMSD range) = "
          f"{spearman(cm, rs):+.3f}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
