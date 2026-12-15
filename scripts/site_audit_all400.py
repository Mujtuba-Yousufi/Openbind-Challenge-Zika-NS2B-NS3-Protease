"""Is each of the 400 submitted poses in the catalytic site? Two instruments.

Blinded data has no reference structure, so BiSyRMSD and lDDT-PLI are
unmeasurable. But two reference-free measures of *plausibility* exist, and the
first is much stronger than the consensus construction it grew out of.

## 1. d_cat -- distance to the catalytic serine (no superposition at all)

ZIKV NS2B-NS3 is a serine protease with the triad His51 / Asp75 / Ser135. In
these models the construct carries a GS tag so the numbering is offset by +1,
and the triad is located by MOTIF and verified by RESIDUE NAME, never by a
hard-coded number (the offset lesson). The triad is intact in the models:
Ser OG to His NE2 3.12 A, His ND1 to Asp OD2 2.60 A -- a textbook arrangement,
so the model really does build the active site.

Because this is measured inside each structure, it needs no superposition, no
common frame, and no other compound. It cannot be circular. An inhibitor of
this protease binds across the catalytic cleft, so a pose whose ligand sits
tens of Angstroms from Ser135 is not a binding pose, whatever PoseBusters says.

## 2. d_consensus -- leave-one-out agreement of the series

Superpose every model onto one reference by paired CA atoms, take ligand
centroids, and compare each compound against the median of the OTHERS that
pass the measurable gate. Leave-one-out matters: including a pose in the
consensus it is being judged against is self-confirming.

## What neither measures

Accuracy. A pose can sit on the catalytic serine, agree with the whole series,
and still be flipped, mis-rotated or off by 2 A -- which is exactly the band
the BiSyRMSD < 1.5 A gate cares about. These reject implausible poses; they
cannot confirm correct ones.

Usage:
  python scripts/site_audit_all400.py
"""
from __future__ import annotations

import csv
import pathlib
import statistics
import sys

import gemmi
import numpy as np

PROJECT = pathlib.Path(__file__).resolve().parent.parent
OUT = PROJECT / "data/cofold_prod"
SUB = OUT / "submission"

CAT_MOTIF = "GTSGSP"      # catalytic Ser is index 2 of this motif
CAT_MOTIF_OFFSET = 2
HIS_MOTIF = "FHTMWHVT"    # catalytic His is index 5 (the second H)
HIS_MOTIF_OFFSET = 5
SITE_CUT = 5.0            # A, consensus agreement cut used by the merge rule


def load(pdb: pathlib.Path):
    """(lig coords, {(chain,seqid): CA}, chain B residue list)."""
    st = gemmi.read_structure(str(pdb))
    st.remove_waters()
    st.remove_hydrogens()
    lig, ca, bres = [], {}, []
    for chain in st[0]:
        for res in chain:
            if res.name == "LIG":
                for a in res:
                    lig.append([a.pos.x, a.pos.y, a.pos.z])
                continue
            if chain.name == "B":
                bres.append(res)
            for a in res:
                if a.name == "CA":
                    ca[(chain.name, res.seqid.num)] = [
                        a.pos.x, a.pos.y, a.pos.z
                    ]
    return np.asarray(lig), ca, bres


def catalytic_atoms(bres):
    """Locate the triad by motif, verify by residue name. Returns (OG, NE2)."""
    seq = gemmi.one_letter_code([r.name for r in bres])
    out = {}
    for label, motif, off, want, aname in (
        ("ser", CAT_MOTIF, CAT_MOTIF_OFFSET, "SER", "OG"),
        ("his", HIS_MOTIF, HIS_MOTIF_OFFSET, "HIS", "NE2"),
    ):
        if motif not in seq:
            return None, f"motif {motif} absent"
        res = bres[seq.index(motif) + off]
        if res.name != want:
            return None, (f"{motif}+{off} is {res.name} {res.seqid.num}, "
                          f"expected {want}")
        pos = next((a for a in res if a.name == aname), None)
        if pos is None:
            return None, f"{want}{res.seqid.num} has no {aname}"
        out[label] = (
            np.array([pos.pos.x, pos.pos.y, pos.pos.z]), res.seqid.num
        )
    return out, None


def kabsch(P, Q):
    pc, qc = P.mean(0), Q.mean(0)
    H = (P - pc).T @ (Q - qc)
    U, _, Vt = np.linalg.svd(H)
    D = np.diag([1.0, 1.0, np.sign(np.linalg.det(Vt.T @ U.T))])
    R = Vt.T @ D @ U.T
    return R, qc - R @ pc


def main() -> int:
    sel = {
        r["name"]: r
        for r in csv.DictReader(open(OUT / "selected_poses.csv",
                                     encoding="utf-8"))
    }
    files = sorted(SUB.glob("*.pdb"))
    print(f"{len(files)} submitted poses")

    ref_lig, ref_ca, ref_bres = load(files[0])
    print(f"reference frame: {files[0].stem}, {len(ref_ca)} CA")

    rows = []
    cents = {}
    bad_tri = []
    for i, pdb in enumerate(files, 1):
        name = pdb.stem
        lig, ca, bres = load(pdb)
        cat, err = catalytic_atoms(bres)
        if cat is None:
            bad_tri.append((name, err))
            continue
        ser, ser_num = cat["ser"]
        his, his_num = cat["his"]
        c_local = lig.mean(0)
        d_cat = float(np.linalg.norm(c_local - ser))
        d_cat_min = float(np.linalg.norm(lig - ser, axis=1).min())
        d_his_min = float(np.linalg.norm(lig - his, axis=1).min())

        keys = sorted(set(ca) & set(ref_ca))
        R, t = kabsch(
            np.asarray([ca[k] for k in keys]),
            np.asarray([ref_ca[k] for k in keys]),
        )
        cents[name] = ((R @ lig.T).T + t).mean(0)

        rows.append({
            "name": name,
            "source": sel[name].get("source", "template-free"),
            "pb18": int(sel[name]["pb18"]),
            "pb22": int(sel[name]["pb22"]),
            "confidence": float(sel[name]["confidence"]),
            "ser_num": ser_num,
            "his_num": his_num,
            "d_cat": round(d_cat, 2),
            "d_cat_min": round(d_cat_min, 2),
            "d_his_min": round(d_his_min, 2),
            "n_lig_heavy": len(lig),
        })
        if i % 100 == 0:
            print(f"  {i}/{len(files)}", flush=True)

    if bad_tri:
        print(f"\nTRIAD NOT LOCATED in {len(bad_tri)}: {bad_tri[:5]}",
              file=sys.stderr)
        return 1
    nums = {(r["ser_num"], r["his_num"]) for r in rows}
    print(f"triad located identically in all {len(rows)}: "
          f"Ser/His seqid {sorted(nums)}")
    if len(nums) != 1:
        print("ABORT: triad numbering is not consistent", file=sys.stderr)
        return 1

    # leave-one-out consensus from the pb18 passers
    passers = [r["name"] for r in rows if r["pb18"]]
    P = np.asarray([cents[n] for n in passers])
    for r in rows:
        if r["pb18"]:
            mask = [n != r["name"] for n in passers]
            med = np.median(P[mask], axis=0)
        else:
            med = np.median(P, axis=0)
        r["d_consensus"] = round(
            float(np.linalg.norm(cents[r["name"]] - med)), 2
        )

    path = OUT / "site_audit_all400.csv"
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    dc = [r["d_cat"] for r in rows]
    print("")
    print("INSTRUMENT 1 -- ligand centroid to catalytic Ser OG "
          "(no superposition)")
    qs = statistics.quantiles(dc, n=20)
    print(f"  min {min(dc):.1f}  5th {qs[0]:.1f}  median "
          f"{statistics.median(dc):.1f}  95th {qs[18]:.1f}  "
          f"max {max(dc):.1f} A")
    for lo, hi, lab in ((0, 8, "<= 8 A   (across the catalytic cleft)"),
                        (8, 12, "8-12 A   (periphery)"),
                        (12, 20, "12-20 A  (off-site)"),
                        (20, 1e9, "> 20 A   (different site entirely)")):
        n = sum(1 for x in dc if lo <= x < hi)
        print(f"  {lab:38s} {n:4d}  {100 * n / len(dc):5.1f}%")
    contact = sum(1 for r in rows if r["d_cat_min"] <= 4.5)
    print(f"  ligand within 4.5 A of Ser OG: {contact}/{len(rows)} "
          f"({100 * contact / len(rows):.1f}%)")
    hcontact = sum(1 for r in rows if r["d_his_min"] <= 4.5)
    print(f"  ligand within 4.5 A of His NE2: {hcontact}/{len(rows)} "
          f"({100 * hcontact / len(rows):.1f}%)")

    dk = [r["d_consensus"] for r in rows]
    print("")
    print("INSTRUMENT 2 -- leave-one-out consensus of the pb18 passers")
    print(f"  min {min(dk):.1f}  median {statistics.median(dk):.1f}  "
          f"max {max(dk):.1f} A;  within {SITE_CUT:.0f} A: "
          f"{sum(1 for x in dk if x <= SITE_CUT)}/{len(dk)}")

    print("")
    print("THE NUMBER THAT MATTERS: poses that PASS the gate but are "
          "implausible")
    gated = [r for r in rows if r["pb18"]]
    off = [r for r in gated if r["d_cat"] > 12]
    print(f"  pb18 passers            : {len(gated)}")
    print(f"  of those, d_cat > 12 A  : {len(off)}  "
          f"({100 * len(off) / len(gated):.1f}%)")
    print(f"  so the measurable gate overstates by at least "
          f"{100 * len(off) / len(rows):.1f} pp of the 400")
    for r in sorted(off, key=lambda r: -r["d_cat"])[:12]:
        print(f"    {r['name']}  d_cat {r['d_cat']:6.1f} A  "
              f"consensus {r['d_consensus']:6.1f} A  "
              f"conf {r['confidence']:.3f}  {r['source']}")

    print("")
    print("does Boltz confidence know? (d_cat vs confidence)")
    good = [r["confidence"] for r in rows if r["d_cat"] <= 12]
    bad = [r["confidence"] for r in rows if r["d_cat"] > 12]
    if bad:
        print(f"  in-site  n={len(good):3d} confidence median "
              f"{statistics.median(good):.3f}")
        print(f"  off-site n={len(bad):3d} confidence median "
              f"{statistics.median(bad):.3f}")
        thresh = sorted(good)[0]
        caught = sum(1 for c in bad if c < thresh)
        print(f"  lowest in-site confidence is {thresh:.3f}; off-site poses "
              f"below it: {caught}/{len(bad)}")

    print("")
    print("by pose provenance:")
    for src in sorted({r["source"] for r in rows}):
        g = [r for r in rows if r["source"] == src]
        o = sum(1 for r in g if r["d_cat"] > 12)
        print(f"  {src:15s} n={len(g):3d}  off-site {o:3d}  "
              f"median d_cat {statistics.median([r['d_cat'] for r in g]):.1f} A")

    print("")
    print(f"table: {path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
