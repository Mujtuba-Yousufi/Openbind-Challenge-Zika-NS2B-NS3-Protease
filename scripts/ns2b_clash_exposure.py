"""PREREG3 M3: how much could the NS3-only PoseBusters gate be inflated?

The NaN band forces an NS3-only submission (PLAN.md 7c; PREREG3 section 2,
Option D). PoseBusters then sees only NS3, so a candidate pose that drove into
NS2B would not be caught by `minimum_distance_to_protein`. That is faithful to
what an NS3-only submission is actually scored on, and it is identical across
every arm of a paired comparison -- but leaving it unmeasured would mean
discovering it afterwards, which PREREG3 exists to prevent.

So: for every candidate, the minimum ligand-heavy-atom to NS2B-heavy-atom
distance, taken from the UNSTRIPPED prediction (which still carries its
template's NS2B), and the count below PoseBusters' own threshold. PoseBusters
flags `minimum_distance_to_protein` below ~0.75x the vdW radius sum, which is
~2.55 A for carbon-carbon.

This measurement carries NO decision. It does not move the primary.

Usage:
  python ns2b_clash_exposure.py --pred-dir data/rerank/band/run/preds \
      --out data/rerank/band/run/ns2b_exposure.csv
"""
from __future__ import annotations

import argparse
import csv
import pathlib

import gemmi
import numpy as np

# PoseBusters' minimum_distance_to_protein fires below ~0.75 * (vdW_i + vdW_j);
# for C-C (1.70 + 1.70) that is 2.55 A. PLAN.md 7f Finding 12 measured the same
# threshold from the other side: the transplant's CLASH_CUT of 2.4 A was looser
# than this and that is what produced its PoseBusters failures.
PB_CLASH = 2.55
NS2B_MAX_LEN = 90
LIG_NAME = "LIG"


def split(pdb: pathlib.Path):
    st = gemmi.read_structure(str(pdb))
    st.remove_hydrogens()
    st.setup_entities()
    model = st[0]
    prot, lig = [], None
    for ch in model:
        names = {res.name for res in ch}
        if names == {LIG_NAME}:
            lig = np.array([[a.pos.x, a.pos.y, a.pos.z]
                            for res in ch for a in res])
        else:
            prot.append((len(ch), ch.name))
    if lig is None or not prot:
        return None, None
    prot.sort(reverse=True)
    # NS3 is the longest protein chain; everything else is NS2B (asserted by
    # length, never by name -- see strip_to_ns3.py).
    ns2b = []
    for l, n in prot[1:]:
        if l > NS2B_MAX_LEN:
            return None, None
        for res in model[n]:
            for a in res:
                ns2b.append([a.pos.x, a.pos.y, a.pos.z])
    return lig, (np.array(ns2b) if ns2b else None)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--pred-dir", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    pdir = pathlib.Path(args.pred_dir).resolve()
    rows = []
    for p in sorted(pdir.glob("*.pdb")):
        lig, ns2b = split(p)
        if lig is None or ns2b is None:
            rows.append({"cand_id": p.stem, "min_lig_ns2b": ""})
            continue
        d = float(np.sqrt(((lig[:, None, :] - ns2b[None, :, :]) ** 2)
                          .sum(-1)).min())
        rows.append({"cand_id": p.stem, "min_lig_ns2b": round(d, 3)})

    with open(args.out, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=["cand_id", "min_lig_ns2b"])
        w.writeheader()
        w.writerows(rows)

    d = np.array([r["min_lig_ns2b"] for r in rows
                  if r["min_lig_ns2b"] != ""], float)
    n_bad = int((d < PB_CLASH).sum())
    print(f"candidates measured: {len(d)}/{len(rows)}")
    print(f"min ligand-NS2B distance: min {d.min():.2f}  "
          f"5th {np.percentile(d, 5):.2f}  median {np.median(d):.2f}  "
          f"max {d.max():.2f} A")
    print(f"below PoseBusters' clash threshold ({PB_CLASH} A): "
          f"{n_bad}/{len(d)} = {100 * n_bad / len(d):.1f} %")
    print("  -> that fraction of candidates would have failed "
          "minimum_distance_to_protein")
    print("     against the two-chain receptor and does not against the "
          "NS3-only one.")
    print("PREREG3 M3: this measurement carries no decision and does not move "
          "the primary.")
    print(f"wrote {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
