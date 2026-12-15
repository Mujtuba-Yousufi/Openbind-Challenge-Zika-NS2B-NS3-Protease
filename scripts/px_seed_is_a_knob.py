"""Why Stage 1 stopped: decompose the merged pool's spread into within- and
cross-seed parts.

The Stage 1 stop rule fired on an aggregate (merged single-cluster 89.5 % vs an
85 % threshold), which says the knob did not engage but not whether the SEED is
the inert thing. Two different worlds give that same aggregate:

  * the seed moves the pose, but every compound's two seeds land in one basin
    anyway -- then a third seed is also unlikely to help;
  * the seed barely moves the pose at all -- then no number of seeds helps,
    because the sampling is conditioned, not stochastic, on this target.

These are told apart by comparing the WITHIN-seed pairwise spread with the
CROSS-seed spread, per compound, in the same superposed frame:

  cross / within ~ 1    the seed is inert: a second seed is a redraw of the
                        first, so the whole multi-seed line is closed
  cross / within >> 1   the seed does displace poses; the pools merely happen
                        to stay inside one basin

⛔ This measures the MECHANISM of a null that is already filed. It is not a
re-test of the stop rule and cannot reopen it: no pose is selected, nothing is
written to a submission, and the rule was evaluated before this ran.

Usage:
  python scripts/px_seed_is_a_knob.py \
      --pool-a <WINHOME>/px_prod/pdb400 --pool-b <WINHOME>/px_prod/pdb400s2 \
      --out data/cofold_prod/multiseed_knob.csv
"""
from __future__ import annotations

import argparse
import csv
import io
import pathlib
import statistics
import sys

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from px_multiseed_select import pool_geometry, samples  # noqa: E402


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--pool-a", required=True)
    ap.add_argument("--pool-b", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    PA, PB = pathlib.Path(a.pool_a), pathlib.Path(a.pool_b)
    names = sorted(d.name for d in PA.iterdir()
                   if d.is_dir() and (PB / d.name).is_dir())
    assert len(names) == 400, "expected 400 shared queries, got %d" % len(names)

    rows = []
    for name in names:
        pa, pb = samples(PA, name), samples(PB, name)
        # One frame for the whole merged pool: pool_geometry superposes every
        # member onto paths[0], so the block structure of D is meaningful.
        keep, D = pool_geometry(list(pa) + list(pb))
        na = sum(1 for p in keep if p in set(pa))
        if na < 2 or len(keep) - na < 2:
            continue
        w = [D[i, j] for i in range(na) for j in range(i + 1, na)]
        w += [D[i, j] for i in range(na, len(keep))
              for j in range(i + 1, len(keep))]
        x = [D[i, j] for i in range(na) for j in range(na, len(keep))]
        rows.append({"name": name,
                     "n_a": na, "n_b": len(keep) - na,
                     "within_median": round(float(statistics.median(w)), 4),
                     "cross_median": round(float(statistics.median(x)), 4),
                     "ratio": round(float(statistics.median(x)
                                          / max(statistics.median(w), 1e-9)), 3)})

    with io.open(a.out, "w", encoding="utf-8", newline="") as fh:
        wr = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        wr.writeheader()
        wr.writerows(rows)

    wm = [r["within_median"] for r in rows]
    xm = [r["cross_median"] for r in rows]
    rt = [r["ratio"] for r in rows]
    print("compounds with both seeds usable: %d" % len(rows))
    print("within-seed  median %.3f A   p90 %.3f" %
          (statistics.median(wm), sorted(wm)[int(0.9 * len(wm))]))
    print("cross-seed   median %.3f A   p90 %.3f" %
          (statistics.median(xm), sorted(xm)[int(0.9 * len(xm))]))
    print("ratio cross/within  median %.2f   p10 %.2f  p90 %.2f" %
          (statistics.median(rt), sorted(rt)[int(0.1 * len(rt))],
           sorted(rt)[int(0.9 * len(rt))]))
    n_big = sum(1 for r in rows if r["cross_median"] >= 2.0)
    print("compounds whose two seeds disagree by >= 2.0 A (median): %d of %d"
          % (n_big, len(rows)))
    print("-> %s" % a.out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
