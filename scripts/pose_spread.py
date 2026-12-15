"""How much do the 10 of3-ob diffusion samples of one compound actually differ?

This is the precondition for ANY selector. A selector can only recover a pose
that exists in the pool, so if the 10 samples of a compound are near-identical
the selection line is dead by geometry and needs no reference, no oracle and no
p-value. Run this before spending anything on a selector.

Reference-free: it compares our own samples to each other.

Method, per compound:
  1. parse the 10 sample PDBs; assert the LIG heavy-atom NAME LIST is identical
     across all 10 (atom order is what makes a direct RMSD meaningful at all);
  2. superpose each sample onto sample 1 over protein CA atoms (Kabsch), because
     diffusion samples carry an arbitrary global frame;
  3. report the ligand heavy-atom RMSD of every pair.

Output: data/cofold_prod/of3_400_spread.csv, one row per compound.
"""
from __future__ import annotations

import argparse
import csv
import pathlib
import statistics
import sys

import numpy as np

PROJECT = pathlib.Path(__file__).resolve().parent.parent
DCAT = PROJECT / "data/cofold_prod/of3_400_dcat.csv"
OUT = PROJECT / "data/cofold_prod/of3_400_spread.csv"

# ⭐ The engine is a parameter, not a copy of this file: Protenix pools are read
# by the SAME clustering code as of3-ob's, so the multi-cluster fractions that
# pre-registered prediction P1 compares are produced by one instrument
# ([[comparison-needs-one-instrument]]).


def parse(path: pathlib.Path):
    """Return (CA coords Nx3, lig names list, lig coords Mx3)."""
    ca, lig_n, lig_c = [], [], []
    with open(path) as fh:
        for ln in fh:
            if not ln.startswith(("ATOM", "HETATM")):
                continue
            name = ln[12:16].strip()
            resn = ln[17:20].strip()
            elem = ln[76:78].strip() or name[:1]
            xyz = (float(ln[30:38]), float(ln[38:46]), float(ln[46:54]))
            if resn == "LIG":
                if elem.upper() == "H":
                    continue
                lig_n.append(name)
                lig_c.append(xyz)
            elif name == "CA":
                ca.append(xyz)
    return (np.array(ca, dtype=np.float64),
            lig_n,
            np.array(lig_c, dtype=np.float64))


def kabsch(mob: np.ndarray, ref: np.ndarray):
    """Rotation+translation taking mob onto ref."""
    cm, cr = mob.mean(0), ref.mean(0)
    h = (mob - cm).T @ (ref - cr)
    u, _, vt = np.linalg.svd(h)
    d = np.sign(np.linalg.det(vt.T @ u.T))
    rot = vt.T @ np.diag([1.0, 1.0, d]) @ u.T
    return rot, cr - rot @ cm


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dcat", default=str(DCAT),
                    help="pose inventory CSV with name/sample/pdb columns")
    ap.add_argument("--out", default=str(OUT))
    ap.add_argument("--label", default="of3-ob")
    a = ap.parse_args()
    dcat_path, out_path = pathlib.Path(a.dcat), pathlib.Path(a.out)
    if not dcat_path.exists():
        print("ABORT: no pose inventory " + str(dcat_path), file=sys.stderr)
        return 1
    print("engine: " + a.label + "   inventory: " + dcat_path.name)

    pool: dict[str, list[tuple[int, pathlib.Path]]] = {}
    for r in csv.DictReader(open(dcat_path)):
        pool.setdefault(r["name"], []).append(
            (int(r["sample"]), pathlib.Path(r["pdb"])))
    for v in pool.values():
        v.sort()
    print(f"{len(pool)} compounds, "
          f"{sum(len(v) for v in pool.values())} poses")

    rows, skipped = [], []
    for ci, (name, samples) in enumerate(sorted(pool.items()), 1):
        parsed = []
        for s, p in samples:
            if not p.exists():
                skipped.append((name, s, "missing"))
                continue
            parsed.append((s,) + parse(p))
        if len(parsed) < 2:
            skipped.append((name, 0, "fewer than 2 poses"))
            continue

        names0 = parsed[0][2]
        if any(q[2] != names0 for q in parsed):
            skipped.append((name, 0, "LIG atom name list differs"))
            continue
        nca0 = len(parsed[0][1])
        if any(len(q[1]) != nca0 for q in parsed):
            skipped.append((name, 0, "CA count differs"))
            continue

        ref_ca, ref_lig = parsed[0][1], parsed[0][3]
        aligned = [ref_lig]
        for _, ca, _, lig in parsed[1:]:
            rot, tr = kabsch(ca, ref_ca)
            aligned.append((rot @ lig.T).T + tr)

        pair, cen = [], []
        for i in range(len(aligned)):
            for j in range(i + 1, len(aligned)):
                d = aligned[i] - aligned[j]
                pair.append(float(np.sqrt((d * d).sum(1).mean())))
                cen.append(float(np.linalg.norm(
                    aligned[i].mean(0) - aligned[j].mean(0))))
        # spread about the pool centroid, a single-number summary
        stack = np.stack(aligned)
        mean_pose = stack.mean(0)
        disp = [float(np.sqrt(((a - mean_pose) ** 2).sum(1).mean()))
                for a in stack]

        # Single-linkage clusters. At 3.0 A the clusters are MUTUALLY
        # EXCLUSIVE answers: two poses more than 3.0 A apart cannot both lie
        # within 1.5 A of the same truth, so a compound with >= 2 clusters at
        # 3.0 A is one where selection decides between incompatible answers.
        # That count is the hard ceiling on what any selector can win.
        def nclust(t: float) -> int:
            par = list(range(len(aligned)))
            def find(x):
                while par[x] != x:
                    par[x] = par[par[x]]
                    x = par[x]
                return x
            k = 0
            for i in range(len(aligned)):
                for j in range(i + 1, len(aligned)):
                    if pair[k] <= t:
                        par[find(i)] = find(j)
                    k += 1
            return len({find(i) for i in range(len(aligned))})

        rows.append(dict(
            name=name, n_pose=len(aligned), n_lig=len(names0), n_ca=nca0,
            n_clust_15=nclust(1.5), n_clust_30=nclust(3.0),
            pair_rmsd_min=round(min(pair), 3),
            pair_rmsd_med=round(statistics.median(pair), 3),
            pair_rmsd_max=round(max(pair), 3),
            cen_dist_max=round(max(cen), 3),
            rmsf=round(statistics.mean(disp), 3),
        ))
        if ci % 100 == 0:
            print(f"  {ci}/{len(pool)}", flush=True)

    with open(out_path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print(f"wrote {out_path}  ({len(rows)} compounds)")
    if skipped:
        print(f"SKIPPED {len(skipped)}:", skipped[:10], file=sys.stderr)

    med = sorted(r["pair_rmsd_med"] for r in rows)
    mx = sorted(r["pair_rmsd_max"] for r in rows)
    def q(v, f): return v[min(len(v) - 1, int(f * len(v)))]
    print("\nmedian pairwise ligand RMSD within a compound's 10 samples:")
    print("  p10 %.2f  p25 %.2f  med %.2f  p75 %.2f  p90 %.2f  max %.2f"
          % (q(med, .10), q(med, .25), q(med, .50), q(med, .75),
             q(med, .90), med[-1]))
    print("max pairwise:")
    print("  p10 %.2f  p25 %.2f  med %.2f  p75 %.2f  p90 %.2f  max %.2f"
          % (q(mx, .10), q(mx, .25), q(mx, .50), q(mx, .75),
             q(mx, .90), mx[-1]))
    for t in (0.5, 1.0, 1.5, 2.0, 3.0):
        n = sum(1 for v in mx if v < t)
        print(f"  compounds whose 10 samples all agree within {t:4.1f} A: "
              f"{n:3d} / {len(mx)}  ({100*n/len(mx):.1f} %)")

    print("\nsingle-linkage clusters per compound:")
    for key, thr in (("n_clust_15", 1.5), ("n_clust_30", 3.0)):
        c = {}
        for r in rows:
            c[r[key]] = c.get(r[key], 0) + 1
        one = c.get(1, 0)
        print(f"  at {thr} A: " + "  ".join(
            f"{k} clust: {v}" for k, v in sorted(c.items())))
        print(f"           single-cluster (nothing to select): {one}/{len(rows)}"
              f"  ({100*one/len(rows):.1f} %)   "
              f"multi: {len(rows)-one} ({100*(len(rows)-one)/len(rows):.1f} %)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
