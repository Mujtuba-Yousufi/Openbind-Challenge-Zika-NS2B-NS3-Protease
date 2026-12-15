"""Site-aware merge of the potentials poses. The amendment is declared.

## What changed, and that it is post-hoc

`PREDICTION_potentials.md` pre-registered this merge rule:

> among the 5 potentials samples, if any passes pb18, take the
> highest-confidence pb18 passer, preferring one that also passes pb22.

That rule was written before the run existed and is honoured below as RULE P0,
reported in full. But measuring the result turned up something the rule does
not handle: the potentials term bought a clash fix for three compounds
(216, 317, 377) by relocating the ligand ~26 A out of the pocket the other 368
compounds occupy. Those poses pass PoseBusters and cannot possibly satisfy
BiSyRMSD < 1.5 A or lDDT-PLI > 0.8.

So this adds RULE P1, which is **post-hoc** -- designed after reading
`potentials_consensus_site.csv`:

> among the 5 potentials samples, consider only those that pass pb18 AND sit
> within SITE_CUT of the consensus site. Take the highest-confidence one,
> pb22-preferring. If none qualifies, keep the shipped template-free pose.

## Why P1 is preferred despite lowering the measured ceiling

P0 gives a higher number on the one gate that is measurable (pb18) and a lower
expected score. For a relocated pose both are certain: PoseBusters passes,
BiSyRMSD fails. For the in-pocket clashing pose it is a near miss -- 216's
template-free pose sits at relative distance 0.748 against a 0.750 cutoff -- so
if the challenge backend's PoseBusters differs at all in radii or scale
factor, that pose passes and can still score, while the relocated pose can
never score under any configuration.

Taking P0 would be optimising the metric that is visible over the metric that
counts. The cost is explicit: measured pb18 drops by however many compounds
are held back, and that is reported, not hidden.

Non-negativity is unaffected either way: every one of the 32 currently ships a
pose with no pb18-passing sample anywhere in its template-free pool.

Usage:
  python scripts/merge_potentials_sited.py [--write]
"""
from __future__ import annotations

import argparse
import collections
import csv
import hashlib
import pathlib
import shutil
import sys

import gemmi
import numpy as np

PROJECT = pathlib.Path(__file__).resolve().parent.parent
PROD = pathlib.Path(
    "<WINHOME>/boltz_prod/out/boltz_results_inputs/predictions"
)
POT = pathlib.Path(
    "<WINHOME>/boltz_pot/out/boltz_results_inputs/predictions"
)
OUT = PROJECT / "data/cofold_prod"
SUB = OUT / "submission"
SELECTED = OUT / "selected_poses.csv"

SITE_CUT = 5.0  # A from the consensus centroid; 58/60 passing poses are inside
N_REF = 60


def parse(pdb: pathlib.Path):
    st = gemmi.read_structure(str(pdb))
    st.remove_waters()
    st.remove_hydrogens()
    lig, ca = [], {}
    for chain in st[0]:
        for res in chain:
            if res.name == "LIG":
                for a in res:
                    lig.append([a.pos.x, a.pos.y, a.pos.z])
                continue
            for a in res:
                if a.name == "CA":
                    ca[(chain.name, res.seqid.num)] = [
                        a.pos.x, a.pos.y, a.pos.z
                    ]
    return np.asarray(lig), ca


def kabsch(P, Q):
    pc, qc = P.mean(0), Q.mean(0)
    H = (P - pc).T @ (Q - qc)
    U, _, Vt = np.linalg.svd(H)
    D = np.diag([1.0, 1.0, np.sign(np.linalg.det(Vt.T @ U.T))])
    R = Vt.T @ D @ U.T
    return R, qc - R @ pc


def centroid_in_ref(pdb: pathlib.Path, ref_ca: dict):
    lig, ca = parse(pdb)
    if len(lig) == 0:
        return None
    keys = sorted(set(ca) & set(ref_ca))
    if len(keys) < 50:
        return None
    R, t = kabsch(
        np.asarray([ca[k] for k in keys]),
        np.asarray([ref_ca[k] for k in keys]),
    )
    return ((R @ lig.T).T + t).mean(0)


def md5(p: pathlib.Path) -> str:
    return hashlib.md5(p.read_bytes()).hexdigest()


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--write", action="store_true")
    args = ap.parse_args()

    sel = list(csv.DictReader(open(SELECTED, encoding="utf-8")))
    stuck = set(
        OUT.joinpath("stuck32.txt").read_text(encoding="utf-8").split()
    )
    shipped = {r["name"]: int(r["sample"]) for r in sel}

    prod_pool: dict[str, list[dict]] = collections.defaultdict(list)
    for r in csv.DictReader(
        open(OUT / "cofold_pool_posebusters.csv", encoding="utf-8")
    ):
        prod_pool[r["name"]].append(r)
    not_zero = [k for k in stuck if any(int(r["pb18"]) for r in prod_pool[k])]
    print(f"stuck compounds {len(stuck)}; of those with a pb18 passer "
          f"already: {len(not_zero)} (must be 0)")
    if not_zero:
        print("ABORT: not non-negative", file=sys.stderr)
        return 1

    passing = [r for r in sel if int(r["pb18"]) and r["name"] not in stuck]
    ref = passing[0]
    _, ref_ca = parse(
        PROD / ref["name"] / f"{ref['name']}_model_{ref['sample']}.pdb"
    )
    cents = []
    for r in passing[:N_REF]:
        c = centroid_in_ref(
            PROD / r["name"] / f"{r['name']}_model_{r['sample']}.pdb", ref_ca
        )
        if c is not None:
            cents.append(c)
    consensus = np.median(np.asarray(cents), axis=0)
    print(f"consensus site from {len(cents)} passing poses, "
          f"frame {ref['name']}")

    pool: dict[str, list[dict]] = collections.defaultdict(list)
    for r in csv.DictReader(
        open(OUT / "potentials_pool_posebusters.csv", encoding="utf-8")
    ):
        r["sample"] = int(r["sample"])
        r["pb18"] = int(r["pb18"])
        r["pb22"] = int(r["pb22"])
        r["confidence"] = float(r["confidence"])
        pool[r["name"]].append(r)

    # site distance for every potentials sample
    print("measuring site distance for all potentials samples...")
    for name, v in pool.items():
        for r in v:
            c = centroid_in_ref(
                POD := POT / name / f"{name}_model_{r['sample']}.pdb", ref_ca
            )
            r["d_site"] = (
                float(np.linalg.norm(c - consensus)) if c is not None else 1e9
            )
            r["in_site"] = int(r["d_site"] <= SITE_CUT)
        v.sort(key=lambda r: r["sample"])

    path = OUT / "potentials_pool_sited.csv"
    with open(path, "w", newline="", encoding="utf-8") as fh:
        cols = ["name", "sample", "confidence", "pb18", "pb22",
                "rel_dist", "d_site", "in_site", "note"]
        w = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore")
        w.writeheader()
        for v in pool.values():
            for r in v:
                r = dict(r)
                r["d_site"] = round(r["d_site"], 2)
                w.writerow(r)
    print(f"per-sample site table: {path}")

    # where the CURRENTLY SHIPPED template-free pose sits, for each of the 32
    shipped_in_site: dict[str, bool] = {}
    shipped_dist: dict[str, float] = {}
    for name in sorted(stuck):
        c = centroid_in_ref(
            PROD / name / f"{name}_model_{shipped[name]}.pdb", ref_ca
        )
        d = float(np.linalg.norm(c - consensus)) if c is not None else 1e9
        shipped_dist[name] = d
        shipped_in_site[name] = d <= SITE_CUT
    n_in = sum(shipped_in_site.values())
    print(f"shipped template-free poses inside the site: {n_in}/{len(stuck)}")

    def p0(v):
        ok = [r for r in v if r["pb18"]]
        if not ok:
            return None, "no pb18 passer"
        best22 = [r for r in ok if r["pb22"]]
        cand = best22 if best22 else ok
        return max(cand, key=lambda r: r["confidence"]), "P0"

    def p1(v):
        """Site-aware, and only protective where there is something to protect.

        The site filter exists to stop an in-pocket clashing pose being traded
        for an out-of-pocket clean one. When the pose already shipped is ITSELF
        outside the consensus site, there is nothing to protect: both poses are
        certain zeros, and the clean one at least clears a measurable gate. So
        the filter only bites when the shipped pose is in the pocket.
        """
        name = v[0]["name"]
        ok = [r for r in v if r["pb18"] and r["in_site"]]
        if ok:
            best22 = [r for r in ok if r["pb22"]]
            cand = best22 if best22 else ok
            return max(cand, key=lambda r: r["confidence"]), "in-site passer"
        if shipped_in_site.get(name, False):
            return None, "no in-site pb18 passer; shipped pose is in-pocket"
        anyok = [r for r in v if r["pb18"]]
        if not anyok:
            return None, "no pb18 passer at all"
        best22 = [r for r in anyok if r["pb22"]]
        cand = best22 if best22 else anyok
        return (max(cand, key=lambda r: r["confidence"]),
                "shipped pose is out-of-site too, so take the clean pose")

    res0 = {k: p0(v) for k, v in pool.items()}
    res1 = {k: p1(v) for k, v in pool.items()}
    n0 = sum(1 for p, _ in res0.values() if p)
    n1 = sum(1 for p, _ in res1.values() if p)
    base18 = sum(1 for r in sel if int(r["pb18"]))
    base22 = sum(1 for r in sel if int(r["pb22"]))
    tot = len(sel)

    print("")
    print(f"{'rule':34s} {'merged':>7s} {'pb18':>14s} {'pb22':>14s}")
    print(f"{'shipped now (template-free only)':34s} {0:7d} "
          f"{base18:4d}/{tot} {100 * base18 / tot:5.1f}% "
          f"{base22:4d}/{tot} {100 * base22 / tot:5.1f}%")
    for lab, res, n in (("P0 pre-registered (pb18 only)", res0, n0),
                        ("P1 site-aware (SHIPPED)", res1, n1)):
        a = base18 + n
        b = base22 + sum(1 for p, _ in res.values() if p and p["pb22"])
        print(f"{lab:34s} {n:7d} {a:4d}/{tot} {100 * a / tot:5.1f}% "
              f"{b:4d}/{tot} {100 * b / tot:5.1f}%")

    held = sorted(k for k, (p, _) in res1.items() if p is None)
    print("")
    print(f"held back by the site filter: {len(held)}")
    for k in held:
        pp = res0[k][0]
        best = min(r["d_site"] for r in pool[k])
        print(f"  {k}: shipped pose is {shipped_dist[k]:.1f} A from the site "
              f"(in-pocket). P0 would take sample {pp['sample']} at "
              f"{pp['d_site']:.1f} A; best of its 5 is {best:.1f} A. Held.")

    took_out = sorted(
        k for k, (p, why) in res1.items()
        if p and p["d_site"] > SITE_CUT
    )
    if took_out:
        print("")
        print(f"out-of-site poses taken anyway ({len(took_out)}), because the "
              f"shipped pose is out of the site too:")
        for k in took_out:
            print(f"  {k}: shipped {shipped_dist[k]:.1f} A, "
                  f"taken {res1[k][0]['d_site']:.1f} A -- both certain zeros "
                  f"on RMSD, so the PB-clean one is no worse")
    # the invariant that actually matters: never replace an in-site pose with
    # an out-of-site one
    bad = [
        k for k, (p, _) in res1.items()
        if p and p["d_site"] > SITE_CUT and shipped_in_site[k]
    ]
    if bad:
        print(f"ABORT: would trade an in-pocket pose for an out-of-pocket "
              f"one: {bad}", file=sys.stderr)
        return 1

    if not args.write:
        print("")
        print("(dry run -- pass --write to copy the selected poses in)")
        return 0

    pre = {p.name: md5(p) for p in sorted(SUB.glob("*.pdb"))}
    wrote = []
    for k, (p, _) in res1.items():
        if p is None:
            continue
        shutil.copyfile(
            POT / k / f"{k}_model_{p['sample']}.pdb", SUB / f"{k}.pdb"
        )
        wrote.append(k)
    post = {p.name: md5(p) for p in sorted(SUB.glob("*.pdb"))}
    changed = {k for k in post if pre.get(k) != post[k]}
    expect = {f"{k}.pdb" for k in wrote}
    print("")
    print(f"wrote {len(wrote)} rescued poses; files changed {len(changed)}, "
          f"expected {len(expect)}")
    if changed != expect or set(pre) != set(post):
        print(f"ABORT: unexpected change set "
              f"{sorted(changed ^ expect)[:10]}", file=sys.stderr)
        return 1
    print(f"  the other {len(pre) - len(expect)} files are byte-identical")

    by_name = {r["name"]: r for r in sel}
    for k in wrote:
        p = res1[k][0]
        by_name[k].update({
            "sample": p["sample"],
            "confidence": p["confidence"],
            "pb18": p["pb18"],
            "pb22": p["pb22"],
            "why": f"rescued from potentials sample {p['sample']} "
                   f"(site {p['d_site']:.1f} A)",
        })
    wset = set(wrote)
    for r in sel:
        r["source"] = "potentials" if r["name"] in wset else "template-free"
    cols = ["name", "sample", "confidence", "pb18", "pb22", "source", "why"]
    with open(SELECTED, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore")
        w.writeheader()
        w.writerows(sel)
    print(f"selection table updated with provenance: {SELECTED}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
