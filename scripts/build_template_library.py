"""Stage 0b: put all public holo structures in one frame and index them.

Why align at all, given the scorer does not care?

  Both challenge metrics are frame-free: BiSyRMSD superposes the binding site
  itself, and lDDT-PLI is a distance-difference score. So a common frame buys
  nothing at scoring time. It buys three things at LIBRARY time:

    1. Are these 193 ligands even in the same pocket? The NaN band
       (4-10 A from NS2B) hints that some are not. A shared frame answers it.
    2. Which receptor conformer to graft into. Induced fit differs by
       chemotype; measuring it needs the structures on top of each other.
    3. Pose consensus. If a chemotype's crystals agree on a pose, that pose is
       a prior; if they disagree, the template is not trustworthy for it.

Method, adapted from an earlier project's build_holo_receptor.py:

  Residue pairing there needed a BLOSUM62 global alignment because the two proteins there were different. Here all 193 entries are the same construct, so
  residue number looks like enough -- and 135 NS3 positions are indeed present
  in all 193 entries. It is NOT enough, and the shortcut cost a 14.7 A fit:
  7HP3's chain B is numbered +6 relative to everything else, so it shares those
  seqids while meaning different residues by them. A shared-numbering check can
  never detect a uniform offset; only residue IDENTITY at the paired positions
  can.

  So pairing is by residue number, then VERIFIED against identity, and falls
  back to a real sequence alignment when identity is poor. The fit is then
  gated on the derived quantity -- the RMSD it produces -- because a pairing
  that merely looks plausible is not a pairing that is right. Genuine point
  mutations (inactivating mutants such as S135A, or surface cysteines) are
  counted and tolerated: they move identity by one residue, not by a frame.

  The superposition keeps that project's outlier-trimmed iteration, but for the
  opposite reason. There, trimming RESCUED a fit between divergent folds. Here
  a naive fit already lands sub-Angstrom; trimming instead stops flexible
  termini and surface loops from tilting the frame away from the rigid core
  that carries the pocket.
"""
from __future__ import annotations

import argparse
import collections
import csv
import json
import pathlib

import gemmi
import numpy as np

NS2B, NS3, LIG = "A", "B", "C"
TRIM_CUTOFF = 1.5          # A; deviation above which a paired CA is dropped
TRIM_FLOOR = 60            # never trim below this many pairs
TRIM_ROUNDS = 8
POCKET_R = 5.0             # A; protein heavy atom within this of ligand
SITE_LINK = 6.0            # A; single-linkage threshold on ligand centroids
CANON_FRAC = 0.80          # residue is "canonical pocket" if in this fraction
MIN_IDENT = 0.90           # identity at number-paired positions to trust them
MIN_PAIRS = 100            # minimum paired CAs for a usable fit
MAX_FIT_RMSD = 1.0         # A; hard gate -- above this the pairing is wrong


def kabsch(P: np.ndarray, Q: np.ndarray):
    """Rotation+translation mapping P onto Q (both (n,3)). Returns (R, t)."""
    pc, qc = P.mean(0), Q.mean(0)
    H = (P - pc).T @ (Q - qc)
    U, _, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    D = np.diag([1.0, 1.0, d])
    R = Vt.T @ D @ U.T
    return R, qc - R @ pc


def apply_rt(X: np.ndarray, R: np.ndarray, t: np.ndarray) -> np.ndarray:
    return (R @ X.T).T + t


def iterative_superpose(P: np.ndarray, Q: np.ndarray):
    """Trimmed Kabsch of P onto Q. Returns (R, t, rmsd_all, rmsd_core, n_kept)."""
    keep = np.ones(len(P), dtype=bool)
    R, t = kabsch(P, Q)
    for _ in range(TRIM_ROUNDS):
        R, t = kabsch(P[keep], Q[keep])
        dev = np.linalg.norm(apply_rt(P, R, t) - Q, axis=1)
        new = dev <= TRIM_CUTOFF
        if new.sum() < TRIM_FLOOR or (new == keep).all():
            break
        keep = new
    R, t = kabsch(P[keep], Q[keep])
    dev = np.linalg.norm(apply_rt(P, R, t) - Q, axis=1)
    rmsd_all = float(np.sqrt((dev ** 2).mean()))
    rmsd_core = float(np.sqrt((dev[keep] ** 2).mean()))
    return R, t, rmsd_all, rmsd_core, int(keep.sum())


def one_letter(resname: str) -> str:
    info = gemmi.find_tabulated_residue(resname)
    c = info.one_letter_code.upper() if info else "X"
    return c if c.isalpha() else "X"


def read_complex(pdb: pathlib.Path):
    """Return (structure, {chain: [(seqid, resname, aa, CA xyz)]}, lig xyz).

    The per-chain value is an ORDERED list, not a dict keyed by residue number:
    keying by number is what let 7HP3's +6 offset through silently.
    """
    st = gemmi.read_structure(str(pdb))
    st.setup_entities()
    st.remove_hydrogens()
    ca: dict[str, list] = {}
    lig = []
    for chain in st[0]:
        if chain.name == LIG:
            for res in chain:
                lig.extend([[a.pos.x, a.pos.y, a.pos.z] for a in res])
            continue
        rows = []
        for res in chain:
            a = res.find_atom("CA", "*")
            if a is not None:
                rows.append((res.seqid.num, res.name, one_letter(res.name),
                             np.array([a.pos.x, a.pos.y, a.pos.z])))
        if rows:
            ca[chain.name] = rows
    return st, ca, np.array(lig, dtype=float)


def pair_residues(ref: list, mob: list):
    """Pair CAs of two copies of the same chain.

    Tries residue number first and checks the answer against residue identity;
    falls back to a global sequence alignment when the numbering disagrees.
    Returns (ref_idx, mob_idx, method, identity_frac, n_mismatch).
    """
    ri = {r[0]: i for i, r in enumerate(ref)}
    mi = {m[0]: i for i, m in enumerate(mob)}
    shared = sorted(set(ri) & set(mi))
    same = [n for n in shared if ref[ri[n]][2] == mob[mi[n]][2]]
    frac = len(same) / len(shared) if shared else 0.0

    if len(shared) >= MIN_PAIRS and frac >= MIN_IDENT:
        return ([ri[n] for n in shared], [mi[n] for n in shared],
                "number", frac, len(shared) - len(same))

    # numbering is not trustworthy for this entry -- align the sequences
    qs = "".join(r[2] for r in ref)
    ts = "".join(m[2] for m in mob)
    res = gemmi.align_string_sequences(list(qs), list(ts), [])
    qg, tg = res.add_gaps(qs, 1), res.add_gaps(ts, 2)
    qi = ti = 0
    a, b, nm = [], [], 0
    for cq, ct in zip(qg, tg):
        if cq != "-" and ct != "-":
            a.append(qi)
            b.append(ti)
            if cq != ct:
                nm += 1
        qi += cq != "-"
        ti += ct != "-"
    af = 1.0 - nm / len(a) if a else 0.0
    return a, b, "alignment", af, nm


def protein_heavy(st) -> tuple[np.ndarray, list[tuple[str, int, str]]]:
    """Protein heavy-atom cloud with a per-atom (chain, seqid, resname) label."""
    xyz, lab = [], []
    for chain in st[0]:
        if chain.name == LIG:
            continue
        for res in chain:
            for a in res:
                xyz.append([a.pos.x, a.pos.y, a.pos.z])
                lab.append((chain.name, res.seqid.num, res.name))
    return np.array(xyz, dtype=float), lab


def write_transformed(src: pathlib.Path, dst: pathlib.Path,
                      R: np.ndarray, t: np.ndarray) -> None:
    st = gemmi.read_structure(str(src))
    st.setup_entities()
    st.remove_hydrogens()
    for model in st:
        for chain in model:
            for res in chain:
                for a in res:
                    v = apply_rt(np.array([[a.pos.x, a.pos.y, a.pos.z]]), R, t)[0]
                    a.pos = gemmi.Position(*v)
    st.write_pdb(str(dst))


def single_link(points: np.ndarray, thresh: float) -> list[int]:
    """Single-linkage cluster labels (O(n^2), fine for n<=200)."""
    n = len(points)
    lab = list(range(n))

    def find(i):
        while lab[i] != i:
            lab[i] = lab[lab[i]]
            i = lab[i]
        return i

    D = np.linalg.norm(points[:, None, :] - points[None, :, :], axis=2)
    for i in range(n):
        for j in range(i + 1, n):
            if D[i, j] <= thresh:
                a, b = find(i), find(j)
                if a != b:
                    lab[b] = a
    roots = {}
    out = []
    for i in range(n):
        r = find(i)
        out.append(roots.setdefault(r, len(roots)))
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--complex-dir", required=True)
    ap.add_argument("--templates", required=True)
    ap.add_argument("--measurements", required=True)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--ref", default=None,
                    help="reference entry; default picks it by a stated rule")
    args = ap.parse_args()

    cdir = pathlib.Path(args.complex_dir).resolve()
    out = pathlib.Path(args.out_dir).resolve()
    (out / "aligned").mkdir(parents=True, exist_ok=True)

    tdata = json.load(open(args.templates, encoding="utf-8"))
    code_by_entry = {e: c for e, _d, c in tdata["pairs"]}
    date_by_entry = {e: d for e, d, _c in tdata["pairs"]}
    smiles = tdata["smiles"]
    meas = {r["entry"]: r for r in
            csv.DictReader(open(args.measurements, encoding="utf-8"))}

    pdbs = sorted(cdir.glob("*.pdb"))
    print(f"complexes: {len(pdbs)}")

    # ---- load everything once ----
    loaded = {}
    for p in pdbs:
        st, ca, lig = read_complex(p)
        if NS3 not in ca or not len(lig):
            print(f"  skip {p.stem}: missing chain {NS3} or ligand")
            continue
        loaded[p.stem] = (p, st, ca, lig)
    print(f"usable: {len(loaded)}")

    # ---- reference choice, by a rule rather than taste ----
    if args.ref:
        ref = args.ref
    else:
        # most modelled NS3 residues, then most NS2B, then entry name: the
        # most complete receptor makes the widest pocket comparison possible.
        ref = sorted(loaded,
                     key=lambda e: (-len(loaded[e][2][NS3]),
                                    -len(loaded[e][2].get(NS2B, [])), e))[0]
    refca = loaded[ref][2][NS3]
    print(f"reference frame: {ref} (NS3 {len(refca)} res, "
          f"ligand {code_by_entry.get(ref, '?')})")

    # ---- align ----
    rows, aligned_lig, mut_counter = [], {}, collections.Counter()
    pocket_sets: dict[str, set] = {}
    methods, failed = collections.Counter(), []
    for e, (p, st, ca, lig) in loaded.items():
        a, b, method, ident, nmis = pair_residues(refca, ca[NS3])
        methods[method] += 1
        for i, j in zip(a, b):
            if refca[i][2] != ca[NS3][j][2]:
                mut_counter[f"{refca[i][1]}{refca[i][0]}{ca[NS3][j][1]}"] += 1

        Q = np.array([refca[i][3] for i in a])
        P = np.array([ca[NS3][j][3] for j in b])
        R, t, rmsd_all, rmsd_core, nkept = iterative_superpose(P, Q)

        # gate on the derived quantity: a wrong pairing shows up here, not in
        # the pairing's own self-report
        if rmsd_core > MAX_FIT_RMSD:
            failed.append((e, method, len(a), round(ident, 3),
                           round(rmsd_core, 2)))
            continue
        write_transformed(p, out / "aligned" / f"{e}.pdb", R, t)

        L = apply_rt(lig, R, t)
        aligned_lig[e] = L

        # pocket residues in this entry's own (original) frame -- distances are
        # frame-free, so no need to use the transformed coordinates
        prot, lab = protein_heavy(st)
        dmin = np.linalg.norm(prot[:, None, :] - lig[None, :, :],
                              axis=2).min(axis=1)
        pocket = sorted({lab[i] for i in np.nonzero(dmin <= POCKET_R)[0]},
                        key=lambda x: (x[0], x[1]))
        pocket_sets[e] = {(c, s) for c, s, _n in pocket}

        m = meas.get(e, {})
        rows.append({
            "entry": e,
            "lig_code": code_by_entry.get(e, ""),
            "deposit_date": date_by_entry.get(e, ""),
            "smiles": smiles.get(code_by_entry.get(e, ""), ""),
            "n_heavy": len(lig),
            "ns3_modelled": len(ca[NS3]),
            "ns2b_modelled": len(ca.get(NS2B, [])),
            "pair_method": method,
            "n_paired": len(a),
            "pair_identity": round(ident, 3),
            "fit_rmsd_all": round(rmsd_all, 3),
            "fit_rmsd_core": round(rmsd_core, 3),
            "fit_n_kept": nkept,
            "seq_mismatches": nmis,
            "lig_centroid": [round(float(v), 2) for v in L.mean(0)],
            "n_pocket_res": len(pocket),
            "pocket_ns2b_res": sum(1 for c, _s in pocket_sets[e] if c == NS2B),
            "nan": m.get("nan", ""),
            "ns2b_contacts": m.get("ns2b_contacts", ""),
        })

    # ---- site clustering on ligand centroids ----
    ents = [r["entry"] for r in rows]
    C = np.array([r["lig_centroid"] for r in rows], dtype=float)
    labels = single_link(C, SITE_LINK)
    for r, l in zip(rows, labels):
        r["site"] = l
    sizes = collections.Counter(labels)

    print()
    print("=== pairing ===")
    for m, n in methods.most_common():
        print(f"  by {m}: {n} entries")
    if failed:
        print(f"  REJECTED by the {MAX_FIT_RMSD} A fit gate: {len(failed)}")
        for e, m, npair, ident, rr in failed:
            print(f"    {e}: method={m} pairs={npair} identity={ident} "
                  f"rmsd_core={rr} A")
    else:
        print(f"  every entry fit under the {MAX_FIT_RMSD} A gate")

    print()
    print("=== superposition quality (NS3 core, trimmed) ===")
    ra = np.array([r["fit_rmsd_all"] for r in rows])
    rc = np.array([r["fit_rmsd_core"] for r in rows])
    nk = np.array([r["fit_n_kept"] for r in rows])
    for nm, v in (("rmsd_all ", ra), ("rmsd_core", rc)):
        print(f"  {nm}: median {np.median(v):.2f}  "
              f"90th {np.percentile(v, 90):.2f}  max {v.max():.2f} A")
    np_pair = np.array([r["n_paired"] for r in rows])
    print(f"  pairs kept: median {int(np.median(nk))} of "
          f"{int(np.median(np_pair))} paired  min {nk.min()}")
    worst = sorted(rows, key=lambda r: -r["fit_rmsd_core"])[:5]
    print("  worst core fits: " +
          ", ".join(f"{r['entry']} {r['fit_rmsd_core']:.2f}" for r in worst))

    if mut_counter:
        print()
        print(f"=== sequence mismatches vs {ref} at paired positions ===")
        for k, v in mut_counter.most_common(8):
            print(f"  {k}: {v} entries")
        nmm = sum(1 for r in rows if r["seq_mismatches"] > 0)
        print(f"  entries with >=1 mismatch: {nmm}/{len(rows)} "
              f"(fit uses CA positions, so this does not break the frame)")

    print()
    print(f"=== binding sites (single linkage at {SITE_LINK} A on centroids) ===")
    for s, n in sizes.most_common():
        sel = [r for r in rows if r["site"] == s]
        cen = np.array([r["lig_centroid"] for r in sel], dtype=float).mean(0)
        spread = float(np.linalg.norm(
            np.array([r["lig_centroid"] for r in sel], dtype=float) - cen,
            axis=1).max()) if len(sel) > 1 else 0.0
        nn = sum(1 for r in sel if str(r["nan"]).lower() == "true")
        print(f"  site {s}: {n:3d} entries  centroid "
              f"({cen[0]:7.2f},{cen[1]:7.2f},{cen[2]:7.2f})  "
              f"max offset {spread:5.2f} A  NaN {nn}/{n}")
        if n <= 6:
            print(f"           {[r['entry'] for r in sel]}")

    # ---- canonical pocket from the dominant site ----
    main_site = sizes.most_common(1)[0][0]
    main_ents = [r["entry"] for r in rows if r["site"] == main_site]
    freq = collections.Counter()
    for e in main_ents:
        freq.update(pocket_sets[e])
    canon = sorted([k for k, v in freq.items()
                    if v >= CANON_FRAC * len(main_ents)],
                   key=lambda x: (x[0], x[1]))
    print()
    print(f"=== canonical pocket (in >={CANON_FRAC:.0%} of site "
          f"{main_site}, n={len(main_ents)}) ===")
    print(f"  {len(canon)} residues; "
          f"NS2B {sum(1 for c, _ in canon if c == NS2B)}, "
          f"NS3 {sum(1 for c, _ in canon if c == NS3)}")
    print("  " + " ".join(f"{c}{s}" for c, s in canon))

    # ---- write ----
    with open(out / "library.csv", "w", newline="", encoding="utf-8") as fh:
        keys = ["entry", "lig_code", "deposit_date", "n_heavy", "site",
                "fit_rmsd_all", "fit_rmsd_core", "fit_n_kept",
                "seq_mismatches", "ns3_modelled", "ns2b_modelled",
                "n_pocket_res", "pocket_ns2b_res", "ns2b_contacts", "nan",
                "lig_centroid", "smiles"]
        w = csv.DictWriter(fh, fieldnames=keys, extrasaction="ignore")
        w.writeheader()
        for r in sorted(rows, key=lambda r: (r["site"], r["entry"])):
            r = dict(r)
            r["lig_centroid"] = " ".join(str(v) for v in r["lig_centroid"])
            w.writerow(r)

    json.dump({
        "reference": ref,
        "pair_methods": dict(methods),
        "rejected": [{"entry": e, "method": m, "n_paired": n,
                      "identity": i, "rmsd_core": r} for e, m, n, i, r in failed],
        "canonical_pocket": [[c, s] for c, s in canon],
        "pocket_radius": POCKET_R,
        "site_link_threshold": SITE_LINK,
        "entries": {r["entry"]: {k: v for k, v in r.items()
                                 if k != "smiles"} for r in rows},
        "pocket_by_entry": {e: sorted([[c, s] for c, s in v],
                                      key=lambda x: (x[0], x[1]))
                            for e, v in pocket_sets.items()},
    }, open(out / "library.json", "w", encoding="utf-8"), indent=1)

    np.savez_compressed(out / "ligand_coords_aligned.npz",
                        **{e: v for e, v in aligned_lig.items()})
    print()
    print(f"wrote {out / 'library.csv'}, library.json, "
          f"ligand_coords_aligned.npz, aligned/*.pdb")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
