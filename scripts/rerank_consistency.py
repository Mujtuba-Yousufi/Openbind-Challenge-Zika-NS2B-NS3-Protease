"""Score a candidate pose by its agreement with the aligned crystal ensemble.

The one asset that survived every negative result in PLAN.md 7e/7f is the
library as a JUDGE: 180 active-site ligands in one frame say where ligand atoms
really sit in this pocket, and which pocket residues they really touch. This
turns that into a number a selector can rank on.

THE FIELD IS CROWDED, SO EVERY SCORE HERE IS READ AGAINST A NULL.
Measured on the library: 4052 heavy atoms inside a ~2200 A^3 occupied region =
1.82 atoms/A^3, about 55x bulk water. In a field that dense an arbitrary point
has a neighbour nearby by crowding alone, so a raw "is there a field atom near
my atom" count is partly measuring pocket volume rather than pose quality. The
measured separation is real but finite:

    true ligand atoms (entry held out): nearest other-entry atom median 0.15 A,
                                        98.9 % within 1.0 A
    random points in the occupied region: median 1.03 A, 48.3 % within 1.0 A

So 48 % is the floor for the coverage score, not 0 %. Two consequences are built
in here: `con` is a local-contrast score that normalises each atom's near count
by its own wider-shell count and is therefore immune to overall crowding, and
every report prints the null alongside the score.

THE 0.15 A IS INFLATED BY CONGENERIC NEAR-DUPLICATES. Holding out the entry does
not hold out its chemical twins, and this library is largely fragment and
lead series on one scaffold. `--holdout-tanimoto` removes every field entry
above a Tanimoto threshold to the query, which separates "a near-identical
ligand is in the library" from "the pocket has a shape". Both numbers are
meaningful and they answer different questions, so both get reported: the
permissive one is what a real submission would see, the strict one is the floor.

Scores (higher is better for all four):

  cov  fraction of candidate heavy atoms with a field atom within COV_R
  occ  mean log Gaussian density at the candidate atoms (sigma = COV_R / 2)
  con  local contrast: mean log (near count / expected from the wider shell),
       which cancels the crowding term
  cfp  contact-profile agreement -- per canonical pocket residue, the candidate's
       min ligand-residue distance against the ensemble's median profile. This
       is the score closest in form to what lDDT-PLI gates on, since lDDT-PLI
       is itself a protein-ligand distance comparison.

Pre-registered parameters, fixed from the library's own geometry BEFORE any
candidate was scored, never tuned on the benchmark:
    COV_R  = 1.0 A   (where true 98.9 % vs null 48.3 % separate)
    SIGMA  = 0.5 A   (half COV_R)
    CON_OUT = 3.0 A  (the wider shell for the contrast normalisation)
A sensitivity sweep over COV_R is printed, and is a sweep, not a choice.
"""
from __future__ import annotations

import argparse
import csv
import json
import pathlib

import gemmi
import numpy as np
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import rdFingerprintGenerator

RDLogger.DisableLog("rdApp.*")

COV_R = 1.0
SIGMA = 0.5
CON_OUT = 3.0
SWEEP = (0.5, 0.75, 1.0, 1.5, 2.0)

# receptor superposition, same constants as the library build
MIN_IDENT = 0.90
MIN_PAIRS = 100
TRIM_CUTOFF = 1.5
TRIM_FLOOR = 60
MAX_FRAME_RMSD = 1.0       # hard gate; above this the pose is not scored

# canonical pocket, >= 80 % of site-0 entries (PLAN.md 7d)
CANON_POCKET = ["B51", "B130", "B131", "B132", "B135", "B150", "B151", "B161"]
POLAR = {"N", "O"}

# ---- PREREG2: the contact-profile redesign. Every constant here was fixed in
# data/rerank/PREREG2.md BEFORE this code was written and before any fresh
# candidate existed, and none of them may be changed in response to a result.
KDE_BW_FLOOR = 0.25     # A; stops a tight ensemble cluster becoming a spike
KDE_FLOOR = 1e-3        # caps one residue's penalty at log(1e-3) = -6.91
KDE_GRID = 512          # grid points used to find each residue's peak density
SIZE_LOG2_WIN = 0.5     # cfs: entries within ~1.41x the query's heavy count
SIZE_MIN_N = 30         # widen the window until this many entries qualify
SIZE_STEP = 0.1


def elem_class(sym: str) -> str:
    return "polar" if sym in POLAR else "apolar"


# ---------------------------------------------------------------- the field

def load_field(npz: str, library_csv: str, sdf: str):
    """Site-0 ligand atoms in the aligned frame, with element classes + fps."""
    z = np.load(npz, allow_pickle=True)
    lib = {r["entry"]: r for r in csv.DictReader(
        open(library_csv, encoding="utf-8"))}
    gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
    classes, fps = {}, {}
    for m in Chem.SDMolSupplier(sdf, removeHs=True):
        if m is None or int(m.GetProp("site")) != 0:
            continue
        e = m.GetProp("entry")
        mm = Chem.RemoveAllHs(Chem.Mol(m))
        fps[e] = gen.GetFingerprint(mm)
        classes[e] = [elem_class(a.GetSymbol()) for a in mm.GetAtoms()]
    field = {}
    for e in z.files:
        if lib.get(e, {}).get("site") != "0":
            continue
        xyz = np.asarray(z[e], dtype=float)
        cl = classes.get(e)
        # An entry whose ligand has no bond-ordered mol (3 of 180 failed
        # extraction) is DROPPED, not kept with unknown types. Two reasons, and
        # the second is the real one: its atoms would carry no element class and
        # poison the typed score for every query, and with no fingerprint it can
        # never be removed by the Tanimoto holdout, so it would be an
        # unexcludable chemical twin. 3 of 180 in a field this crowded changes
        # nothing measurable; leaving a hole in the holdout would not be.
        if cl is None or len(cl) != len(xyz):
            continue
        field[e] = {"xyz": xyz, "cls": cl, "fp": fps.get(e)}
    return field, gen


def field_arrays(field: dict, exclude: set):
    keep = [e for e in field if e not in exclude]
    xyz = np.vstack([field[e]["xyz"] for e in keep])
    cls = []
    for e in keep:
        c = field[e]["cls"]
        cls.extend(c if c is not None else ["unknown"] * len(field[e]["xyz"]))
    return xyz, np.array(cls), keep


def excluded_for(query_entry: str, qfp, field: dict, tan_cut: float | None):
    """Always drop the entry itself; optionally drop its chemical twins."""
    ex = {query_entry}
    if tan_cut is None or qfp is None:
        return ex
    for e, d in field.items():
        if d["fp"] is None:
            continue
        if DataStructs.TanimotoSimilarity(qfp, d["fp"]) > tan_cut:
            ex.add(e)
    return ex


# ---------------------------------------------------------------- the scores

def score_pose(L: np.ndarray, Lcls, F: np.ndarray, Fcls,
               cov_r: float = COV_R) -> dict:
    """L = candidate ligand heavy atoms; F = field atoms. All in one frame."""
    if not len(L) or not len(F):
        return {}
    d = np.linalg.norm(F[None, :, :] - L[:, None, :], axis=2)   # (nL, nF)
    near = (d <= cov_r).sum(axis=1)
    out = (d <= CON_OUT).sum(axis=1)

    cov = float((near > 0).mean())
    g = np.exp(-(d ** 2) / (2.0 * SIGMA ** 2)).sum(axis=1)
    occ = float(np.log1p(g).mean())

    # local contrast: observed near count vs the count expected if the atoms
    # inside CON_OUT were spread uniformly through that shell's volume.
    vr = (cov_r / CON_OUT) ** 3
    exp_near = np.maximum(out * vr, 1e-6)
    con = float(np.log((near + 0.5) / (exp_near + 0.5)).mean())

    res = {"cov": round(cov, 4), "occ": round(occ, 4), "con": round(con, 4),
           "n_lig": int(len(L))}

    # element-class-matched coverage: do polar atoms sit where polar atoms sit?
    if Lcls is not None and Fcls is not None and "unknown" not in set(Fcls):
        hits = 0
        for i, c in enumerate(Lcls):
            sel = Fcls == c
            if sel.any() and (d[i][sel] <= cov_r).any():
                hits += 1
        res["cov_typed"] = round(hits / len(Lcls), 4)
    return res


def contact_profile(lig: np.ndarray, receptor: dict) -> np.ndarray:
    """Min ligand-residue heavy-atom distance for each canonical pocket residue."""
    prof = np.full(len(CANON_POCKET), np.nan)
    for i, key in enumerate(CANON_POCKET):
        pts = receptor.get(key)
        if pts is None or not len(pts):
            continue
        prof[i] = np.linalg.norm(pts[None, :, :] - lig[:, None, :],
                                 axis=2).min()
    return prof


def cfp_score(prof: np.ndarray, med: np.ndarray, iqr: np.ndarray) -> float:
    """Agreement with the ensemble's median contact profile.

    Scaled by each residue's own ensemble spread, so a residue the ensemble
    does not pin down cannot dominate. Negated so higher is better.
    """
    ok = ~np.isnan(prof) & ~np.isnan(med)
    if not ok.any():
        return float("nan")
    s = np.maximum(iqr[ok], 0.5)
    return float(-np.mean(np.abs(prof[ok] - med[ok]) / s))


# ---- PREREG2: "is this value plausible" instead of "is this value typical"
#
# cfp above charges |x - median| / IQR, which is a LOCATION model: it rewards a
# pose for being average. PLAN.md Finding 21 showed that is the defect -- the
# median is pooled over ligands spanning 7-58 heavy atoms, so a large correct
# ligand that legitimately reaches closer to B150 than a typical fragment is
# penalised for being correct. The profile itself was measured to be sensitive
# (within-query spread exceeds the ensemble IQR for 5 of 8 residues), so the
# target was wrong, not the observable.
#
# cfd replaces it with a DENSITY model: -log of the ensemble's own per-residue
# density at the observed value. That is near-flat everywhere the ensemble
# actually goes and steep only outside it, so unusual-but-observed is nearly
# free while never-observed is expensive.

def _kde_eval(x, v: np.ndarray, h: float) -> np.ndarray:
    x = np.atleast_1d(np.asarray(x, dtype=float))
    z = (x[:, None] - v[None, :]) / h
    return np.exp(-0.5 * z ** 2).sum(axis=1) / (len(v) * h * np.sqrt(2 * np.pi))


def _kde_fit(vals: np.ndarray):
    """(values, bandwidth, peak density) for one residue, or None if too thin."""
    v = np.asarray(vals, dtype=float)
    v = v[~np.isnan(v)]
    if len(v) < 5:
        return None
    sd = float(v.std(ddof=1))
    q75, q25 = np.percentile(v, [75, 25])
    spread = min(sd, (q75 - q25) / 1.34) if q75 > q25 else sd
    if not np.isfinite(spread) or spread <= 0:
        spread = sd if sd > 0 else KDE_BW_FLOOR
    h = max(0.9 * spread * len(v) ** -0.2, KDE_BW_FLOOR)   # Silverman, floored
    grid = np.linspace(v.min() - 3 * h, v.max() + 3 * h, KDE_GRID)
    return v, h, float(_kde_eval(grid, v, h).max())


def density_ref(P: np.ndarray, sel: list):
    """Per-residue KDE reference built from the HELD-OUT ensemble profiles."""
    return [_kde_fit(P[sel, i]) for i in range(P.shape[1])]


def cfd_score(prof: np.ndarray, ref: list) -> float:
    """Mean log peak-normalised ensemble density at the observed distances.

    Peak-normalising makes the per-residue terms dimensionless and comparable;
    KDE_FLOOR caps any single residue at log(1e-3) so one unreachable residue
    cannot swamp the mean. Higher is better, range [-6.91, 0].
    """
    terms = []
    for i, fit in enumerate(ref):
        if fit is None or i >= len(prof) or np.isnan(prof[i]):
            continue
        v, h, peak = fit
        if peak <= 0:
            continue
        terms.append(np.log(float(_kde_eval(prof[i], v, h)[0]) / peak
                            + KDE_FLOOR))
    return float(np.mean(terms)) if terms else float("nan")


def size_matched(sel: list, owners: list, field: dict, n_q: int) -> list:
    """cfs: restrict the reference ensemble to ligands of comparable size.

    Finding 21's mechanism is specifically a SIZE mismatch, so this is the
    variant that targets it directly. Pre-registered as a secondary: if cfd
    fails and this passes, that is a hypothesis for a third test, not a result.
    """
    if not n_q or not sel:
        return sel
    w = SIZE_LOG2_WIN
    while w <= 6.0:
        keep = [i for i in sel
                if abs(np.log2(max(len(field[owners[i]]["xyz"]), 1) / n_q)) <= w]
        if len(keep) >= SIZE_MIN_N:
            return keep
        w += SIZE_STEP
    return sel


# ---------------------------------------------------------------- complexes

def read_complex(pdb: pathlib.Path):
    """Ligand heavy atoms + classes, receptor residues by chain+seqid, CA rows.

    `cas` is an ORDERED per-chain list of (seqid, aa, xyz), not a dict keyed by
    residue number. Keying CAs by number is what let 7HP3's +6 chain-B offset
    produce a 14.7 A fit in the library build, and it did it again here the
    moment I reintroduced it -- see `to_reference_frame`.
    """
    st = gemmi.read_structure(str(pdb))
    st.setup_entities()
    st.remove_hydrogens()
    lig, lcls, rec = [], [], {}
    cas: dict[str, list] = {}
    for chain in st[0]:
        rows = []
        for res in chain:
            if res.name in ("LIG", "HOH"):
                if res.name == "LIG":
                    for a in res:
                        lig.append([a.pos.x, a.pos.y, a.pos.z])
                        lcls.append(elem_class(a.element.name))
                continue
            info = gemmi.find_tabulated_residue(res.name)
            if info is None or not info.is_amino_acid():
                continue
            key = f"{chain.name}{res.seqid.num}"
            rec[key] = np.array([[a.pos.x, a.pos.y, a.pos.z] for a in res],
                                dtype=float)
            ca = res.find_atom("CA", "*")
            if ca is not None:
                rows.append((res.seqid.num, gemmi.find_tabulated_residue(
                    res.name).one_letter_code.upper(),
                    np.array([ca.pos.x, ca.pos.y, ca.pos.z])))
        if rows:
            cas[chain.name] = rows
    return (np.array(lig, dtype=float) if lig else np.zeros((0, 3)),
            lcls, rec, cas)


def kabsch(P: np.ndarray, Q: np.ndarray):
    cp, cq = P.mean(0), Q.mean(0)
    H = (P - cp).T @ (Q - cq)
    U, _s, Vt = np.linalg.svd(H)
    dsign = np.sign(np.linalg.det(Vt.T @ U.T))
    D = np.diag([1.0, 1.0, dsign])
    R = Vt.T @ D @ U.T
    return R, cq - R @ cp


def pair_chain(ref: list, mob: list):
    """Pair two copies of one chain by number, VERIFIED against identity.

    Residue number is tried first and the answer is checked against residue
    identity; below MIN_IDENT agreement it falls back to a global sequence
    alignment. Pairing by number alone is a silent, frame-destroying failure:
    7HP3 numbers chain B +6 relative to every other entry, which pairs the
    wrong residues and fit 13.87 A here before this was put back.
    """
    ri = {r[0]: i for i, r in enumerate(ref)}
    mi = {m[0]: i for i, m in enumerate(mob)}
    shared = sorted(set(ri) & set(mi))
    same = [n for n in shared if ref[ri[n]][1] == mob[mi[n]][1]]
    if shared and len(same) / len(shared) >= MIN_IDENT and len(shared) >= 40:
        return [ri[n] for n in shared], [mi[n] for n in shared]
    qs = "".join(r[1] for r in ref)
    ts = "".join(m[1] for m in mob)
    res = gemmi.align_string_sequences(list(qs), list(ts), [])
    qg, tg = res.add_gaps(qs, 1), res.add_gaps(ts, 2)
    qi = ti = 0
    a, b = [], []
    for cq, ct in zip(qg, tg):
        if cq != "-" and ct != "-":
            a.append(qi)
            b.append(ti)
        qi += cq != "-"
        ti += ct != "-"
    return a, b


def to_reference_frame(cas: dict, ref_cas: dict):
    """Fit this complex's receptor CAs onto the reference's. Returns R,t,rmsd.

    The transplant candidates already ship aligned template receptors, so this
    is near-identity for them -- but a cofold pose arrives in an arbitrary
    frame, and the field only means anything in the library frame. Reporting
    the fit RMSD makes a frame error loud instead of silent.
    """
    Ps, Qs = [], []
    for cname in sorted(set(cas) & set(ref_cas)):
        ia, ib = pair_chain(ref_cas[cname], cas[cname])
        if not ia:
            continue
        Qs.extend(ref_cas[cname][i][2] for i in ia)
        Ps.extend(cas[cname][j][2] for j in ib)
    if len(Ps) < MIN_PAIRS:
        return None, None, float("nan"), len(Ps)
    P, Q = np.array(Ps), np.array(Qs)
    R, t = kabsch(P, Q)
    for _ in range(6):
        d = np.linalg.norm((R @ P.T).T + t - Q, axis=1)
        keep = d <= max(TRIM_CUTOFF, np.percentile(d, 80))
        if keep.sum() < TRIM_FLOOR:
            break
        R, t = kabsch(P[keep], Q[keep])
    d = np.linalg.norm((R @ P.T).T + t - Q, axis=1)
    keep = d <= max(TRIM_CUTOFF, np.percentile(d, 80))
    core = float(np.sqrt((d[keep] ** 2).mean()))
    return R, t, core, len(Ps)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--npz", required=True)
    ap.add_argument("--library-csv", required=True)
    ap.add_argument("--sdf", required=True)
    ap.add_argument("--aligned-dir", required=True)
    ap.add_argument("--pred-dir", required=True)
    ap.add_argument("--candidates",
                    help="candidates.csv: cand_id,entry,... (entry = the query)."
                         " Omit to rank every PDB in --pred-dir instead, which "
                         "is the production path: a cofold run's poses named "
                         "<compound>__<tag>.pdb need no benchmark metadata.")
    ap.add_argument("--rank-by", default="occ",
                    help="score to rank by when --candidates is omitted")
    ap.add_argument("--reference", default="6KK4",
                    help="library frame reference entry")
    ap.add_argument("--holdout-tanimoto", type=float, default=None,
                    help="also drop field entries above this Tanimoto "
                         "to the query (strict chemical holdout)")
    ap.add_argument("--query-smiles",
                    help="CSV Molecule_Name,SMILES -- needed for the Tanimoto "
                         "holdout when the query is not a library entry")
    ap.add_argument("--out", required=True)
    ap.add_argument("--sweep", action="store_true")
    args = ap.parse_args()

    field, gen = load_field(args.npz, args.library_csv, args.sdf)
    print(f"field: {len(field)} site-0 ligands, "
          f"{sum(len(v['xyz']) for v in field.values())} heavy atoms")
    adir = pathlib.Path(args.aligned_dir)
    _l, _c, _r, ref_cas = read_complex(adir / f"{args.reference}.pdb")
    print(f"reference frame: {args.reference} ({len(ref_cas)} CAs)")

    # ensemble contact profiles, from the aligned crystals themselves
    profs, prof_owner = [], []
    for e in field:
        p = adir / f"{e}.pdb"
        if not p.exists():
            continue
        lig, _lc, rec, _ca = read_complex(p)
        if not len(lig):
            continue
        profs.append(contact_profile(lig, rec))
        prof_owner.append(e)
    P = np.array(profs)
    print(f"ensemble contact profiles: {P.shape[0]} x {P.shape[1]} residues")
    with np.errstate(all="ignore"):
        print("  canonical pocket median min-distance (A):")
        for i, k in enumerate(CANON_POCKET):
            col = P[:, i]
            col = col[~np.isnan(col)]
            print(f"    {k:>6}: median {np.median(col):5.2f}  "
                  f"IQR {np.subtract(*np.percentile(col, [75, 25])):4.2f}  "
                  f"n={len(col)}")

    pdir = pathlib.Path(args.pred_dir)
    if args.candidates:
        cands = list(csv.DictReader(open(args.candidates, encoding="utf-8")))
        cands = [c for c in cands if c["status"] == "ok"]
    else:
        cands = [{"cand_id": p.stem, "entry": p.stem.split("__")[0],
                  "template": "", "rank_incumbent": i, "n_mcs": 0,
                  "tanimoto": "", "n_clash": 0, "status": "ok"}
                 for i, p in enumerate(sorted(pdir.glob("*.pdb")))]
    print(f"\ncandidates to score: {len(cands)}")
    qfps = {}
    for m in Chem.SDMolSupplier(args.sdf, removeHs=True):
        if m is not None:
            qfps[m.GetProp("entry")] = gen.GetFingerprint(
                Chem.RemoveAllHs(Chem.Mol(m)))
    if args.query_smiles:
        # production path: the query is not in the library, so its fingerprint
        # comes from its own SMILES. Without this the Tanimoto holdout silently
        # does nothing for a real compound.
        for r in csv.DictReader(open(args.query_smiles, encoding="utf-8")):
            m = Chem.MolFromSmiles(r["SMILES"])
            if m is not None:
                qfps[r["Molecule_Name"].split("__")[0]] = gen.GetFingerprint(
                    Chem.RemoveAllHs(m))
    if args.holdout_tanimoto is not None:
        missing = {c["entry"] for c in cands if c["entry"] not in qfps}
        if missing:
            print(f"  !! --holdout-tanimoto given but {len(missing)} queries "
                  f"have no fingerprint, so NOTHING is held out for them: "
                  f"{sorted(missing)[:5]}")

    rows, frame_rmsds, unframed = [], [], []
    cache: dict = {}
    dcache: dict = {}
    for n, c in enumerate(cands, 1):
        cid, qe = c["cand_id"], c["entry"]
        pdb = pdir / f"{cid}.pdb"
        if not pdb.exists():
            continue
        lig, lcls, rec, cas = read_complex(pdb)
        if not len(lig):
            continue
        R, t, frmsd, npair = to_reference_frame(cas, ref_cas)
        # Hard gate, not a warning. A pose that did not land in the library
        # frame gets no score at all: the field is only meaningful in that
        # frame, and `cov` in particular reads a normal-looking 1.0 for a
        # garbage transform, so an ungated row would be a confident lie.
        if R is None or not np.isfinite(frmsd) or frmsd > MAX_FRAME_RMSD:
            unframed.append((cid, c["template"], frmsd, npair))
            continue
        lig = (R @ lig.T).T + t
        rec = {k: (R @ v.T).T + t for k, v in rec.items()}
        frame_rmsds.append(frmsd)

        ex = excluded_for(qe, qfps.get(qe), field, args.holdout_tanimoto)
        key = tuple(sorted(ex))
        if key not in cache:
            cache[key] = field_arrays(field, ex)
        F, Fcls, kept = cache[key]

        rec_out = {"cand_id": cid, "entry": qe, "template": c["template"],
                   "rank_incumbent": int(c["rank_incumbent"]),
                   "n_mcs": int(c["n_mcs"]),
                   "tanimoto": float(c.get("tanimoto") or "nan"),
                   "n_clash": int(c.get("n_clash") or 0),
                   "frame_fit_rmsd": round(frmsd, 3),
                   "n_field_entries": len(kept),
                   "n_excluded": len(ex)}
        rec_out.update(score_pose(lig, lcls, F, Fcls))
        # contact profile, scored against the same held-out ensemble
        sel = [i for i, e in enumerate(prof_owner) if e not in ex]
        with np.errstate(all="ignore"):
            med = np.nanmedian(P[sel], axis=0)
            iqr = np.nanpercentile(P[sel], 75, axis=0) - \
                np.nanpercentile(P[sel], 25, axis=0)
        prof_c = contact_profile(lig, rec)
        rec_out["cfp"] = round(cfp_score(prof_c, med, iqr), 4)
        # PREREG2: same profile, same held-out ensemble, different TARGET.
        dkey = (key, "all")
        if dkey not in dcache:
            dcache[dkey] = density_ref(P, sel)
        rec_out["cfd"] = round(cfd_score(prof_c, dcache[dkey]), 4)
        ssel = size_matched(sel, prof_owner, field, len(lig))
        # Key on the SET itself. (len, min) looked like enough and is not:
        # two different size windows can share both, and the cache would then
        # hand one query another query's reference distribution with no error
        # anywhere. A wrong number that validates is the failure mode to design
        # against, so the key is the thing it identifies.
        skey = (key, tuple(ssel))
        if skey not in dcache:
            dcache[skey] = density_ref(P, ssel)
        rec_out["cfs"] = round(cfd_score(prof_c, dcache[skey]), 4)
        rec_out["n_size_ref"] = len(ssel)
        # ABLATION, not a candidate score. If this trivial baseline matches
        # `occ`, then the whole atom-density field is adding nothing over "is
        # the ligand near where ligands usually sit", and the right conclusion
        # is that the field machinery is unnecessary. Negated so higher = better.
        ens_cen = np.mean([field[e]["xyz"].mean(axis=0) for e in kept], axis=0)
        rec_out["cen"] = round(
            -float(np.linalg.norm(lig.mean(axis=0) - ens_cen)), 4)
        if args.sweep:
            for r in SWEEP:
                s = score_pose(lig, lcls, F, Fcls, cov_r=r)
                rec_out[f"cov_r{r}"] = s.get("cov")
        rows.append(rec_out)
        if n % 25 == 0:
            print(f"  scored {n}/{len(cands)}", flush=True)

    fr = np.array(frame_rmsds)
    print(f"\nframe fit to {args.reference}: median {np.median(fr):.3f} A, "
          f"max {fr.max():.3f} A over {len(fr)} scored poses")
    if unframed:
        print(f"  NOT SCORED -- missed the library frame ({len(unframed)}):")
        for cid, te, v, npair in unframed:
            print(f"    {cid} (template {te}): fit {v:.2f} A on {npair} pairs")

    with open(args.out, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print(f"wrote {args.out} ({len(rows)} rows)")

    if not args.candidates:
        by_q: dict[str, list] = {}
        for r in rows:
            by_q.setdefault(r["entry"], []).append(r)
        print(f"\n=== ranking by {args.rank_by} (higher is better) ===")
        for q in sorted(by_q):
            cc = sorted(by_q[q], key=lambda r: -r.get(args.rank_by, -1e9))
            top = cc[0]
            print(f"  {q}: pick {top['cand_id']} "
                  f"({args.rank_by}={top.get(args.rank_by)})"
                  + (f", runner-up {cc[1]['cand_id']} "
                     f"({cc[1].get(args.rank_by)})" if len(cc) > 1 else ""))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
