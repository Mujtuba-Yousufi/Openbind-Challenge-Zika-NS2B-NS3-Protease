"""Pick the geometrically consistent MCS correspondence, not an arbitrary one.

THE DEFECT THIS REPLACES (`transplant.py::mcs_map`, Finding 176):

    mq = q.GetSubstructMatch(patt)      # ONE arbitrary mapping on the query
    mt = t.GetSubstructMatch(patt)      # ONE arbitrary mapping on the template
    return r.numAtoms, list(zip(mq, mt))

Two *independent* single matches were zipped, so the query's chosen orientation
of a symmetric MCS was paired against the template's independently chosen one.
For any MCS with a graph symmetry -- a para-phenyl, a naphthalene, a symmetric
diamide -- the correspondence can be a rotation or a reflection of the right
one. Measured on our own routed pairs: 33.6 % of compounds got a pairing that
was not the best available, 20 of 339 displaced by >= 1.5 A and 8 by >= 3.0 A.
a competing team report the same failure on this target (4-5 A displacements, cut to
0.17 A MCS RMSD by enumerating).

HOW THE ENUMERATION IS MADE COMPLETE WITHOUT THE PRODUCT

Enumerating `mqs x mts` is quadratic and mostly redundant. One query match per
distinct match IMAGE, against every template match, is already complete.

  Two matches of `patt` in `q` with the same image SET differ by a permutation
  of pattern positions preserving adjacency and labels -- an automorphism `pi`
  of `patt`. The correspondence from `(mq_i, mt_j)` is `{(mq_i[k], mt_j[k])}`,
  which for `mq_i = mq_rep . pi` equals the correspondence from
  `(mq_rep, mt_j . pi)`; and `mt_j . pi` is itself a valid match of `patt` in
  `t`, because matches are closed under the pattern's automorphisms. So within
  one image class, one representative suffices.

⛔ **One representative overall does NOT suffice, and assuming it did was a
real defect caught by the audit.** The argument only applies inside an image
class, and `patt` can match the query at SEVERAL DIFFERENT PLACES -- a repeated
motif. Fixing a single query match then drops every correspondence at the other
location: measured on our own pairs, 4 of 339 compounds (`152`, `179`, `236`,
`348`) have two distinct query images, and on `236` the lost half contained the
optimum (2.253 A shipped vs 1.824 A available, a 1.507 A pose displacement).
So the enumeration runs over one representative PER DISTINCT IMAGE.

⭐ That is an argument, so it stays CHECKED rather than trusted: `full=True`
enumerates the whole product, and `scripts/mcs_mapping_audit.py` compares the
two correspondence sets per compound and reports any disagreement. It is what
caught the defect above.

THE SCORE, AND WHAT IT CANNOT SEE

Each correspondence is scored by the RMSD of a free query conformer's MCS atoms
onto the template's, after optimal rigid superposition (Kabsch), median over
several probe conformers. It is blind: the query contributes its SMILES only.

⛔ This score is blind to a symmetry that is a true automorphism of the matched
core *in 3D as well as in the graph* -- a flat symmetric phenyl superposes
equally well either way round. Those pairings TIE, and the difference between
them is real anyway, because the query's non-core substituents hang off
specific core atoms and therefore land in different places. So ties are not
broken here: `mcs_map_detail` returns the whole tie set and lets the caller
resolve it with the full molecule (`transplant.py` embeds under each tied
pairing and keeps the lowest-clash result, splitting one conformer budget
across them so cost stays flat).

Usage:
  from mcs_pairing import mcs_map, mcs_map_detail, mcs_size
"""
from __future__ import annotations

import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, rdFMCS

RDLogger.DisableLog("rdApp.*")

MCS_TIMEOUT = 5
MAX_MAPPINGS = 64        # per side
PROBE_CONFS = 4
PROBE_SEED = 0xC0FFEE
PROBE_ATTEMPTS = 200     # bounded: an unbounded embed has hung for 70 min here
TIE_RMS = 0.05           # A; within this of the best counts as a tie
MIN_MCS = 3


def mcs_pattern(q: Chem.Mol, t: Chem.Mol, timeout: int = MCS_TIMEOUT):
    """(pattern, n_atoms) for the MCS of q and t, or (None, 0).

    Identical settings to the original `transplant.py::mcs_map`, so the MCS
    itself -- and therefore template selection -- is unchanged by this fix.
    """
    r = rdFMCS.FindMCS([q, t], ringMatchesRingOnly=True,
                       completeRingsOnly=True, matchValences=False,
                       bondCompare=rdFMCS.BondCompare.CompareOrderExact,
                       atomCompare=rdFMCS.AtomCompare.CompareElements,
                       timeout=timeout)
    if r.canceled or r.numAtoms < MIN_MCS or not r.smartsString:
        return None, 0
    patt = Chem.MolFromSmarts(r.smartsString)
    if patt is None:
        return None, 0
    return patt, int(r.numAtoms)


def mcs_size(q: Chem.Mol, t: Chem.Mol, timeout: int = MCS_TIMEOUT) -> int:
    """n_mcs only, for the template-SELECTION loop.

    ⭐ Selection ranks templates on MCS size and never uses the mapping, so it
    must not pay for the geometry work. This is also cheaper than the function
    it replaces there: two `HasSubstructMatch` calls instead of two full
    `GetSubstructMatch` calls, with the same usability gate.
    """
    patt, n = mcs_pattern(q, t, timeout)
    if patt is None:
        return 0
    if not q.HasSubstructMatch(patt) or not t.HasSubstructMatch(patt):
        return 0
    return n


def kabsch_rmsd(A: np.ndarray, B: np.ndarray) -> float:
    """RMSD of A onto B after optimal rigid superposition (no reflection).

    Equals what `rdMolAlign.AlignMol` reports for the same atom map, without
    copying an RDKit molecule per candidate.
    """
    Ac = A - A.mean(axis=0)
    Bc = B - B.mean(axis=0)
    V, _S, Wt = np.linalg.svd(Ac.T @ Bc)
    d = float(np.sign(np.linalg.det(V @ Wt)))
    D = np.diag([1.0, 1.0, d])
    R = V @ D @ Wt
    diff = Ac @ R - Bc
    return float(np.sqrt(np.mean(np.sum(diff * diff, axis=1))))


def probe_conformers(q: Chem.Mol, n: int = PROBE_CONFS,
                     seed: int = PROBE_SEED):
    """Free conformers of the query, as coordinate arrays indexed like `q`.

    No `coordMap`, so this cannot hit the unbounded-embed hang; `maxAttempts`
    is set regardless.
    """
    qh = Chem.AddHs(Chem.Mol(q))
    ps = AllChem.ETKDGv3()
    ps.randomSeed = seed
    ps.maxIterations = PROBE_ATTEMPTS
    cids = list(AllChem.EmbedMultipleConfs(qh, numConfs=n, params=ps))
    if not cids:
        ps2 = AllChem.ETKDGv3()
        ps2.randomSeed = seed
        ps2.useRandomCoords = True
        ps2.maxIterations = PROBE_ATTEMPTS
        cids = list(AllChem.EmbedMultipleConfs(qh, numConfs=n, params=ps2))
    if not cids:
        return []
    try:
        AllChem.MMFFOptimizeMoleculeConfs(qh, maxIters=400)
    except Exception:  # noqa: BLE001
        pass
    # AddHs appends hydrogens, so heavy-atom indices still match `q`.
    heavy = Chem.RemoveAllHs(qh)
    assert heavy.GetNumAtoms() == q.GetNumAtoms(), (
        "heavy-atom count changed through AddHs/RemoveAllHs: %d vs %d"
        % (heavy.GetNumAtoms(), q.GetNumAtoms()))
    return [heavy.GetConformer(c).GetPositions() for c in
            range(heavy.GetNumConformers())]


def correspondences(q: Chem.Mol, t: Chem.Mol, patt: Chem.Mol,
                    max_mappings: int = MAX_MAPPINGS, full: bool = False):
    """Distinct (q_idx, t_idx) correspondences the MCS pattern admits.

    `full=False` takes ONE query match per distinct match image and enumerates
    the template side, which the module docstring shows is complete.
    `full=True` enumerates the whole product, for the audit to check that.

    ⛔ `heads` must be one per distinct IMAGE, not simply `mqs[:1]`: the
    pattern can match the query in several different places, and a single head
    silently drops the correspondences at the others.
    """
    mqs = q.GetSubstructMatches(patt, uniquify=False, maxMatches=max_mappings)
    mts = t.GetSubstructMatches(patt, uniquify=False, maxMatches=max_mappings)
    if not mqs or not mts:
        return [], {"capped": False, "n_mq": 0, "n_mt": 0,
                    "n_images": 0}
    images, heads = set(), []
    for mq in mqs:
        img = frozenset(mq)
        if img not in images:
            images.add(img)
            heads.append(mq)
    meta = {"capped": (len(mqs) >= max_mappings or len(mts) >= max_mappings),
            "n_mq": len(mqs), "n_mt": len(mts), "n_images": len(heads)}
    if full:
        heads = mqs
    seen, out = set(), []
    for mq in heads:
        for mt in mts:
            pairs = tuple(sorted(zip(mq, mt)))
            if pairs in seen:
                continue
            seen.add(pairs)
            out.append(pairs)
    return out, meta


def mcs_map_detail(q: Chem.Mol, t: Chem.Mol, probe=None,
                   timeout: int = MCS_TIMEOUT, tie_rms: float = TIE_RMS,
                   full: bool = False):
    """Score every MCS correspondence geometrically and return the tie set.

    `probe` may be a list of coordinate arrays indexed like `q`, so a caller --
    the audit -- can judge the identical geometry with a different instrument.
    """
    out = {"n_mcs": 0, "pairs": [], "tied": [], "n_map": 0, "n_tied": 0,
           "rms_best": float("nan"), "rms_firstzip": float("nan"),
           "capped": False, "scored": False, "why": ""}
    patt, n_mcs = mcs_pattern(q, t, timeout)
    if patt is None:
        out["why"] = "no_mcs"
        return out
    cands, meta = correspondences(q, t, patt, full=full)
    out.update(n_mcs=n_mcs, n_map=len(cands), capped=meta["capped"])
    if not cands:
        out["why"] = "no_substructure_match"
        return out

    # The pairing the OLD code would have shipped, kept for the diagnostic.
    mq0 = q.GetSubstructMatch(patt)
    mt0 = t.GetSubstructMatch(patt)
    firstzip = tuple(sorted(zip(mq0, mt0))) if mq0 and mt0 else None

    tpos = t.GetConformer().GetPositions()
    confs = probe if probe is not None else probe_conformers(q)
    if not confs:
        # No geometry available: ship the first correspondence rather than
        # fail, and say so, so a caller can tell this apart from a real score.
        out.update(pairs=list(cands[0]), tied=[list(c) for c in cands],
                   n_tied=len(cands), why="no_probe_conformer")
        return out

    scored = []
    for pairs in cands:
        qi = [a for a, _b in pairs]
        ti = [b for _a, b in pairs]
        B = tpos[ti]
        vals = [kabsch_rmsd(np.asarray(P)[qi], B) for P in confs]
        scored.append((float(np.median(vals)), pairs))
    scored.sort(key=lambda x: (x[0], x[1]))

    best = scored[0][0]
    tied = [p for s, p in scored if s <= best + tie_rms]
    if firstzip is not None:
        for s, p in scored:
            if p == firstzip:
                out["rms_firstzip"] = round(s, 4)
                break
    out.update(pairs=list(scored[0][1]), tied=[list(p) for p in tied],
               n_tied=len(tied), rms_best=round(best, 4), scored=True)
    return out


def mcs_map(q: Chem.Mol, t: Chem.Mol, timeout: int = MCS_TIMEOUT):
    """(n_mcs, [(q_idx, t_idx)]) for the geometrically best pairing, or (0, []).

    Drop-in replacement for the old `transplant.py::mcs_map`.
    """
    d = mcs_map_detail(q, t, timeout=timeout)
    if d["n_mcs"] < MIN_MCS or not d["pairs"]:
        return 0, []
    return d["n_mcs"], d["pairs"]
