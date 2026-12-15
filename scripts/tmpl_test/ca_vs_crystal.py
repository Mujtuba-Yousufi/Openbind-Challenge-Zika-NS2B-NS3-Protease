"""Is there a receptor defect for a template to fix?

of3 templates are POLYMER-only, so they cannot place the ligand directly -- they
can only change the receptor the ligand is docked into. So measure the receptor
against crystal truth in both arms. If the template-free receptor is already
near-native, this arm has no mechanism and can be ruled out on geometry alone
([[rule-out-an-arm-by-geometry-first]]).

Two references, both from the aligned library:
  7I9J  -- the template itself (the on arm is expected to match it; that is the
           positive control that the template is being used, not evidence of merit)
  other -- an independent closed-conformation crystal, the honest reference.

Residue pairing is by best sequence OFFSET on residue names, never by raw
residue number ([[residue-number-pairing-blind-to-offset]]), and the fit is
gated on the match fraction.
"""
import glob

import numpy as np

AA3to1 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
    "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
    "TYR": "Y", "VAL": "V",
}
LIB = "data/library/aligned"
W = "<WSLHOME>/of3_work"


def read_ca(path):
    """{chain: [(resnum, aa1, xyz)]} for CA atoms of standard residues."""
    out = {}
    seen = set()
    for l in open(path):
        if not l.startswith("ATOM") or l[12:16] != " CA ":
            continue
        rn = l[17:20].strip()
        if rn not in AA3to1:
            continue
        ch = l[21]
        num = int(l[22:26])
        if (ch, num) in seen:
            continue
        seen.add((ch, num))
        out.setdefault(ch, []).append(
            (num, AA3to1[rn], (float(l[30:38]), float(l[38:46]), float(l[46:54])))
        )
    return {k: sorted(v) for k, v in out.items()}


def kabsch_rmsd(P, Q):
    pc, qc = P.mean(0), Q.mean(0)
    H = (P - pc).T @ (Q - qc)
    U, _, Vt = np.linalg.svd(H)
    D = np.diag([1.0, 1.0, np.sign(np.linalg.det(Vt.T @ U.T))])
    R = Vt.T @ D @ U.T
    Pf = (R @ (P - pc).T).T + qc
    return float(np.sqrt(((Pf - Q) ** 2).sum(axis=1).mean()))


def pair_chain(pred, ref):
    """Pair one chain's residues by the offset that best matches residue names."""
    pseq = {n: (a, x) for n, a, x in pred}
    best = (0, -1)
    for off in range(-2000, 2001):
        m = sum(
            1
            for n, a, _ in ref
            if n + off in pseq and pseq[n + off][0] == a
        )
        if m > best[1]:
            best = (off, m)
    off, m = best
    P, Q = [], []
    for n, a, x in ref:
        if n + off in pseq and pseq[n + off][0] == a:
            P.append(pseq[n + off][1])
            Q.append(x)
    frac = m / max(1, len(ref))
    return np.array(P), np.array(Q), off, frac


def score(pred_path, ref_path):
    pred, ref = read_ca(pred_path), read_ca(ref_path)
    P, Q, info = [], [], []
    for ch in sorted(set(pred) & set(ref)):
        p, q, off, frac = pair_chain(pred[ch], ref[ch])
        if frac < 0.5:
            info.append("%s:SKIP(frac=%.2f)" % (ch, frac))
            continue
        P.append(p)
        Q.append(q)
        info.append("%s:n=%d,off=%+d,frac=%.2f" % (ch, len(p), off, frac))
    if not P:
        return None, " ".join(info)
    return kabsch_rmsd(np.vstack(P), np.vstack(Q)), " ".join(info)


refs = {"7I9J(template)": f"{LIB}/7I9J.pdb"}
others = [p for p in sorted(glob.glob(f"{LIB}/*.pdb")) if "7I9J" not in p]
if others:
    refs["%s(independent)" % others[0].split("/")[-1][:-4]] = others[0]

for arm in ("tmpl_off", "tmpl_onraw"):
    poses = sorted(glob.glob(f"{W}/{arm}/**/*_model.pdb", recursive=True))
    print("\n=== %s  (%d poses)" % (arm, len(poses)))
    for label, ref in refs.items():
        vals = []
        for p in poses:
            r, info = score(p, ref)
            if r is not None:
                vals.append(r)
        if vals:
            print(
                "  CA-RMSD vs %-22s  median %5.2f A   range %5.2f - %5.2f   [%s]"
                % (label, float(np.median(vals)), min(vals), max(vals), info)
            )
        else:
            print("  CA-RMSD vs %-22s  NO PAIRING  [%s]" % (label, info))
