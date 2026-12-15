"""Drop NS2B from a submission-format complex, leaving NS3 + LIG.

Why this exists. PLAN.md 7c established that the lDDT-PLI NaN band is
REFERENCE-driven: `SCRMSDScorer` selects the target's binding site at
`bs_radius = 4.0` while `LDDTPLIScorer` uses `6.0 + 4.0 = 10.0`, so a protein
chain whose nearest approach to the *reference* ligand falls between those radii
is kept by one scorer and dropped by the other, the chain mappings differ in
size, and the challenge's scorer raises ValueError -> NaN for every metric. Our
pose cannot fix that (moving the model's ligand rescued 0/4 cases; moving the
reference's rescued 4/4).

The one defence that does work is to ship NS3 only, which is what this does.
`data/nan/nan_diagnosis.json` has the configuration measured: for band entries
7IB3 and 7IAW, `m=ns3|r=auto` returns lDDT-PLI 1.000 and BiSyRMSD ~0 where
`m=auto|r=auto` returns NaN. The reference is NOT touched -- we do not control
the deposited structure.

The output layout matches `make_submission_pdb.py --protein-chains ns3`
exactly (NS3 -> chain A, LIG -> chain B), because that is the configuration
PREREG3's instrument qualification validated at a perfect pose (66/71 clearing
all three gates, worst lDDT-PLI 0.981).

NS3 is identified as the LONGEST protein chain, not by name. The construct is
NS2B ~46 aa and NS3 ~168 aa, so length separates them with a wide margin; a
name-based rule would be the residue-numbering trap of
[[residue-number-pairing-blind-to-offset]] in another costume.

Usage:
  python strip_to_ns3.py --in-dir preds/ --out-dir preds_ns3/
"""
from __future__ import annotations

import argparse
import pathlib
import sys

import gemmi

# NS2B cofactor is ~46 aa in this construct, NS3 protease domain ~168 aa.
# Used only as an assertion, not to choose the chain.
NS2B_MAX_LEN = 90
LIG_NAME = "LIG"


def strip_one(src: pathlib.Path, dst: pathlib.Path) -> dict:
    st = gemmi.read_structure(str(src))
    st.setup_entities()
    model = st[0]

    prot, lig_chain = [], None
    for ch in model:
        names = {res.name for res in ch}
        if names == {LIG_NAME}:
            lig_chain = ch.name
        else:
            prot.append((len(ch), ch.name))
    if lig_chain is None:
        return {"ok": False, "why": "no LIG chain"}
    if not prot:
        return {"ok": False, "why": "no protein chain"}

    prot.sort(reverse=True)
    ns3_len, ns3 = prot[0]
    dropped = [n for _l, n in prot[1:]]
    for l, n in prot[1:]:
        if l > NS2B_MAX_LEN:
            return {"ok": False,
                    "why": f"would drop chain {n} with {l} residues "
                           f"(> NS2B_MAX_LEN {NS2B_MAX_LEN})"}

    out = gemmi.Structure()
    out.spacegroup_hm = st.spacegroup_hm
    out.cell = st.cell
    m = gemmi.Model("1")
    for want, newname in ((ns3, "A"), (lig_chain, "B")):
        src_ch = model[want]
        nc = gemmi.Chain(newname)
        for res in src_ch:
            nc.add_residue(res)
        m.add_chain(nc)
    out.add_model(m)
    out.setup_entities()
    dst.parent.mkdir(parents=True, exist_ok=True)
    out.write_pdb(str(dst))
    return {"ok": True, "ns3": ns3, "ns3_len": ns3_len,
            "dropped": dropped, "lig": lig_chain}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--in-dir", required=True)
    ap.add_argument("--out-dir", required=True)
    args = ap.parse_args()

    src = pathlib.Path(args.in_dir).resolve()
    dst = pathlib.Path(args.out_dir).resolve()
    dst.mkdir(parents=True, exist_ok=True)

    files = sorted(src.glob("*.pdb"))
    print(f"{len(files)} complexes in {src}")
    ok, bad = 0, []
    lens = []
    for p in files:
        r = strip_one(p, dst / p.name)
        if r["ok"]:
            ok += 1
            lens.append(r["ns3_len"])
        else:
            bad.append((p.name, r["why"]))
    print(f"stripped to NS3 + LIG: {ok}/{len(files)}")
    if lens:
        print(f"  NS3 chain length: min {min(lens)} max {max(lens)}")
    if bad:
        print(f"  !! {len(bad)} refused:")
        for n, w in bad[:10]:
            print(f"     {n}: {w}")
        return 1
    print(f"wrote {dst}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
