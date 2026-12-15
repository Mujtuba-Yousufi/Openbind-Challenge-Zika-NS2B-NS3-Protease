"""The control that makes the templates-on/off delta readable, per chain.

A paired on-vs-off difference is meaningless alone: of3's diffusion gives a
different structure every sample, so the question is not "did it move" but "did
it move MORE than the engine moves it anyway". Identical code, identical
quantity, three readings:

  WITHIN off : consecutive samples inside the templates-OFF pool  = floor
  WITHIN on  : consecutive samples inside the templates-ON pool   = floor
  ACROSS     : sample i off vs sample i on (paired, one knob)     = signal

Superposition is on NS3 (chain B) CA, the rigid core, so NS2B's own motion is
reported rather than absorbed into the fit.

  python scripts/tmpl_within_control.py <off_root> <on_root> [out.csv]
"""
from __future__ import annotations

import pathlib
import sys

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent / "tmpl_test"))
from pose_geom import deltas, parse  # noqa: E402

FIELDS = ("ca_A", "ca_B", "lig", "lig_raw")
LABEL = {"ca_A": "NS2B (chain A) CA", "ca_B": "NS3 (chain B) CA",
         "lig": "LIGAND in pocket (NS3-fit)", "lig_raw": "ligand, raw frames"}
GROUPS = (("within_off", "WITHIN off pool (consecutive)"),
          ("within_on", "WITHIN on pool  (consecutive)"),
          ("across", "ACROSS on vs off (paired)"))


def samples(cdir: pathlib.Path) -> dict:
    out = {}
    for pdb in cdir.rglob("*_sample_*_model.pdb"):
        out[int(pdb.name.rsplit("_sample_", 1)[1].split("_")[0])] = pdb
    return out


def main(off_root: str, on_root: str, out_csv=None) -> int:
    off, on = pathlib.Path(off_root), pathlib.Path(on_root)
    acc = {g: {f: [] for f in FIELDS} for g, _ in GROUPS}
    rows = []
    nc = 0
    for d in sorted(p for p in off.iterdir() if p.is_dir()):
        twin = on / d.name
        if not twin.is_dir():
            continue
        sa, sb = samples(d), samples(twin)
        ks = sorted(set(sa) & set(sb))
        if not ks:
            continue
        pa = {k: parse(sa[k]) for k in ks}       # parse once per pose
        pb = {k: parse(sb[k]) for k in ks}
        nc += 1
        prs = {
            "across": [(pa[k], pb[k]) for k in ks],
            "within_off": [(pa[ks[i]], pa[ks[i + 1]]) for i in range(len(ks) - 1)],
            "within_on": [(pb[ks[i]], pb[ks[i + 1]]) for i in range(len(ks) - 1)],
        }
        row = {"name": d.name}
        for g, _ in GROUPS:
            got = [r for r in (deltas(x, y) for x, y in prs[g]) if r]
            if not got:
                continue
            for f in FIELDS:
                v = float(np.median([r[f] for r in got]))
                acc[g][f].append(v)
                row[g + "_" + f] = v
        rows.append(row)

    print("compounds compared: %d" % nc)
    for f in FIELDS:
        print("\n%s:" % LABEL[f])
        m = {}
        for g, name in GROUPS:
            v = np.array(acc[g][f])
            m[g] = float(np.median(v))
            print("  %-30s median %6.3f A   (p25 %.3f, p75 %.3f)"
                  % (name, m[g], np.percentile(v, 25), np.percentile(v, 75)))
        floor = max(m["within_off"], m["within_on"])
        print("  -> signal / floor = %.3f / %.3f = %.2fx"
              % (m["across"], floor, m["across"] / floor))
        # The floor test is only valid for an UNPAIRED comparison. For the
        # ligand, scripts/tmpl_pairing_test.py showed sample i of each arm
        # shares a diffusion noise draw (same-index 2.11x closer than
        # cross-index, 60/60 compounds), so the paired across number already
        # has that noise removed and being below the within-run spread is
        # EXPECTED, not a null. Do not read it as one.
        if m["across"] <= floor:
            print("  -> across < within. For a PAIRED quantity this is "
                  "expected (noise removed), NOT a null; for an unpaired one "
                  "it means not distinguishable. Check tmpl_pairing_test.py.")
        if m["within_on"] < 0.5 * m["within_off"]:
            print("  => VARIANCE COLLAPSE: templates cut the within-run spread "
                  "%.2fx (%.3f -> %.3f A)"
                  % (m["within_off"] / m["within_on"],
                     m["within_off"], m["within_on"]))

    if out_csv:
        cols = ["name"] + [g + "_" + f for g, _ in GROUPS for f in FIELDS]
        with open(out_csv, "w", newline="", encoding="utf-8") as fh:
            fh.write(",".join(cols) + "\n")
            for r in rows:
                fh.write(",".join("%.4f" % r[c] if c in r and c != "name"
                                  else str(r.get(c, "")) for c in cols) + "\n")
        print("\nwrote", out_csv)
    return 0


raise SystemExit(main(*sys.argv[1:4]))
