"""Does the shipped pose's amine anchor match the anchor of its best crystal analogue?  (PLAN.md F249)

For each blinded compound that carries a basic nitrogen:
  shipped anchor   = which of NS2B-Asp83 / NS3-Asp129 its closest basic N sits within 4.0 A of
                     (data/anchor/anchor_arb3.csv, written by anchor_check.py), else "none"
  analogue anchor  = the same question asked of the best active-site template ligand's closest
                     basic N (data/anchor/public_anchor_survey.csv, written by anchor_survey.py);
                     "unknown" if that template has no basic N within 4.0 A of Asp83/Asp129

and tally agreement.  A compound whose analogue anchor is unknown is not a disagreement.

Writes data/anchor/anchor_vs_analogue.csv.
"""
import collections
import csv
import io
import pathlib

P = pathlib.Path(__file__).resolve().parents[1]
CP = P / "data/cofold_prod"
CUT = 4.0
RES = {"A83": "NS2B-Asp83", "B129": "NS3-Asp129"}


def rows(path, key):
    with io.open(path, encoding="utf-8") as fh:
        return {r[key]: r for r in csv.DictReader(fh)}


anc = rows(P / "data/anchor/anchor_arb3.csv", "name")
core = rows(CP / "crystal_core_submission_arb3_site0.csv", "name")

# closest basic N per public ligand (the survey has one row per basic N)
per = {}
with io.open(P / "data/anchor/public_anchor_survey.csv", encoding="utf-8") as fh:
    for r in csv.DictReader(fh):
        if r["has_basic"] != "1":
            continue
        d = float(r["d_N_carboxylate"])
        if r["entry"] not in per or d < float(per[r["entry"]]["d_N_carboxylate"]):
            per[r["entry"]] = r


def analogue_anchor(entry):
    p = per.get(entry)
    if p is None or float(p["d_N_carboxylate"]) > CUT:
        return "unknown"
    return RES.get(p["entry_residue"].split("/")[0], "unknown")  # Asp75 etc. is not an anchor


out = []
for name, a in sorted(anc.items()):
    if a["status"] != "ok" or int(a["n_basic"] or 0) == 0 or core[name]["status"] != "ok":
        continue
    entry = core[name]["template"].split("_")[0]
    an = analogue_anchor(entry)
    ship = a["anchor"] if a["satisfied"] == "1" else "none"
    rel = "unknown" if an == "unknown" else ("same" if an == ship else "differ")
    out.append(dict(name=name, analogue_entry=entry, analogue_anchor=an, shipped_anchor=ship,
                    relation=rel, d_core=float(core[name]["d_core"])))

with io.open(P / "data/anchor/anchor_vs_analogue.csv", "w", encoding="utf-8", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(out[0]))
    w.writeheader()
    w.writerows(out)

same = [o for o in out if o["relation"] == "same"]
diff = [o for o in out if o["relation"] == "differ"]
unk = [o for o in out if o["relation"] == "unknown"]
print("amine compounds with a measured analogue: %d" % len(out))
print("  analogue anchor known and SAME as shipped: %d  %s" %
      (len(same), dict(collections.Counter(o["shipped_anchor"] for o in same))))
print("  analogue anchor known and DIFFERENT:       %d" % len(diff))
print("     shipped has no anchor:                  %d" % sum(1 for o in diff if o["shipped_anchor"] == "none"))
print("     shipped at the other acid:              %d" % sum(1 for o in diff if o["shipped_anchor"] != "none"))
print("  analogue anchor unknown (no basic N within %.1f A of Asp83/Asp129): %d" % (CUT, len(unk)))
for label, sel in (("differ", diff), ("differ, shipped unanchored", [o for o in diff if o["shipped_anchor"] == "none"])):
    print("  %-28s %2d, of which d_core >= 2 A: %2d  (names: %s)" % (
        label, len(sel), sum(1 for o in sel if o["d_core"] >= 2.0),
        " ".join("%s%s" % (o["name"][-3:], "" if o["d_core"] >= 2.0 else "[%.2f]" % o["d_core"]) for o in sel)))
