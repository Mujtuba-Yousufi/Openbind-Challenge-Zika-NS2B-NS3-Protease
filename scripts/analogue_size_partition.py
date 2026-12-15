"""Where the crystal instrument's disagreement sits: by best-analogue group and by size.

Reproduces the two tables in PLAN.md Finding 252 (by the deposition group of each
compound's best active-site template) and Finding 253 (by the blinded compound's own
heavy-atom count) from files on disk, so neither is a transcribed number.

Inputs (all read-only):
  data/cofold_prod/crystal_core_submission_{arb3,px,of3}_site0.csv   d_core per engine
  data/template_coverage_protease.csv                                heavy atoms per compound
  data/library/library.csv                                           deposit (release) date

Group rule: the entry code is the part of `template` before the first underscore.
`9RM4/9RM6/9RM7` were added by extend_template_library.py, which writes no date; they
were RELEASED 2025-07-23, after the engines' 2025-06-30 cutoff, so they are their own
group and are NOT a missing fact.

"Neither engine near the analogue" = Protenix d_core >= 1.5 A AND OpenFold3-OB d_core
>= 1.5 A, both measured (status ok).

Writes data/anchor/analogue_size_partition.csv (one row per measured compound).
"""
import csv
import io
import pathlib
import statistics

P = pathlib.Path(__file__).resolve().parents[1]
CP = P / "data/cofold_prod"
NEW = ("9RM4", "9RM6", "9RM7")
GROUP_ORDER = ["2022/2023", "2024-05-08", "2025-02-26", "2025-03-05", "2025-04-23", "9RM*"]
SIZE_BINS = [(0, 12), (12, 16), (16, 20), (20, 24), (24, 28), (28, 99)]


def rows(path, key):
    with io.open(path, encoding="utf-8") as fh:
        return {r[key]: r for r in csv.DictReader(fh)}


arb = rows(CP / "crystal_core_submission_arb3_site0.csv", "name")
px = rows(CP / "crystal_core_submission_px_site0.csv", "name")
of3 = rows(CP / "crystal_core_submission_of3_site0.csv", "name")
cov = rows(P / "data/template_coverage_protease.csv", "Molecule_Name")
lib = rows(P / "data/library/library.csv", "entry")


def group_of(template):
    entry = template.split("_")[0]
    if entry in NEW:
        return "9RM*"
    if entry not in lib:
        raise KeyError("template entry %s is not in library.csv" % entry)  # must raise, F242
    date = lib[entry]["deposit_date"]
    if not date:
        raise KeyError("library entry %s has no deposit_date" % entry)
    return date if date in GROUP_ORDER else ("2022/2023" if date < "2024" else date)


meas = []
for name, r in sorted(arb.items()):
    if r["status"] != "ok":
        continue
    d = float(r["d_core"])
    dpx = float(px[name]["d_core"]) if px[name]["status"] == "ok" else float("nan")
    dof = float(of3[name]["d_core"]) if of3[name]["status"] == "ok" else float("nan")
    neither = (dpx >= 1.5) and (dof >= 1.5)  # NaN compares False, so unmeasured is not "neither"
    entry = r["template"].split("_")[0]
    meas.append(dict(name=name, group=group_of(r["template"]), ha=int(cov[name]["heavy_atoms"]),
                     analogue_ha=int(lib[entry]["n_heavy"]),
                     frac=float(r["frac_measured"]), mcs_frac=float(cov[name]["mcs_frac"]),
                     d_core=d, d_px=dpx, d_of3=dof, neither=neither))

with io.open(P / "data/anchor/analogue_size_partition.csv", "w", encoding="utf-8", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(meas[0]))
    w.writeheader()
    w.writerows(meas)


def table(label, keyfn, order):
    print(label)
    print("  %-12s %4s %7s %9s %9s %9s %8s %8s" %
          ("bin", "n", "med frac", "<1.5 A", ">=2 A", ">=3 A", "of >=2", "neither"))
    tot2 = sum(1 for m in meas if m["d_core"] >= 2.0)
    for b in order:
        s = [m for m in meas if keyfn(m) == b]
        if not s:
            print("  %-12s %4d" % (b, 0))
            continue
        lt15 = sum(1 for m in s if m["d_core"] < 1.5)
        ge2 = sum(1 for m in s if m["d_core"] >= 2.0)
        ge3 = sum(1 for m in s if m["d_core"] >= 3.0)
        nei = sum(1 for m in s if m["neither"])
        print("  %-12s %4d %8.2f %4d(%2.0f%%) %4d(%2.0f%%) %9d %7.0f%% %8d" %
              (b, len(s), statistics.median(m["frac"] for m in s), lt15, 100 * lt15 / len(s),
               ge2, 100 * ge2 / len(s), ge3, 100 * ge2 / tot2, nei))
    print("  %-12s %4d %8s %9d %9d %9d %8s %8d" %
          ("ALL", len(meas), "", sum(1 for m in meas if m["d_core"] < 1.5),
           sum(1 for m in meas if m["d_core"] >= 2.0), sum(1 for m in meas if m["d_core"] >= 3.0),
           "", sum(1 for m in meas if m["neither"])))
    print()


print("measured compounds: %d (status ok in the shipped arb3 table)" % len(meas))
print()
table("F252  BY BEST-ANALOGUE GROUP", lambda m: m["group"], GROUP_ORDER)


def size_bin(m):
    for lo, hi in SIZE_BINS:
        if lo <= m["ha"] < hi:
            return "%d-%d" % (lo, hi - 1) if hi < 99 else ">=%d" % lo
    raise ValueError(m["ha"])


order = ["%d-%d" % (lo, hi - 1) if hi < 99 else ">=%d" % lo for lo, hi in SIZE_BINS]
table("F253  BY BLINDED COMPOUND HEAVY ATOMS", size_bin, order)

small = [m for m in meas if m["ha"] <= 15]
cond = [m for m in meas if m["d_core"] >= 2.0]
older = [m for m in meas if m["group"] in ("2024-05-08", "2025-02-26", "2025-03-05")]
print("<= 15 heavy atoms: %d compounds (%.0f%% of measured); condemned among them %d of %d" %
      (len(small), 100 * len(small) / len(meas), sum(1 for m in small if m["d_core"] >= 2.0), len(cond)))
print("older three groups: %d compounds hold %d of the %d condemned" %
      (len(older), sum(1 for m in older if m["d_core"] >= 2.0), len(cond)))
print("condemned median heavy atoms %.1f; share <= 16 HA: condemned %.0f%%, all measured %.0f%%" %
      (statistics.median(m["ha"] for m in cond),
       100 * sum(1 for m in cond if m["ha"] <= 16) / len(cond),
       100 * sum(1 for m in meas if m["ha"] <= 16) / len(meas)))
print()

# SIZE IS CONFOUNDED WITH GROUP: fragments sit mostly in the older groups, so the two tables
# above are not two independent findings. Cross them.
print("GROUP x SIZE  (n / condemned d_core >= 2 A):")
print("  %-12s %16s %16s   median HA" % ("group", "<= 15 HA", "> 15 HA"))
for g in GROUP_ORDER:
    s = [m for m in meas if m["group"] == g]
    lo = [m for m in s if m["ha"] <= 15]
    hi = [m for m in s if m["ha"] > 15]
    f = lambda x: ("%3d / %3d (%3.0f%%)" % (len(x), sum(1 for m in x if m["d_core"] >= 2.0),
                                           100 * sum(1 for m in x if m["d_core"] >= 2.0) / len(x))
                   if x else "%16s" % "0")
    print("  %-12s %16s %16s   %.0f" % (g, f(lo), f(hi), statistics.median(m["ha"] for m in s)))
print("  %-12s %16s %16s" % ("ALL", "%d / %d" % (len(small), sum(1 for m in small if m["d_core"] >= 2.0)),
                            "%d / %d" % (len(meas) - len(small),
                                         sum(1 for m in meas if m["ha"] > 15 and m["d_core"] >= 2.0))))
g23 = [m for m in meas if m["group"] in ("2025-02-26", "2025-03-05")]
both = [m for m in g23 if m["ha"] <= 15]
union = {m["name"] for m in small} | {m["name"] for m in g23}
cu = sum(1 for m in meas if m["name"] in union and m["d_core"] >= 2.0)
print("2025-02-26 + 2025-03-05: %d compounds, %d condemned; of the %d fragments, %d are in these groups" %
      (len(g23), sum(1 for m in g23 if m["d_core"] >= 2.0), len(small), len(both)))
print("union (fragment OR 2025-02/03 group): %d compounds (%.0f%% of measured) hold %d of the %d condemned" %
      (len(union), 100 * len(union) / len(meas), cu, len(cond)))
print()

# Is the fragment story just 'a small query inside a bigger analogue'?  Compare sizes.
print("QUERY vs ANALOGUE SIZE (heavy atoms; the analogue is the best active-site template):")
for label, sel in (("condemned fragments (<= 15 HA)", [m for m in cond if m["ha"] <= 15]),
                   ("condemned, all sizes", cond),
                   ("neither engine near", [m for m in meas if m["neither"]]),
                   ("all measured", meas)):
    qh = [m["ha"] for m in sel]
    ah = [m["analogue_ha"] for m in sel]
    big = sum(1 for a, q in zip(ah, qh) if a >= q + 4)
    print("  %-30s n=%3d  median query %.1f  analogue %.1f  analogue >= query+4: %d (%.0f%%)" %
          (label, len(sel), statistics.median(qh), statistics.median(ah), big, 100 * big / len(sel)))
