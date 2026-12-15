"""Compare the crystal-core re-read of each ASSEMBLED Group D archive with its base's reading.

Group D (PREREG_px_b2_group_swap.md section 8) swaps ten compounds into `arb3` and into `arb4`. The
build's own stop rules compare files by md5; this check goes one step further and reads the
ASSEMBLED archives back through the production instrument (`crystal_core_check.py`), so the file
that would ship is the file that was selected ([[check-must-read-the-value-not-a-copy]]).

Expected, and asserted (any failure aborts with a non-zero exit):
  * exactly the ten filed compounds differ from the base's table, and no other row;
  * each moved row reads the manifest's `d_core` and `frac` (|difference| < 0.0011);
  * the template is unchanged on all ten, and each re-read still AGREES (d_core < 1.5 A,
    frac >= 0.6);
  * the other 390 rows are identical on every column.

Inputs (written by the Group D build and by `crystal_core_check.py --sub <archive>`):
  data/cofold_prod/crystal_core_submission_{arb3,arb4}_site0.csv           (the bases)
  data/cofold_prod/crystal_core_submission_{arb3,arb4}_poolD_site0.csv     (the assembled archives)
  data/cofold_prod/submission_{arb3,arb4}_poolD_manifest.csv               (the ten picks)

Usage:  .venv/Scripts/python.exe -I scripts/poolD_reread_check.py
"""
import csv
import io
import pathlib
import sys

CP = pathlib.Path(__file__).resolve().parent.parent / "data/cofold_prod"
TEN = ["blind_challenge_" + n for n in "027 029 043 045 087 091 095 137 147 362".split()]


def rd(name):
    return list(csv.DictReader(io.open(CP / name, encoding="utf-8")))


def main() -> int:
    for base, arch in (("arb3", "arb3_poolD"), ("arb4", "arb4_poolD")):
        b = {r["name"]: r for r in rd("crystal_core_submission_%s_site0.csv" % base)}
        a = {r["name"]: r for r in rd("crystal_core_submission_%s_site0.csv" % arch)}
        man = {r["name"]: r for r in rd("submission_%s_manifest.csv" % arch)}
        assert len(a) == len(b) == 400 and set(a) == set(b), (len(a), len(b))
        moved = sorted(n for n in a if a[n] != b[n])
        print("%s vs %s: %d rows differ" % (arch, base, len(moved)))
        assert moved == sorted(TEN), moved
        assert sorted(man) == sorted(TEN), sorted(man)
        worst = 0.0
        for n in TEN:
            assert a[n]["status"] == "ok" and b[n]["status"] == "ok", (n, a[n]["status"], b[n]["status"])
            assert a[n]["template"] == b[n]["template"] == man[n]["template"], "template changed: " + n
            dc, dm = float(a[n]["d_core"]), float(man[n]["pick_d_core"])
            fr, fm = float(a[n]["frac_measured"]), float(man[n]["frac"])
            worst = max(worst, abs(dc - dm), abs(fr - fm))
            print("  %s  base %.3f -> %.3f (manifest %.3f)  frac %.3f (manifest %.3f)"
                  % (n[-3:], float(b[n]["d_core"]), dc, dm, fr, fm))
            assert dc < 1.5 and fr >= 0.6, "the re-read no longer agrees: " + n
        assert worst < 0.0011, worst
        unchanged = [n for n in a if n not in TEN]
        assert len(unchanged) == 390 and all(a[n] == b[n] for n in unchanged)
        print("  max |re-read - manifest| over the 10 rows = %.4f; the other 390 rows identical on every column"
              % worst)
    print("ALL CHECKS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
