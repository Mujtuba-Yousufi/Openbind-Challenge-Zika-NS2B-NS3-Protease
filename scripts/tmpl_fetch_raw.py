"""Fetch the raw RCSB depositions needed as OpenFold3 templates, and GATE them.

Only raw depositions work: a gemmi-rebuilt mmCIF is parsed, rejected, and the
run then completes with EXIT=0 and poses identical to templates-off
(PLAN.md Finding 156). So this script downloads the depositions untouched and
checks each one through of3's OWN metadata reader before any GPU time is spent.

Three gates per file, because each failure mode is silent downstream:
  1. `get_asym_id_to_canonical_seq_dict` must succeed  -- catches the letter
     entity ids and the missing `pdbx_poly_seq_scheme`.
  2. of3's OWN `CifDirectParser`, run with automatic chain selection exactly as
     the preprocessor will, must return a hit for BOTH query sequences at or
     above the engine's own `cif_direct_min_score`. This is why we do NOT
     hardcode `template_cif_chain_ids`: chain letters are per-deposition and a
     wrong letter is dropped silently. It also means a fused single-chain
     construct, where both query chains map onto one template chain, passes --
     as it should.

Run inside WSL with the of3 env's python:
    cd <WSLHOME>/of3_work && ./../.local/share/mamba/envs/of3/bin/python tmpl_fetch_raw.py
"""
from __future__ import annotations

import csv
import pathlib
import sys
import urllib.request

# The official challenge construct, from the challenge FASTA.
Q = {
    "A": "SMGKSVDMYIERAGDITWEKDAEVTGNSPRLDVALDESGDFSLVEE",
    "B": (
        "MKEVKKGETTDGVYRVMTRRLLGSTQVGVGVMQEGVFHTMWHVTKGAALRSGEGRLDPYWGDVKQDLVSY"
        "CGPWKLDAAWDGLSEVQLLAVPPGERAKNIQTLPGIFKTKDGDIGAVALDYPAGTSGSPILDKCGRVIGL"
        "YGNGVVIKNGSYVSAITQGKREEETPVE"
    ),
}
# of3's own default for CIF-direct acceptance (TemplatePreprocessorSettings
# .cif_direct_min_score). Gate on the engine's threshold, not a stricter one.
MIN_SCORE = 0.1
URL = "https://files.rcsb.org/download/%s.cif"

PROJ = "."
COVERAGE = f"{PROJ}/data/template_coverage.csv"
OUT = pathlib.Path("<WSLHOME>/of3_work/templates_raw")


def wanted_entries() -> list[str]:
    """The distinct best-MCS template entries across the blinded 400."""
    seen = []
    with open(COVERAGE, newline="") as fh:
        for row in csv.DictReader(fh):
            e = str(row["template_entries"]).replace(",", ";").replace(" ", ";")
            e = e.split(";")[0].strip().upper()
            if e and e not in seen:
                seen.append(e)
    return sorted(seen)


def check(path: pathlib.Path) -> tuple[bool, str]:
    """Gate with the ENGINE'S OWN parser, not a substitute for it.

    A hand-rolled substring check rejected 14 of 83 perfectly usable
    depositions: ZIKV NS2B-NS3 is often crystallised as ONE fused chain
    (the 5RH*/7G* fragment screens), where both query chains legitimately map
    onto the same template chain, and others have a truncated NS2B that is not
    a substring of the 46-mer. of3 runs kalign and tolerates both. Gating more
    strictly than the thing being gated throws away real data, so run
    CifDirectParser exactly as the preprocessor will -- automatic chain
    selection, the engine's own `cif_direct_min_score` -- and accept what it
    accepts.
    """
    from openfold3.core.data.io.sequence.template import CifDirectParser
    from openfold3.core.data.pipelines.preprocessing.template import _load_ciffile
    from openfold3.core.data.primitives.structure.metadata import (
        get_asym_id_to_canonical_seq_dict,
    )

    try:
        cf = _load_ciffile(str(path))
        amap = get_asym_id_to_canonical_seq_dict(cf)
    except Exception as e:  # noqa: BLE001
        return False, "metadata FAILED: %s: %s" % (type(e).__name__, e)

    parser = CifDirectParser(max_sequences=None, min_score_threshold=MIN_SCORE)
    picks = {}
    for qid, qseq in Q.items():
        try:
            hits = parser(
                cif_file_path=path,
                query_seq_str=qseq,
                chain_id_seq_map=amap,
                entry_id=path.stem,
                specified_chain_id=None,
            )
        except Exception as e:  # noqa: BLE001
            return False, "parser raised for %s: %s: %s" % (qid, type(e).__name__, e)
        if not hits:
            return False, "no template chain for %s (of3 found none)" % qid
        t = hits[0]
        if t.seq_id * t.q_cov < MIN_SCORE:
            return False, "%s scored %.3f < %.2f" % (qid, t.seq_id * t.q_cov, MIN_SCORE)
        picks[qid] = (str(t.chain_id), t.seq_id, t.q_cov)
    # Both query chains landing on the same template chain is CORRECT for a
    # fused single-chain construct, so it is reported, never rejected.
    same = " [fused: one template chain serves both]" if (
        picks["A"][0] == picks["B"][0]
    ) else ""
    return True, "A<-%s(id %.2f cov %.2f) B<-%s(id %.2f cov %.2f)%s" % (
        picks["A"][0], picks["A"][1], picks["A"][2],
        picks["B"][0], picks["B"][1], picks["B"][2], same,
    )


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    entries = wanted_entries()
    print("%d distinct best-MCS templates across the blinded 400" % len(entries))

    ok, bad = [], []
    for i, e in enumerate(entries, 1):
        p = OUT / ("%s.cif" % e)
        if not p.exists() or p.stat().st_size < 10000:
            try:
                with urllib.request.urlopen(URL % e, timeout=60) as r:
                    p.write_bytes(r.read())
            except Exception as exc:  # noqa: BLE001
                bad.append((e, "download failed: %s" % exc))
                print("  %3d/%d %-6s DOWNLOAD FAILED %s" % (i, len(entries), e, exc))
                continue
        good, msg = check(p)
        (ok if good else bad).append((e, msg))
        if not good or i <= 3:
            print("  %3d/%d %-6s %s  %s"
                  % (i, len(entries), e, "OK  " if good else "FAIL", msg))

    print("\nusable %d / %d" % (len(ok), len(entries)))
    if bad:
        print("REJECTED:")
        for e, m in bad:
            print("  %-6s %s" % (e, m))
    with open("<WSLHOME>/of3_work/templates_raw/GATE.tsv", "w") as fh:
        fh.write("entry\tusable\tdetail\n")
        for e, m in ok:
            fh.write("%s\t1\t%s\n" % (e, m))
        for e, m in bad:
            fh.write("%s\t0\t%s\n" % (e, m))
    return 0 if ok else 1


raise SystemExit(main())
