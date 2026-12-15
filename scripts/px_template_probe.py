"""Does Protenix's template path yield ANY template for this target? No.

CPU-only probe, no GPU and no submission slot. It exercises every stage of the
template pipeline except the model itself: hmmsearch hit parsing, the
date/duplicate/length prefilter, mmCIF fetching from PDBe and the kalign
realignment. Run it before spending a GPU-day on a templated re-run.

RESULT (2026-12-04, PLAN.md Finding 173): **0 templates on both chains**, and
the zero is robust to the two knobs that could have caused it.

  chain B (NS3 protease, 1477 hmmsearch hits)
    cutoff 2021-09-30, cap 20  -> 0 templates (245 date, 31 duplicate, 11 align)
    cutoff 2021-09-30, cap 400 -> 0 templates   (identical counts: not the cap)
    cutoff 2025-06-30, cap 20  -> 0 templates (45 duplicate, 11 align)
    cutoff 2025-06-30, cap 400 -> 0 templates   (identical: not the date either)

  chain A (NS2B cofactor, 802 hits) -> 0 templates in every configuration
    (224 "too short" -- it is a 46 aa peptide -- plus 42-60 duplicates)

The binding constraint is the ANTI-LEAKAGE DUPLICATE GUARD, not configuration:

    protenix/data/template/template_utils.py, TemplateHitFilter._assess_hit
    if t_seq in query_seq and len_ratio > 0.95:
        raise DuplicateError("Hit is a large duplicate of the query.")

Our query is the canonical ZIKV NS2B-NS3 construct, so every protease chain
hmmsearch finds is an exact subsequence of it at >= 95 % length. The guard
exists to stop a model being handed itself, and on a target with 100+
near-identical depositions it removes every usable template. Letting them
through means patching that guard, in service of a receptor already at
lDDT-LP 0.9786.

Two silent-no-op traps found on the way here, both of which would have produced
an exit-0 run with no templates and no warning:

  1. `release_date_cache.json` is NOT asserted -- `_parse_release_dates`
     returns {} for a missing file, and the filter then rejects EVERY hit with
     "date unknown". Build the cache (scripts/px_template_dates.py).
  2. `update_template_info` only searches when the MSA directory contains
     literally `pairing.a3m` or `non_pairing.a3m`. Ours are
     `colabfold_paired.a3m` / `colabfold_main.a3m`, so `--use_template` alone
     sets no `templatesPath` and the run is silently template-free. Set
     `templatesPath` explicitly per proteinChain.

Usage (WSL, the px env; needs scripts/px_template_dates.py run first):
  python px_template_probe.py            # stock: cutoff 2021-09-30, cap 20
  python px_template_probe.py 2025-06-30 400
"""
from __future__ import annotations

import collections
import logging
import sys

logging.disable(logging.INFO)

from protenix.data.template.template_parser import HmmsearchA3MParser
from protenix.data.template.template_utils import TemplateHitFeaturizer

KALIGN = "<WSLHOME>/.local/share/mamba/envs/tmplsearch/bin/kalign"
MSA = "<WSLHOME>/of3_work/msa/%s/hmmsearch.a3m"
DATES = "<WSLHOME>/common/release_date_cache.json"
OBSOLETE = "<WSLHOME>/common/obsolete_to_successor.json"

SEQ = {
    "A": "SMGKSVDMYIERAGDITWEKDAEVTGNSPRLDVALDESGDFSLVEE",
    "B": ("MKEVKKGETTDGVYRVMTRRLLGSTQVGVGVMQEGVFHTMWHVTKGAALRSGEGRLDPYWGDVKQDLV"
          "SYCGPWKLDAAWDGLSEVQLLAVPPGERAKNIQTLPGIFKTKDGDIGAVALDYPAGTSGSPILDKCGR"
          "VIGLYGNGVVIKNGSYVSAITQGKREEETPVE"),
}


def classify(msgs):
    cats = collections.Counter()
    for m in msgs:
        if "after cutoff" in m:
            cats["date after cutoff"] += 1
        elif "duplicate" in m:
            cats["duplicate of query"] += 1
        elif "Align ratio" in m:
            cats["align ratio too low"] += 1
        elif "too short" in m:
            cats["template too short"] += 1
        elif "date unknown" in m:
            cats["release date unknown"] += 1
        else:
            cats["other: " + m[:60]] += 1
    return cats


def run(chain: str, cutoff: str, cap: int) -> int:
    feat = TemplateHitFeaturizer(
        mmcif_dir="<WSLHOME>/mmcif",
        template_cache_dir="<WSLHOME>/mmcif_cache",
        max_hits=4,
        kalign_binary_path=KALIGN,
        max_template_date=cutoff,
        release_dates_path=DATES,
        obsolete_pdbs_path=OBSOLETE,
        _shuffle_top_k_prefiltered=None,
        _max_template_candidates_num=cap,
        fetch_remote=True,
    )
    assert feat._release_dates, (
        "release_dates is EMPTY -- every hit will be rejected 'date unknown' "
        "and the run would be a silent no-op. Run scripts/px_template_dates.py."
    )
    a3m = open(MSA % chain).read()
    hits = HmmsearchA3MParser.parse(query_seq=SEQ[chain], a3m_str=a3m,
                                   skip_first=False)
    res, _ = feat.get_templates(sequence_uid=SEQ[chain],
                                query_sequence=SEQ[chain], hits=hits,
                                max_template_date=None)
    msgs = list(res.warnings or []) + list(res.errors or [])
    print("chain %s  cutoff %s  cap %-4d  hits %4d  TEMPLATES %d  rejected %d"
          % (chain, cutoff, cap, len(hits), len(res.features), len(msgs)))
    for k, v in classify(msgs).most_common():
        print("     %-24s %d" % (k, v))
    for t in res.features[:6]:
        print("     PASSED -> %s" % getattr(t, "name", "?"))
    return len(res.features)


def main() -> int:
    cutoff = sys.argv[1] if len(sys.argv) > 1 else "2021-09-30"
    cap = int(sys.argv[2]) if len(sys.argv) > 2 else 20
    total = sum(run(ch, cutoff, cap) for ch in ("B", "A"))
    print()
    print("templates available for this target: %d" % total)
    print("  (0 means the templated re-run would differ from the "
          "template-free one by NOTHING -- do not spend the GPU time)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
