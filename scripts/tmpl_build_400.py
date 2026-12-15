"""Build the templates-ON query shards for the blinded 400.

One knob. Each shard is lifted VERBATIM from the production shard that scored
71.5 % and the ONLY change is the two template fields on each protein chain, so
any board move is attributable to templates and nothing else
([[comparison-needs-one-instrument]], [[gate-pass-rate-sets-the-swap-bar]]).

Template choice: the compound's own best-MCS holo entry from
`data/template_coverage.csv`. The receptor route is dead -- templates buy 0.06 A
of receptor on a receptor already 0.69 A from crystal truth (Finding 157) -- so
an analogue-matched template is the only version of this arm with a reason to
work: it conditions the diffusion trajectory on the holo structure of the
nearest known ligand.

`template_cif_chain_ids` is deliberately OMITTED. Chain letters are
per-deposition, a wrong letter is dropped silently, and 10 of these 83 entries
are FUSED single-chain constructs with no separate NS2B chain to name. Omitting
the field makes of3 run its own kalign and pick per query chain.

8 of the 83 entries fail the alignment-quality gate at seq_id 0.200 against
0.96+ for every other entry -- a misalignment, not a divergent homolog. Those
compounds fall back to the modal template and the substitution is logged.
"""
from __future__ import annotations

import csv
import json
import pathlib

W = pathlib.Path("<WSLHOME>/of3_work")
TD = W / "templates_raw"
PROJ = "."
COVERAGE = f"{PROJ}/data/template_coverage.csv"
FALLBACK = "7I9J"           # modal template, 72 compounds, seq_id 1.000
MIN_SEQ_ID = 0.90


def usable_entries() -> dict[str, float]:
    """{entry: min seq_id over the two query chains} from the fetch gate."""
    import re

    out = {}
    for line in (TD / "GATE.tsv").read_text().splitlines()[1:]:
        entry, ok, detail = line.split("\t")
        if ok != "1":
            continue
        ids = [float(x) for x in re.findall(r"id ([0-9.]+)", detail)]
        if ids:
            out[entry] = min(ids)
    return out


def main() -> int:
    gate = usable_entries()
    good = {e for e, s in gate.items() if s >= MIN_SEQ_ID}
    print("templates: %d fetched, %d pass seq_id >= %.2f" % (len(gate), len(good), MIN_SEQ_ID))
    assert FALLBACK in good, "the fallback template itself fails the gate"

    want = {}
    with open(COVERAGE, newline="") as fh:
        for row in csv.DictReader(fh):
            e = str(row["template_entries"]).replace(",", ";").replace(" ", ";")
            want[row["Molecule_Name"]] = e.split(";")[0].strip().upper()

    subs, n_chains, n_q = [], 0, 0
    for shard in sorted(TD.parent.glob("queries_blinded0*.json")):
        d = json.load(open(shard))
        for name, q in d["queries"].items():
            n_q += 1
            entry = want.get(name)
            if entry is None:
                raise SystemExit("no template row for %s" % name)
            if entry not in good:
                subs.append((name, entry))
                entry = FALLBACK
            cif = TD / ("%s.cif" % entry)
            if not cif.exists():
                raise SystemExit("missing template file %s" % cif)
            for ch in q["chains"]:
                if ch["molecule_type"] != "protein":
                    continue
                ch["template_cif_paths"] = [str(cif)]
                ch.pop("template_cif_chain_ids", None)
                ch.pop("template_alignment_file_path", None)
                ch.pop("template_entry_chain_ids", None)
                n_chains += 1
        out = TD.parent / shard.name.replace("blinded", "tmpl")
        json.dump(d, open(out, "w"), indent=1)
        print("  wrote %s  (%d queries)" % (out.name, len(d["queries"])))

    print("\n%d queries, %d protein chains templated" % (n_q, n_chains))
    print("%d compounds fell back to %s:" % (len(subs), FALLBACK))
    for name, entry in subs:
        print("  %s  (best-MCS %s rejected at seq_id %.3f)"
              % (name, entry, gate.get(entry, float("nan"))))

    # Validate against of3's own schema: extra='forbid' means a wrong key name
    # would otherwise surface as a silently skipped query behind EXIT=0.
    from openfold3.projects.of3_all_atom.config.inference_query_format import (
        InferenceQuerySet,
    )

    total = 0
    for shard in sorted(TD.parent.glob("queries_tmpl0*.json")):
        s = InferenceQuerySet.model_validate(json.load(open(shard)))
        n_t = sum(
            1
            for q in s.queries.values()
            for c in q.chains
            if getattr(c, "template_cif_paths", None)
        )
        total += len(s.queries)
        print("VALID %s: %d queries, %d templated chains" % (shard.name, len(s.queries), n_t))
    assert total == 400, "expected 400 queries, built %d" % total
    print("\n400 queries validated.")
    return 0


raise SystemExit(main())
