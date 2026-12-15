"""Build the PDB release-date cache Protenix's template filter needs.

WHY THIS IS NOT OPTIONAL. `TemplateHitFeaturizer._parse_release_dates` returns
an empty dict for a missing file -- no assert, no warning -- and
`TemplateHitFilter.prefilter` then rejects EVERY hit:

    if pdb_id not in self.release_dates:
        pdb_id = self.obsolete_pdbs.get(pdb_id, pdb_id)
        if pdb_id not in self.release_dates:
            return PrefilterResult(False, error=f"{pdb_id} date unknown.")

So without this cache a `--use_template` run exits 0, logs
"Found 0 templates", and is byte-for-byte a template-free run. Protenix ships
the file in its own data download; this builds just the entries our own
hmmsearch actually hit, from the RCSB GraphQL API, and asserts none is missing.

Reads  <WSLHOME>/of3_work/msa/{A,B}/hmmsearch.a3m
Writes <WSLHOME>/common/release_date_cache.json   {"5yod": {"release_date": "2017-09-20"}}
       <WSLHOME>/common/obsolete_to_successor.json  {} (nothing obsolete here)

Usage (WSL, the px env or any python3):
  python px_template_dates.py
"""
from __future__ import annotations

import json
import re
import urllib.request

MSA = "<WSLHOME>/of3_work/msa/%s/hmmsearch.a3m"
OUT_DATES = "<WSLHOME>/common/release_date_cache.json"
OUT_OBSOLETE = "<WSLHOME>/common/obsolete_to_successor.json"
URL = "https://data.rcsb.org/graphql"
CHUNK = 200


def hit_pdb_ids():
    ids = set()
    for chain in ("A", "B"):
        for line in open(MSA % chain):
            if line.startswith(">"):
                m = re.match(r">([0-9a-zA-Z]{4})_", line)
                if m:
                    ids.add(m.group(1).upper())
    return sorted(ids)


def fetch_dates(ids):
    out = {}
    for i in range(0, len(ids), CHUNK):
        chunk = ids[i:i + CHUNK]
        q = ("{entries(entry_ids:[%s]){rcsb_id rcsb_accession_info"
             "{initial_release_date}}}" % ",".join('"%s"' % x for x in chunk))
        req = urllib.request.Request(
            URL, data=json.dumps({"query": q}).encode(),
            headers={"Content-Type": "application/json",
                     "User-Agent": "template-date-cache/1.0"})
        with urllib.request.urlopen(req, timeout=120) as r:
            d = json.loads(r.read())
        for e in (d.get("data") or {}).get("entries") or []:
            if e and e.get("rcsb_accession_info"):
                out[e["rcsb_id"].lower()] = {
                    "release_date":
                        e["rcsb_accession_info"]["initial_release_date"][:10]}
        print("  %d-%d -> %d dated" % (i, i + len(chunk), len(out)))
    return out


def main() -> int:
    ids = hit_pdb_ids()
    print("unique PDB ids across the two hit files: %d" % len(ids))
    dates = fetch_dates(ids)
    missing = [x for x in ids if x.lower() not in dates]
    print("dated %d / %d, missing %d" % (len(dates), len(ids), len(missing)))
    assert not missing, "undated ids would be rejected silently: %s" % missing[:10]
    json.dump(dates, open(OUT_DATES, "w"), indent=0)
    json.dump({}, open(OUT_OBSOLETE, "w"))
    print("-> %s" % OUT_DATES)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
