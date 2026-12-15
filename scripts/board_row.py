"""Read the OpenBind board through its API and print one entrant's row.

⭐ The Space renders only a TOP-12 and its search box does not filter, so rows
below the cut are invisible on the page -- ours included. The whole table is
published: `gradio_client` -> `api_name="/partial_1"` returns
`{headers, data}` for all ~79 rows, every column, no rank cut.
Never read this board off the rendered page.

Exit status is the useful part when watching for a submission to land:

  0  the row exists and its `Submitted` timestamp differs from --since
  2  the row exists but still carries --since  (still processing)
  3  the row is absent entirely (board mid-rebuild, or first submission)

so a watch is just:

  until python scripts/board_row.py --since "2026-12-04 04:55 UTC"; do
      sleep 300
  done

Usage:
  python scripts/board_row.py
  python scripts/board_row.py --who Muj-Yousufi --save data/cofold_prod/board.csv
"""
from __future__ import annotations

import argparse
import csv
import io
import re
import sys


def strip_html(s) -> str:
    return re.sub(r"<[^>]+>", "", str(s)).strip()


def fetch():
    from gradio_client import Client
    c = Client("https://openadmet-openbind-blind-challenge-1.hf.space/",
               verbose=False)
    r = c.predict(api_name="/partial_1")
    return r["headers"], r["data"]


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--who", default="Muj-Yousufi",
                    help="substring matched against the Username column")
    ap.add_argument("--since", default="",
                    help="a `Submitted` value that means NOT YET updated; "
                         "exit 2 while the row still carries it")
    ap.add_argument("--save", default="", help="write the whole table here")
    ap.add_argument("--quiet", action="store_true")
    a = ap.parse_args()

    h, d = fetch()
    if a.save:
        with io.open(a.save, "w", encoding="utf-8", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(h)
            w.writerows(d)

    iu = h.index("Username")
    rows = [r for r in d if a.who.lower() in strip_html(r[iu]).lower()]
    if not rows:
        if not a.quiet:
            print("%s: no row on the board (%d rows read)" % (a.who, len(d)))
        return 3

    row = rows[0]
    rec = {k: strip_html(v) for k, v in zip(h, row)}
    if not a.quiet:
        for k in h:
            print("  %-24s %s" % (k, rec[k]))

    if a.since and rec.get("Submitted", "") == a.since:
        if not a.quiet:
            print("  -> still showing the %s submission (processing)" % a.since)
        return 2
    if a.since and not a.quiet:
        print("  -> UPDATED: Submitted is now %s" % rec.get("Submitted"))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
