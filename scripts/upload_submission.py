"""Upload the packaged submission to the OpenBind Blind Challenge 1 Space.

Uses the Space's own published API endpoint (`/submit_predictions`, visible
under "Use via API" on the page), not a scraped path. Field names and labels
were read back from `Client.view_api()`; `model_tag` is the field the board
renders as **Method Report Link**.

IDENTITY: every identifying field is opt-in on the command line and empty by
default, so nothing personal is sent unless this invocation says to send it.
`--anon` is what controls the *public* board label:

  --anon        board shows `--alias` (e.g. "local-cofold"); username hidden
  (default)     board shows the HuggingFace username itself

The contact fields (`--name`, `--email`, `--affiliation`, `--discord`) are a
separate matter: they go to the organizers, not to the board, and are sent only
if passed.

Re-running replaces the previous entry: the Space rate-limits to one submission
per 12 hours and counts only the latest valid one.

Usage:
  python scripts/upload_submission.py --username Muj-Yousufi --dry-run
  python scripts/upload_submission.py --username Muj-Yousufi \
      --zip openbind_bc1_of3.zip \
      --report https://claude.ai/artifact/8facTW1cbvrSWJTWwG4hQK \
      --name "..." --paper
"""
from __future__ import annotations

import argparse
import hashlib
import pathlib
import sys
import zipfile

SPACE = "https://openadmet-openbind-blind-challenge-1.hf.space/"
PROJECT = pathlib.Path(__file__).resolve().parent.parent


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--username", required=True)
    ap.add_argument("--zip", dest="zipname",
                    default="openbind_bc1_submission.zip",
                    help="archive under data/cofold_prod to send")
    ap.add_argument("--dry-run", action="store_true")

    pub = ap.add_argument_group("public board identity")
    pub.add_argument("--alias", default="",
                     help="display name, used only with --anon")
    pub.add_argument("--anon", action="store_true",
                     help="hide the username and show --alias instead")

    priv = ap.add_argument_group("sent to the organizers, not the board")
    priv.add_argument("--name", default="", help="full name")
    priv.add_argument("--email", default="")
    priv.add_argument("--affiliation", default="")
    priv.add_argument("--discord", default="")

    meth = ap.add_argument_group("method disclosure")
    meth.add_argument("--report", default="",
                      help="public URL of the method report (board column "
                           "'Method Report Link'); REQUIRED to appear on the "
                           "final leaderboard, and the board marks an "
                           "unreachable URL 'Invalid link'")
    meth.add_argument("--paper", action="store_true",
                      help="willing to be included in a future challenge "
                           "publication")
    meth.add_argument("--proprietary-data", action="store_true",
                      help="declare non-public training data (we have none)")
    meth.add_argument("--open-code", action="store_true",
                      help="declare the code open-source and public; the Space then reads --report as the link "
                           "to the code (a public repository URL) in place of a separate method report")
    a = ap.parse_args()

    zip_path = PROJECT / "data/cofold_prod" / a.zipname
    if not zip_path.exists():
        print(f"ABORT: {zip_path} not found; run package_submission.py first",
              file=sys.stderr)
        return 1

    # last-moment re-check of the artefact actually being sent
    with zipfile.ZipFile(zip_path) as z:
        names = z.namelist()
    raw = zip_path.read_bytes()
    if len(names) != 400 or any(not n.endswith(".pdb") for n in names) \
            or any("/" in n for n in names):
        print(f"ABORT: archive is not 400 flat .pdb files ({len(names)})",
              file=sys.stderr)
        return 1

    if a.anon and not a.alias:
        print("ABORT: --anon with no --alias would score as 'Anonymous'",
              file=sys.stderr)
        return 1
    if a.report and not a.report.startswith("https://"):
        print(f"ABORT: --report must be an https URL, got {a.report!r}",
              file=sys.stderr)
        return 1

    payload = dict(
        username=a.username,
        user_alias=a.alias,
        anon_checkbox=a.anon,
        participant_name=a.name,
        discord_username=a.discord,
        email=a.email,
        affiliation=a.affiliation,
        model_tag=a.report,
        paper_checkbox=a.paper,
        proprietary_data_checkbox=a.proprietary_data,
        open_code_checkbox=a.open_code,
    )

    print("Submitting to:", SPACE)
    print(f"  archive     : {zip_path.name}  {len(raw)/1e6:.1f} MB  "
          f"{len(names)} members")
    print(f"  md5         : {hashlib.md5(raw).hexdigest()}")
    for k, v in payload.items():
        print(f"  {k:26} = {v!r}")
    print(f"  {'file_input':26} = {zip_path}")
    shown = a.alias if a.anon else a.username
    print(f"  board will show            = {shown!r}")
    if not a.report:
        print("  WARNING: no --report; this entry will read "
              "'Not submitted' and will not appear on the FINAL leaderboard")

    if a.dry_run:
        print("\nDRY RUN - nothing sent")
        return 0

    from gradio_client import Client, handle_file

    client = Client(SPACE, verbose=False)
    result = client.predict(file_input=handle_file(str(zip_path)),
                            api_name="/submit_predictions", **payload)
    print("\n--- Submission Status returned by the Space ---")
    print(result)
    return 0


if __name__ == "__main__":
    sys.exit(main())
