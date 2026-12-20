# Final result on the full 400-compound leaderboard

The challenge's live leaderboard scored a fixed 200 of the 400 compounds while submissions were open; the final leaderboard
scores all 400. This page records the final row of the entry in this repository (`arb4`, open-code re-send), read from the
published leaderboard on **2026-12-20 00:46 UTC** (56 rows).

| measure | live half (200 compounds, read 2026-12-15 08:21 UTC) | final board (400 compounds) |
|---|--:|--:|
| Successes (all three gates) | 146 / 200 (73.0 %) | **296 / 400 (74.0 %)** |
| PoseBusters Successes | 200 / 200 | 400 / 400 |
| BiSyRMSD Successes | 146 | 296 |
| LDDT-PLI Successes | 155 | 320 |
| BiSyRMSD mean (Å, failures carry a penalty) | 1.6215 | 1.588 |
| Rank | 18 of 96 rows | **13 of 56 rows** |

* **Rank context.** The board shrank from 96 to 56 rows between the two reads; every remaining row carries a report link. Of the
  20 rows marked open code, this entry has the most successes (296; the next open-code participant row has 295).
* **The unscored half.** 296 − 146 = 150 successes on the other 200 compounds (75.0 %), so the live half slightly
  under-predicted the final score. The earlier caveat that picking the best of 19 uploads on the live half would make it
  optimistic did not show up here; the difference is two successes in 200, which is inside what these sample sizes can resolve.
* **Against the organizers' baselines on the same final board.** OpenBind-0: 241 / 400 (60.2 %); AlphaFold 3: 200 (50.0 %);
  gnina: 171 (42.8 %); Boltz-2: 115 (28.7 %); smina: 93 (23.2 %). The board's first row scored 333 / 400 (83.2 %), so this entry
  is 37 compounds behind it and 4 behind the 12th row.
* **What was open code.** The entry was re-sent once, byte-identical, with the open-code box ticked and this repository as the
  link; the row reproduced all seven live-half score columns exactly.

A short, readable account of the method is on the public report page:
<https://claude.ai/artifact/8facTW1cbvrSWJTWwG4hQK>. The 2026-12-04 Markdown report in this repository
([`METHOD_REPORT.md`](METHOD_REPORT.md)) is kept as submitted and is superseded by that page and by [`PIPELINE.md`](PIPELINE.md).
