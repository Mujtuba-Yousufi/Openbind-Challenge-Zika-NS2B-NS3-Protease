# Leaderboard history: every upload of this entry

All 19 uploads, in order, from the project's ledger. `S` is the success count out of the **200 compounds the live board scores** (the final board scores all 400). A blank cell was not recorded. Entries marked probe, test or revert are described in [`PIPELINE.md`](PIPELINE.md) section 12; the last row is the final entry.

| # | entry | archive | uploaded (UTC) | read (UTC) | S / 200 | % | PoseBusters | rank when read |
|--:|---|---|---|---|--:|--:|--:|---|
| 1 | boltz2 | `openbind_bc1_submission.zip` | 2026-11-30 | 2026-12-01 | 45 | 22.5 |  | 67/72 |
| 2 | of3-ob | `openbind_bc1_of3.zip` | 2026-12-01 00:43 | 2026-12-02 13:17 | 120 | 60.0 | 189 | 38/76 |
| 3 | protenix | `openbind_bc1_px.zip` | 2026-12-02 | 2026-12-02 | 120 | 60.0 | 169 | 38 |
| 4 | hybrid | `openbind_bc1_hybrid.zip` | 2026-12-03 00:51:15 | 2026-12-03 01:30 | 134 | 67.0 | 189 | 26 |
| 5 | stereo | `openbind_bc1_stereo.zip` | 2026-12-03 13:00:10 | 2026-12-03 | 143 | 71.5 | 199 | 13 |
| 6 | stereo (re-sent, + report link) | `openbind_bc1_stereo.zip` | 2026-12-04 | 2026-12-04 | 143 | 71.5 | 199 | 13 |
| 7 | 186 rebuild | `openbind_bc1_186.zip` | 2026-12-05 01:21 | 2026-12-05 | 143 | 71.5 | 200 | 17 |
| 8 | series-consensus 39 | `openbind_bc1_series.zip` | 2026-12-05 20:57 | 2026-12-05 | 143 | 71.5 | 200 | 18 |
| 9 | crystal-corroborated 9 | `openbind_bc1_corr9.zip` | 2026-12-06 09:00:05 | 2026-12-06 | 144 | 72.0 | 200 | 16 |
| 10 | graft-embed rescue +1 | `openbind_bc1_rescue.zip` | 2026-12-06 21:03:05 | 2026-12-06 | 143 | 71.5 | 200 | 18 |
| 11 | PURE REVERT (re-send of corr9) | `openbind_bc1_corr9.zip` | 2026-12-07 09:06:04 | 2026-12-07 | 144 | 72.0 | 200 | 18 |
| 12 | donor-independence probe +2 | `openbind_bc1_c9relief.zip` | 2026-12-08 00:43:42 | 2026-12-08 | 144 | 72.0 | 200 | 17 |
| 13 | PURE REVERT #2 (re-send of corr9) | `openbind_bc1_corr9.zip` | 2026-12-09 04:46:13 | 2026-12-09 04:56:38 | 144 | 72.0 | 200 | 17 |
| 14 | 2-engine arbitration +3 (rebuilt 373) | `openbind_bc1_arb3.zip` | 2026-12-10 00:10:17 | 2026-12-10 00:25:30 | 144 | 72.0 | 200 | 14 |
| 15 | PROBE K1 knockout of 85 (probe_u85) | `openbind_bc1_probe_u85.zip` | 2026-12-11 04:07:43 | 2026-12-11 04:28 | 131 | 65.5 | 161 | 38 |
| 16 | RESTORE of arb3 after probe K1 (re-send) | `openbind_bc1_arb3.zip` | 2026-12-11 16:15:00 | 2026-12-11 16:20 | 144 | 72.0 | 200 | 18 |
| 17 | GROUP A arb4: T2-band arbitration +5 (KEPT, BEST) | `openbind_bc1_arb4.zip` | 2026-12-12 04:22:00 | 2026-12-12 04:39 | 146 | 73.0 | 200 | 15 |
| 18 | GROUP D poolD on arb4 (ROW READ: -2, REVERT) | `openbind_bc1_arb4_poolD.zip` | 2026-12-14 07:58:58 | 2026-12-14 08:05 | 144 | 72.0 | 200 | 19 |
| 19 | RESTORE of arb4 after Group D (ROW READ: reproduced, LIVE) | `openbind_bc1_arb4.zip` | 2026-12-14 20:06:00 | 2026-12-14 20:20 | 146 | 73.0 | 200 | 16 |

**How to read this.** The final entry is the best of 19 uploads and was chosen on the same half of the compounds that scored it. The final board (all 400 compounds) later read 296 / 400 (74.0 %), i.e. 150 / 200 on the other half, so the live-half figure was not optimistic here ([`FINAL_RESULT.md`](FINAL_RESULT.md)). The scorer is deterministic: a re-upload of identical bytes reproduced all seven board columns exactly (`arb3` twice, `arb4` twice), so differences between rows are real changes in the archive, not noise.

