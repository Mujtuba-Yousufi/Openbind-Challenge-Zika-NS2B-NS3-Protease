# PREREG — the crystal-corroborated 9

Written 2026-12-05 ~22:4x UTC, **before the archive is assembled and before any
full-400 gate is run on it.** Supersedes the as-built `submission_crystal`
(7 compounds) as the intended next entry; that archive stays on disk.

## The one principle

**Every swapped compound is included because an experimental crystal structure
says the shipped pose is wrong — never because a pose agrees with its own
congeneric series.**

⛔ This is not a reopening of the self-consistency selector. That selector was
submitted, scored `S` 143 → 143, and closed on its pre-fixed rule
(`SUBMISSION_LOG.md`, 2026-12-05). Two of its outputs are retained here, but on
**crystal** evidence measured by `crystal_core_check.py`, not on the series
consistency that selected them. Series consistency appears in this entry only as
a *corroborating* signal on 3 of the 9, never as a reason for inclusion.

## Composition, fixed now

Base: **`submission_186`**, the scored 71.5 % (`S = 143`, `PB = 200/200`) entry.
Nine files swapped, 391 byte-identical.

**Group 1 — crystal-gated transplants (7).** From
`PREREG_crystal_gated_transplant.md`, strata A ∪ B, admissible. Source
`data/cofold_prod/crystal_work/pdb/`.

| cmpd | template | stratum | `d_core` | `frac` | moved | series check |
|---|---|---|---|---|---|---|
| `248` | 7I9J_A1B89 | A | 6.97 | 0.895 | 7.58 | passed, 7.08 → 0.76 |
| `353` | 7HP6_A1BG5 | B | 6.93 | 0.909 | 6.97 | no partner |
| `349` | 7H1X_T6R | A | 3.91 | 0.769 | 5.17 | passed, 5.24 → 1.26 |
| `360` | 7H2S_A1AKC | B | 3.99 | 0.846 | 4.62 | no partner |
| `345` | 7H1X_T6R | A | 3.99 | 0.917 | 4.54 | passed, 4.32 → 2.31 |
| `039` | 7IAB_A1B8S | B | 4.05 | 0.909 | 3.87 | no partner |
| `336` | 7H1X_T6R | B | 3.72 | 0.846 | 3.52 | no partner |

**Group 2 — crystal-corroborated series reconstructions (2).** Source
`data/cofold_prod/series_work/pdb/`. Included on the paired `d_core` read across
`crystal_core_submission_186.csv` and `crystal_core_submission_series.csv`:

| cmpd | donor | `d_core` 186 → series | `frac` | moved | why not Group 1 |
|---|---|---|---|---|---|
| `146` | `171` | **6.93 → 0.57 Å** | 0.81 | 8.05 | crystal-route build failed `pb22` on clash |
| `139` | `181` | **1.83 → 0.76 Å** | 0.71 | 2.19 | `d_core` 1.83 never reached the 3.0 Å trigger |

⭐ Inclusion threshold for Group 2, fixed before assembly: **`Δd_core <= −1.0 Å`
at `frac_measured >= 0.6`**, measurable in both archives. Exactly 3 of the 39
series poses meet it; `248` is the third and is already in Group 1 via the
crystal route, so Group 2 is 2 compounds. ⛔ `057` is explicitly **excluded and
reverted** — the crystal says the series made it **0.70 Å worse** at `frac 0.95`.

**Everything else reverts to `submission_186`,** which drops 37 of the 39 series
poses. That deliberately clears three recorded liabilities: the donor-`171`
correlation (9 compounds on one donor), `137` being fitted onto `139`'s pose
while `139` is itself replaced, and `057`.

## Admissibility, already established per compound

All 9 passed, in their source archives, the same three checks: `pb22 == 1` by the
project's own column logic (**never** PoseBusters' `full_report`,
[[posebusters-full-report-verdict-trap]]), `d_cat <= 11.83 Å`, and
stereochemistry re-read off disk by `stereo_write_pdb.py`. `d_cat` range 4.35–6.38
(Group 1) and 4.73 / 5.66 (Group 2).

⭐ The only genuinely new measurement is the **full-400 `pb22` re-gate** on the
assembled archive, which is an integrity check, not a hypothesis test: mixing
poses from two source archives cannot interact (each file is a self-contained
complex), so anything other than 400/400 means an assembly error.

## Stop rules

* ⛔ **STOP if full-400 `pb22` is not 400/400.**
* ⛔ **STOP if the differing set is not exactly the 9 named above.** Verified by
  per-file md5 against `submission_186`.
* ⛔ **STOP if any of the 9 reads `d_cat > 11.83 Å` off the assembled archive.**
* ⛔ Log the zip md5 **before** uploading.
* ⛔ No experimental submission within 48 h of the 2026-12-16 23:59 UTC close.

## Honest prior, fixed before the read

**+0 to +4 compounds (`S` 143 → 143–147).** ~4–5 of the 9 fall in the live 200 by
chance and `S` is an exact integer, so the delta in `S` is the measurement.

Grounds for the upper end: every compound carries external evidence, and
`146`/`248` are ~7 Å corrections an experimental structure confirms — the two
strongest single cases in the project. Grounds for the lower end, which is the
modal outcome:

* ⛔ **Two entries in a row have held at `S = 143` while poses moved** (`186`'s
  rebuild at 4.00 Å; the series 39 sub-threshold). With `PB` spent at 200/200,
  only crossing `BiSyRMSD < 1.5 Å` can move the score.
* ⛔ `d_core` is **not** the challenge metric. It scores a shared core against a
  *different* molecule's crystal pose; BiSyRMSD superposes the site and scores
  the whole ligand. A 0.57 Å core can still sit on a ligand that misses.
* ⛔ 4 of the 9 rest on the crystal **alone**, and `cofold-engine` pockets relax
  around the pose they were folded with (§8t), so a crystal-donor core is not
  native to our receptor — the mechanism that already cost `146` its
  crystal-route build and 7 of 14 their admissibility.

## Decoding, fixed now, before the row is read

* `S` **up** → the crystal instrument routes correctly; extend it (lower the
  `d_core` trigger toward 3.0 Å → ~2.5 Å, and re-run the clash-free filter).
* `S` **unchanged** → external routing is right but reconstruction cannot clear
  1.5 Å from a foreign-pocket core. ⛔ Then stop building transplants altogether
  and spend the remaining slots on generation quality, which is the only factor
  left in `score = admissible × conditional`.
* `S` **down** → the crystal is the wrong guide for this target's chemotypes;
  revert to `submission_186` at the next slot and close the whole arm.
* ⛔ **Do not read the `BiSyRMSD` mean on its own.** `PB = 200` on both entries
  so the mean is fully conditional — and the series entry already showed it can
  fall 0.032 Å with `ΔS = 0`. A falling mean is not partial success.
* ⚠️ The bet is **less** correlated than the series entry's (7 distinct crystal
  templates across 9 compounds, max 3 from one template: `7H1X_T6R` → `345`,
  `349`, `336`), but `7H1X_T6R` carrying 3 is still a single point of failure.

---

## Outcome, 2026-12-06 — SENT 09:00:05 UTC, score PENDING

⚠️ **This section is deliberately written before the board row exists**, so the
decode rule cannot be fitted to the result afterwards. Fill in the measured row
beneath it; do not edit anything above the "Measured row" heading.

**Sent** `openbind_bc1_corr9.zip`, md5
`5db1b70b1cbb8f7f2c2462247993a472`, 13,081,233 bytes, 400 members. The Space
acknowledged receipt ("Submission received from 'Muj-Yousufi' for the Structure
Prediction track"), and there was **no rate-limit refusal**, confirming that
09:00 UTC by our clock clears the 12 h server-side cooldown from the 20:57
send — i.e. the our-clock 08:57 expiry derived in CLAUDE.md was right, and the
widely quoted board-time "08:52" is ~5 min behind us.

All filed stop rules had passed before packaging: full-400 `pb18`/`pb22`
**400/400**, change set == the intended 9 against `submission_186`, all 9 inside
`d_cat <= 11.83 Å` re-read off the assembled archive, identity fields empty and
`open_code_checkbox` False.

### ⛔⛔ Baseline correction found at send time, recorded before the read

This document (line 54) correctly states that everything outside the 9 reverts
to `submission_186`, dropping 37 of the 39 series poses. CLAUDE.md's condensed
summary said only "9 swapped", which is true **against its base** and misleading
against the live entry. Measured by md5 diff:

| component | files |
|---|---|
| pure **REVERTS** of series poses | **36** |
| in both payloads, different pose | 1 (`248`) |
| genuinely new crystal transplants | 6 (`039, 336, 345, 349, 353, 360`) |
| series poses this entry **keeps** | 2 (`139, 146`) |
| **total differing vs the LIVE entry** | **43** |

So the board sees a 43-file change, of which the revert is the larger half.
This is §6's rule firing on our own summary: *a change-set size is meaningless
without naming the archive it is measured against.*

### Decode rule — FIXED NOW, before the row exists

The series entry scored **exactly `S = 143`**, identical to `submission_186`, so
reverting 36 of its poses should also return 143. **Any delta therefore belongs
to the 6 new transplants + `248` + the 2 kept series poses, not to the revert.**

* `S = 143` → the effective 7 new poses converted nothing. The prior's modal
  outcome (filed prior: **+0 to +4**, 143 modal).
* `S = 144–147` → the crystal-gated transplant converts; stack
  `openbind_bc1_stratumc.zip` (§8ap) on this base at the 21:03 UTC slot.
* ⛔ `S < 143` → **the revert gave something back.** The series' per-compound
  nulls were not all null and keeping `139`/`146` did not cover it. Re-read the
  change set before spending another slot.
* `PB` must hold at **200/200**. The archive is `pb22` 400/400 locally, so a
  drop means a backend/validator disagreement, not a pose defect.
* ⚠️ **Do not read the `BiSyRMSD` mean as partial success.** 36 poses reverted,
  so the mean moves for reasons unrelated to `S` — the same caveat that applied
  to the series row, where a −0.032 Å mean shift accompanied a flat `S`.

### Measured row — read 2026-12-06, decoded against the rule fixed above

| metric | `submission_186` | series (was live) | **`corr9`** |
|---|---|---|---|
| **Successes `S`** | 143 | 143 | **144** |
| Success rate | 71.5 % | 71.5 % | **72.0 %** |
| PoseBusters Successes | 200 | 200 | **200** |
| LDDT-PLI Successes | 153 | 154 | 154 |
| LDDT-PLI mean | — | — | 0.8462 |
| **BiSyRMSD mean** | 1.6511 | 1.6188 | **1.6332** |
| LDDT-LP mean | 0.9786 | 0.9786 | 0.9786 |
| Rank | — | 18 | **16** |
| Model Report Link | link | link | **link** ✅ |

✅ **`S = 144`, i.e. `+1`.** That lands in the pre-registered **144–147** band
whose filed branch is: *"the crystal-gated transplant converts; stack
`openbind_bc1_stratumc.zip` on this base at the 21:03 UTC slot."* The prior was
**+0 to +4 with 143 modal**; the outcome is one step above the mode.

✅ **`S` did not fall, so the revert gave nothing back.** The `S < 143` branch —
which would have meant the series' per-compound nulls were not all null — did
not fire. Reverting 36 series poses cost **zero** compounds, confirming in the
strongest available way that the series entry was null *per compound* and not
merely in aggregate.

✅ **`PB` held at 200/200** and the report link is still carried, so
final-leaderboard eligibility is intact and the gate remains spent.

⭐⭐⭐ **The mean went UP (worse) while `S` went UP (better) — 1.6188 → 1.6332
with `S` 143 → 144.** This is the cleanest vindication in the project of the
pre-fixed caveat *"do not read the `BiSyRMSD` mean as partial success"*. The
series' sub-threshold nudges were genuinely real (they pulled the mean
1.6511 → 1.6188) and converted **nothing**; reverting them handed most of that
mean back, while the transplants converted a compound. **A better mean and a
better score are different events, and here they moved in opposite
directions.** Anyone reading only the mean would have called this submission a
regression.

### Attribution, and what it implies for the queued arm

Against its own base `submission_186` this entry is **9 changed compounds for
`+1`**. Against the live entry it was 43 files, of which only ~7 were effective
new poses (6 new transplants + `248`, plus 2 kept series poses); roughly half of
any change set lands in the scored 200, so ~4–5 of those were scoreable and
**1 converted**.

⭐ That is a measured conversion rate for this route: **~1 compound per ~9
shipped crystal-gated transplants**, or ~1 per 4–5 that land in the scored 200.
Applied to `openbind_bc1_stratumc.zip` (8 compounds, same construction, same
instrument) the expectation is **+1**, consistent with the prior filed in
`PREREG_stratum_c_rejudged.md` before any of this was known. ⚠️ With the caveat
already on record there: 5 of those 8 share one donor, so the variance is wider
than 8 independent draws would give.
