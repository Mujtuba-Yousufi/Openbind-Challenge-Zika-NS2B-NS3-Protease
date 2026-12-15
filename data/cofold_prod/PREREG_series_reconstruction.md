# PREREG — series-consensus reconstruction (CLAUDE.md Idea 6)

Written 2026-12-05, **before any consistency number has been computed.** The
within-400 MCS graph was still building when this was filed.

⚠️ **Disclosure of what is already known.** Three things, none of them an
outcome of the acceptance test:

1. The machinery runs. On the most similar pair in the set
   (`blind_challenge_230` / `245`, Tanimoto 0.930, MCS 27 of 31 atoms) the
   reconstruction built cleanly: core restraint held to **0.032 Å**, **0**
   receptor clashes, heavy atoms preserved, and the new pose sits **1.103 Å**
   from the shipped one — essentially on the donor, which was 1.108 Å away.
   That is the mechanism behaving as designed, not evidence that it helps.
2. All 400 shipped complexes carry the same 214 CA atoms in the same order
   (mutual CA fit 0.637 Å), so partners superpose onto a target's frame
   directly.
3. The gate is **spent**: `pb22` is 400/400 and every pose is inside the
   11.83 Å `d_cat` bound. So admissibility cannot be a donor filter, and
   **this arm cannot win by making anything admissible** — it can only win by
   moving poses closer to the truth.

## The rule, fixed now

**Donor support (independent of this arm).** A partner may donate only if its
cross-engine disagreement `rmsd_px_vs_of3 <= 1.5 Å` — Protenix and of3-ob
placing that compound in the same place. A partner with no cross-engine read is
**unsupported** and cannot donate.

**Core coverage.** The MCS must cover `>= 0.70` of the **target's** heavy atoms.
Directional on purpose: what matters is how much of the *reconstructed*
compound the donor core fixes, not how much of the donor it covers.

**⭐⭐ The acceptance test is measured against partners the donor is not one of.**
"Keep it if series consistency improves" is circular when consistency is
computed against the partner we fitted onto — the reconstruction is a
least-squares fit to that pose, so it must look more consistent with it. So:

| | |
|---|---|
| donor `D` | the single best-supported partner; its pose fixes the core |
| evaluators `E` | (supported partners) \ {`D`} |
| consistency | median core RMSD against `E` only, before and after |

A compound needs **at least two** supported partners to be testable, and a
reconstruction **can fail its own test**. This is the whole reason the arm is
worth running rather than asserting.

**⛔ A reconstructed pose may never donate.** Donors are read only from
`submission_186`, which this arm never writes to.

**Acceptance, all four required:**

1. `pb22 == 1` on the written complex, by the project's own column logic, not
   PoseBusters' `full_report` ([[posebusters-full-report-verdict-trap]]);
2. `d_cat <= 11.83 Å`;
3. `cons_after < cons_before - 0.10 Å` — a margin, not a bare inequality, so
   noise in a median over few evaluators cannot buy an acceptance;
4. stereochemistry unchanged from the reference SMILES, re-read off disk.

Everything failing any of the four keeps its shipped pose. The archive can
therefore differ **only** where a reconstruction passed all four, so local
`pb22` cannot fall below 400/400.

## Stop rules

* ⛔ **STOP if fewer than 10 compounds pass all four.** A thinner change set is
  not worth a submission slot, and the live 71.5 % entry is replaced for at
  least 12 h by any experimental upload.
* ⛔ **STOP if the pass set is not a minority of the built set.** If almost
  everything "improves", the test is measuring the fit and not the truth —
  re-examine the evaluator split before shipping anything.
* ⛔ **STOP if any accepted pose exceeds `d_cat` 11.83 Å or local `pb22` is not
  400/400.**
* ⛔ No experimental submission within 48 h of the 2026-12-16 close.

## Honest prior

**0 to +5 compounds, with 0 entirely plausible and a loss possible.**

Reasons for: the mechanism has worked twice here (stereo rebuild 9/10 scored;
anchored rebuild admissible where nothing else was), coverage is large (369 of
400 share >= half their heavy atoms with a public ligand, median MCS coverage
0.833), and both entries above us use it.

⛔ Reasons against, stated plainly:

* **~28 % of donors are wrong donors.** Our poses are 71.5 % right, and their
  own report names exactly this failure: reconstruction "can lock onto a
  self-consistent but incorrect mode when the partner poses themselves are
  wrong." Cross-engine support reduces that rate but does not remove it —
  and [[openbind-confidence-barely-beats-random]] showed one of our own
  confidence signals was *worse* than random.
* **Every selector we have tried behind the gate has been null or negative**
  (confidence z = −3.8, Boltz-2 medoid, smina/vinardo z = +0.22,
  [[oracle-ceiling-bounds-selection]]).
* The one measured transplant result here found **88.4 % already agreed**
  within 1.5 Å, leaving a ~4-compound ceiling — that was crystal donors, and
  this is within-400 donors, but it is the nearest prior we own.

What makes it worth running is that it is **zero GPU**, the acceptance test is
non-circular and can fail, and the fallback is byte-identical to the live entry.

---

# RESULT — 39 compounds pass all four criteria (2026-12-05)

**Nothing submitted. The live 71.5 % entry is untouched.** The candidate archive
is at `data/cofold_prod/submission_series`.

## The funnel

| stage | n |
|---|---|
| within-400 MCS edges at Tanimoto ≥ 0.50 | 2599 over 332 connected compounds (median degree 13) |
| compounds with a partner covering ≥ 70 % of them | 311 of 400 |
| with ≥ 2 **supported** partners (donor cross-engine ≤ 1.5 Å) | 234 |
| reconstructions built | 224 |
| consistency improved at all | 103 (46 %) |
| **criterion 3** (improved by > 0.10 Å) | **56 (25.0 %)** |
| written by the validated writer (criterion 4, stereo) | 56 of 56 |
| `pb22` (criterion 1) | 39 of 56 |
| `d_cat` (criterion 2) | 56 of 56 |
| **ACCEPTED** | **39** |

Archive verified by md5: **361 byte-identical, 39 differing, and the differing
set is exactly the accepted set** — no file changed that should not have.

All pre-registered stop rules pass: k = 39 (≥ 10), criterion-3 pass rate 25.0 %
(a minority), 0 accepted poses outside `d_cat`.

## ⭐⭐ What criterion 3 actually selects: an outlier detector

| | cons_before (median) | p90 | cons_after (median) |
|---|---|---|---|
| criterion-3 PASS (n = 56) | **0.77 Å** | 2.03 | **0.29 Å** |
| criterion-3 FAIL (n = 168) | 0.30 Å | 0.83 | 0.36 Å |

7 of the 10 worst shipped-consistency compounds passed. So the arm finds
compounds whose **shipped** pose sits apart from its congeneric series and moves
them to where the series sits — landing at 0.29 Å, the same place the
non-outliers already occupied.

⛔ **That is a property of the shipped pose plus an almost-automatic fit, so the
open question is untouched: is a series outlier usually an ERROR?** Self
consistency is not accuracy. This is exactly the failure their own report names
— "can lock onto a self-consistent but incorrect mode when the partner poses
themselves are wrong."

## ⚠️ Independent corroboration for the dramatic cases, from an unreproducible source

The four largest moves pull compounds from 7–8.4 Å off their series to 0.27–0.29 Å:

| compound | donor | before → after | moved |
|---|---|---|---|
| `101` | `094` | 8.43 → 0.29 | 9.23 Å |
| `093` | `094` | 7.68 → 0.29 | 8.10 Å |
| `146` | `171` | 6.99 → 0.27 | 8.05 Å |
| `248` | `171` | 7.07 → 0.29 | 7.61 Å |

⭐ `146`, `247`, `248` and `137` all appear in CLAUDE.md Idea 3's outlier
observations, and `146` is listed there as Protenix **6.94 Å** from the aligned
crystal core while of3-ob sits at **0.43 Å**. Our shipped pose is the
Protenix one, so for `146` an independent signal says the shipped pose is wrong
and the series is right.

⛔ **But those Idea-3 numbers come from `check_disc_mcs.py`, which does not
exist (Finding 177), so the corroboration cannot currently be reproduced.**
Treat it as suggestive, not as evidence. Building that instrument would convert
it into evidence and is the single highest-value follow-up here.

## ⚠️ Two material risks in the change set

1. **The bet is correlated, not 39 independent ones.** 22 distinct donors cover
   39 compounds, and **`blind_challenge_171` alone donates to 9** of them
   (`123, 142, 146, 154, 182, 224, 238, 247, 248`). If `171`'s own pose is
   wrong, nine compounds move to the wrong place together.
2. **One internal inconsistency.** `blind_challenge_137` was fitted onto
   `139`'s shipped pose, and `139` is itself one of the 39 being replaced — so
   the archive positions `137` using a pose this same submission judges wrong.
   The prereg's "a reconstructed pose may never donate" rule is *satisfied*
   (donors are read only from the untouched archive), but the rule does not
   cover this case. Affects 1 compound, moved 1.75 Å. A fix would iterate to a
   fixed point or drop targets whose donor is itself accepted.

Displacement among the accepted: median **1.14 Å**, p75 1.70, max 9.23; **6 of
39 move ≥ 2.0 Å** (so they can flip a success either way against the board's
2.0 Å threshold) and 5 move < 0.5 Å (cosmetic).

## The decision this leaves

The direction is untested and cannot be tested from inside this arm. Two routes:

* **Submit and read the board.** `S` is reported as an exact integer out of the
  live 200, and ~20 of the 39 fall there by chance, so the board gives a direct
  two-sided read for one slot plus 12 h of live score. Revert at the next slot
  if `S` falls. ~22 slots remain against 2026-12-16.
* **Build the crystal-core instrument first** (Idea 3 blocker 1) and accept only
  reconstructions an experimental structure corroborates. Zero slot cost, but it
  needs a cross-frame fit to the crystal library with the residue-offset trap
  handled ([[residue-number-pairing-blind-to-offset]]).

⛔ A held-out direction test on `bench150` is the weakest of the three: those
compounds are inside the engine's training window, so its poses there are
unusually good and reconstruction would look unusually harmful — biased against
the arm, and it still would not measure the challenge set.
