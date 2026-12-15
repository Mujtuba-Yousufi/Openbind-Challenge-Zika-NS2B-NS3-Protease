# PREREG — a second Protenix model seed, and a stereo-gated medoid over the merged pool

Written 2026-12-05, **while the run is still on the GPU and before any output of
it has been looked at.** The seed-101 run was launched first only so the card is
not idle; nothing from it informs anything below.

## What is being tested, and the one knob

The scored entry's Protenix pool is **one model seed** (`42`, `-e 10`), so all
10 diffusion samples of a compound share one trunk / MSA-subsampling /
pairformer trajectory. Measured consequence: **92.2 % of pools are
single-cluster at 3.0 Å, median pairwise ligand RMSD 0.30 Å.** The pool holds
one answer, so no selector can do anything.

This arm adds **seed 101** — the Protenix CLI's own default, chosen for that
reason and not by trying any — at the same checkpoint, the same input JSONs
(hence the same cached a3m), the same `-e 10`, the same 4 × 100 chunking, into a
**separate** output tree so the pool the live archive was built from is never
touched. Merged pool: **20 samples per compound**.

⭐ Why now, and not earlier (PLAN.md §8ab, Finding 175). `a competing team`
(leaderboard 72.5 %) publish that they run **our exact checkpoint**,
`protenix_base_20250630_v1.0.0`, no fine-tuning, as **2 seeds × 5 samples**, and
select "the stereochemically correct sample around which most other samples
cluster". They report it **broke a selection plateau three successive rule
changes could not move**: live `BiSyRMSD` passes **133 → 137**, mean
**1.84 → 1.70 Å**. And `Finding 126`'s medoid null — our reason for not trying
this — was measured on **single-seed collapsed pools**, where there was nothing
to select between. It does not transfer to a diverse pool.

⛔ **What is NOT available: admissibility.** Our gate is already **400/400**
locally and **200/200** on the board. More samples cannot buy a gate pass we
already have. The only channel left is **accuracy among admissible poses**, and
that is readable nowhere but the board.

## Stage 1 — mechanism check, local, no slot

Convert `out400s2` with `px_to_pdb.py` (it asserts the construct, the ligand
atom count against the SMILES, and unique atom names), requiring **400
directories × 10 samples = 4000**. Then, over the **merged 20-sample pool**,
compute with `pose_spread.py`'s own superposition the single-cluster fraction at
3.0 Å and the median pairwise ligand RMSD, with the **seed-42-only numbers as
the control arm in the same table**.

⛔ **STOP RULE, fixed now: if the merged pool's single-cluster fraction is
≥ 85 %, the knob did not engage.** File the null and submit nothing. (Control:
92.2 % single-seed. A threshold of 85 % asks for a real move, not a nudge.)

⭐ **Definition closed before any seed-101 output existed.** "Single-cluster"
was ambiguous as first written, so the control arm was run on the seed-42 pool
alone to settle which instrument the recorded 92.2 % is. It is
**single-linkage `n_modes == 1`**, which reproduces **369/400 = 92.2 %**
exactly; a star criterion from sample 1 gives 90.2 % and max-pairwise
≤ 3.0 Å gives 89.2 %. The stop rule is evaluated on **single-linkage**. The
threshold is unchanged — only the metric is named — and this was fixed at
2026-12-05 ~04:05 UTC with the seed-101 run still on its first chunk.

## Stage 2 — the selector, pre-registered in full

Replicating a competing team's rule rather than inventing one:

1. **Stereo filter.** CIP codes read off the coordinates must match the
   reference SMILES — our own instrument, which is stricter than PoseBusters.
2. **Admissibility filter.** `pb22` pass **and** `d_cat <= 11.83 Å`.
3. **Support.** Among survivors, pick the maximum **support** = the number of
   all 20 samples within **2.0 Å** ligand RMSD after pocket-CA superposition.
   Tie-break on lower mean RMSD to the pool. ("The sample around which most
   other samples cluster" — support counted over the whole pool, candidates
   restricted to the survivors.)
4. **Fallback.** If a compound has no survivor, **keep exactly the file the live
   archive ships** for it.

⭐ Step 4 is what makes this safe: the new archive can differ **only** where a
stereo-correct, admissible pose exists, so local `pb22` cannot fall below
400/400 and no compound can become a certain zero.

## Stage 3 — go / no-go for the slot

Report, before uploading, the **change-set size k** = the number of the 400
files whose bytes differ from the live archive.

⛔ **STOP if k < 10.** Replacing a scored 71.5 % entry costs the live score for
at least 12 h, and a change set under 10 compounds (≈ 5 in the scored 200) is
too thin to be worth that. Slots are not the scarce thing — ~22 remain — the
live entry is.
⛔ **STOP if local `pb22` != 400/400, or any `d_cat > 11.83 Å`.**
⛔ **No experimental submission within 48 h of 2026-12-16 23:59 UTC.**

## Stage 4 — what the board will be read for

One knob, one slot, report link carried (`model_tag`), `open_code` unchecked,
all identity fields empty.

| outcome | reading | action |
|---|---|---|
| successes **> 143** | multi-seed + stereo-gated medoid works | keep, and run a third seed |
| successes **= 143** | the pool diversified but selection still cannot use it | revert at the next slot, close the selector line |
| successes **< 143** | the medoid actively picks worse | revert at the next slot, and record it against `Finding 175` |

⛔ **Do not read the `BiSyRMSD` mean on its own.** Both entries will carry
`PB = 200`, so the mean is fully conditional and moves with successes; report
both, and never quote the mean as evidence of better poses while a penalty term
could be leaving (the error made on 186, §8z).

## Honest prior, stated before the result

a competing team gained **+4 compounds** going from a single trunk to two. We go from
`1 × 10` to `2 × 10`, which is strictly more pool than their `2 × 5` — but our
baseline is **not** theirs: we already select gate-first, and we already repair
stereochemistry in place (15/16 rebuilt, 9/10 scored), which their pipeline
handles by sending 39 compounds to docking instead. **Part of their +4 may be a
gain we have already banked by another route.**

⚠️ And our own data is not encouraging about selectors: of3-ob's confidence
picks valid poses **worse than random** (z = −3.8), the Boltz-2 medoid was null,
and `smina/vinardo` behind the gate was null (z = +0.22). None of those was
tested on a genuinely multimodal pool, which is the whole point of this arm —
but the prior is what it is.

**Pre-registered expectation: 0 to +4 compounds, with 0 entirely plausible and a
loss possible.** The thing that makes it worth one slot is not the size of the
prior; it is that this is the only remaining lever a competitor has *measured*
on our own checkpoint, and that the stop rules above cap the cost at one slot
and 12 h of live score.

---

# OUTCOME — Stage 1 STOPPED the arm (2026-12-05)

**The pre-registered Stage 1 stop rule fired. No submission was made. Stages
2–4 were never run, and the live `71.5 %` entry was not touched.**

## The run

Seed **101** (the Protenix CLI's own default, chosen for that reason rather than
by trying any), same checkpoint `protenix_base_20250630_v1.0.0`, same input
JSONs and cached a3m pair, `-e 10`, four chunks of 100, into a separate tree.
**WALL 20259 s** against 20054 s for the seed-42 run — the same work.

Counted rather than trusted: **400 dirs, 4000 cif, 4000 confidence json,
`N_SEEDDIR_101 = 400`, `N_SEEDDIR_OTHER = 0`, no query off 10 samples, no
errors.** `px_to_pdb.py --blinded` converted all 4000 with every per-pose
assertion passing. `d_cat` median **5.06 Å** (seed 42: 5.04), max **8.74 Å** —
**4000/4000 inside the 11.83 Å bound**, where seed 42 had one pose at 20.57 Å.

## Stage 1 measurement, against the rule fixed before the data existed

| pool | single-cluster (single-linkage, 3.0 Å) | median pairwise |
|---|---|---|
| seed 42 only (control, same run) | **92.2 %** | 0.303 Å |
| seed 101 only | 91.2 % | 0.322 Å |
| **MERGED 20 samples** | **89.5 %** | 0.418 Å |

Threshold was **85 %**. Merged is **89.5 %** → **STOP.** The control arm
reproduces the recorded 92.2 % exactly, so the instrument is the same one.

## Why it stopped — the seed is exchangeable with the sample index

An aggregate stop does not say *what* was inert, so `scripts/px_seed_is_a_knob.py`
decomposed the merged pool's spread per compound, in one superposed frame:

| quantity | median | p90 |
|---|---|---|
| **within**-seed pairwise RMSD | 0.303 Å | 1.156 Å |
| **cross**-seed pairwise RMSD | 0.436 Å | 1.538 Å |
| ratio cross/within | **1.08** | 2.54 (p10 = 0.94) |

⭐⭐ **A second seed is a redraw of the first.** Cross-seed spread is within 8 %
of within-seed spread, with p10 = 0.94 — for the typical compound the two seeds
are no further apart than two samples of one seed. Only **26 of 400** compounds
have their seeds disagreeing by ≥ 2.0 Å (median).

The seed is not a *label*: cross-seed RMSD is 0.436 Å, not 0, so the draws did
change. It is simply **exchangeable with the sample index** — `2 × 10` is a
20-sample pool and nothing more. So:

* ⛔ **a third seed is closed too**, and by measurement, not by extrapolation:
  more seeds buy more samples, which is a lever already known to be capped
  ([[oracle-ceiling-bounds-selection]], [[max-over-samples-depends-on-variance]]);
* the binding constraint was never the seed count but the **pool's variance**,
  which this target's conditioning pins.

## ⛔ Erratum against this document's own premise

Stage 1 was written expecting the knob either to engage or not. It engaged
mechanically and still failed, which **re-reads the competitor number that
motivated the arm.** a competing team's `1 × 10 → 2 × 5` gain of 133 → 137 held the
sample budget constant and only split it across seeds. On our pools that split
produces no extra diversity, so **their +4 cannot have come from pool diversity**
— it has to be their *selector and stereo handling*, which is the part of their
pipeline we already do by another route (15/16 rebuilt in place, 9/10 scored,
against the 39 compounds they divert to docking).

⭐ The general lesson, filed because it was paid for twice: **cite a competitor's
delta together with what they changed to get it.** "Multi-seed gained +4" and
"splitting a fixed sample budget across two seeds gained +4" are different
claims, and only the second one is theirs.

## Cost

One GPU run (5.6 h) and no submission slot. Everything downstream —
`px_multiseed_select.py`, its stereo/admissibility/support rounds, the packaging
step — was written and is unused; it stays on disk because the selector is
generic over pools, not over seeds.
