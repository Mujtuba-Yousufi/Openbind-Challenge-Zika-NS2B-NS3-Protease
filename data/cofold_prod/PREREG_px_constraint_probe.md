# PREREG — Protenix v0.5.0-constraint conditioning probe

Filed 2026-12-09, BEFORE any constrained pose exists. Spends **zero submission
slots** through Stage 1.

## Question

PLAN.md "Path 3" asked whether pocket/contact conditioning improves
**orientation accuracy** on Protenix. §8ad closed it on a different ground
(the v1.0.0 checkpoint has no constraint weights), and §8al called the separate
`protenix_base_constraint_v0.5.0` checkpoint "pointless" because it cannot
rescue off-site poses. That answers the site question, not the orientation one.
This probe asks the orientation question directly.

## Why a local readout exists this time

`protenix_base_constraint_v0.5.0` trained on PDB **before 2021-09-30**. All
**150 of 150** bench150 references were deposited 2023-06-14 .. 2026-04-15, so
every reference is held out for THIS model. v1.0.0 never had that (135/150 were
in its window). Real crystal references, no circularity.

Caveats, stated now:
* v0.5.0 is an older, weaker base. Its absolute accuracy is likely well below
  the shipped engines (which carry `of3-ob` fine-tuning on this target).
* B2 constraints come from analogue crystals. Bench analogues exclude the
  query's own entry and any library entry with the same stereo-stripped
  canonical SMILES. The blinded 400 are in the same regime (391/400 share the
  crystal form), so this is the realistic setting, not a leaky one.

## Arms (identical except the `constraint` block; 5 samples, seed 42)

| arm | constraint |
|---|---|
| B0 | none (null for the constraint model) |
| B1 | pocket: catalytic Ser (construct pos 126, motif `GTSGSP`), max_distance 6 A |
| B2 | pocket: Ser + up to 8 analogue contact residues, max_distance 6 A |

Analogue residues: up to 3 library analogues (site 0, MCS >= 8 atoms and >= 50 %
of the query), residues within 4.0 A of the analogue's MCS atoms, kept if in
>= 2 analogues (or the single one). Residue sets only, never coordinates.
Queries with no qualifying analogue get B2 == B1; reported as a stratum.

Instrument: `px_to_pdb.py` -> `of3_score.py` -> `ost_score_permissive.py`.
Success = BiSyRMSD < 1.5 A AND lDDT-PLI > 0.8, confidence argmax among the 5.
One instrument for all arms.

## Recorded at build, before any score

* Inputs built: 150 queries x 3 arms (`data/px_constraint/px_bench_B{0,1,2}.json`,
  `px_bench_audit.csv`). **121/150** queries carry analogue residues; **29**
  have none, so B2 == B1 there.
* B2 residue-count histogram: 8 residues x60, 1 x29, 7 x17, 5 x14, 6 x13, 9 x11,
  4 x4, 2 x1, 3 x1.
* ⚠ The residue sets are **generic**: Ser126 (150/150), 142 (114), 152 (112),
  121 (90), 42 (70), 143 (70). A pocket constraint built from the same ~6
  residues for most queries may carry little orientation information. This is
  a known weakness of B2 as specified; it is NOT to be patched after seeing a
  score. If B2 ~ B1 the decode already covers it.

* **B0 recorded 2026-12-09 ~09:00 UTC, BEFORE any B2/B1 score exists:** 150
  dirs, 750 cifs, 150/150 queries `#pocket:0`. Confidence-argmax success
  **40/150 = 26.7 %**, oracle best-of-5 **52/150 = 34.7 %**, selected BiSyRMSD
  median 2.99 A, 10 genuinely unscoreable samples. `d_cat` <= 11.83 A on
  702/750 poses: **48 off-site poses** without a constraint (this is the site
  failure B1/B2 should repair; it is NOT the orientation question).
  Data: `data/cofold_prod/bench_armPXB0_samples.csv`.
  Consequence for the bar: B2 must reach >= 40 % (i.e. >= 60/150, +20 queries
  over B0) AND D >= +8 pp. A pure site repair of the 48 off-site poses cannot
  by itself produce D >= +8 pp unless most of them were otherwise near-correct.
  So **report B1 - B0 first**: whatever B1 buys is the SITE effect, and the
  ORIENTATION effect is B2 - B1, not B2 - B0.

## Wiring gate (a null must not be a bug)

Before reading any score: for every arm, the run log must show the constraint
parsed (`#pocket:` > 0 for B1/B2, absent for B0), 150 directories, 750 cifs.
**An exact-zero B2-vs-B0 difference is a wiring failure until proven otherwise.**

## Primary and prior

Primary: success(B2) - success(B0), paired exact McNemar, n = 150.
Resolution: ~+9 pp is the minimum detectable effect at ~20 % discordance.

Filed prior on D = success(B2) - success(B0):

| D | P |
|---|---|
| <= -4 pp | 0.15 |
| -4 .. +4 | 0.40 |
| +4 .. +8 | 0.20 |
| >= +8 | 0.25 |

Secondary (descriptive): B1-B0, oracle best-of-5 for all arms, the no-analogue
stratum, B0 absolute level, and B0 vs `bench_armPX_samples.csv` on the 15
post-2025-06-30 entries.

## Decode (fixed now)

* **D >= +8 pp, p < 0.05, AND B2 absolute success >= 40 %, AND B2 - B1 >=
  +4 pp** (amended 2026-12-09 after B0 and BEFORE any B1/B2 score: the Stage 2
  targets are already on-site, so only the ORIENTATION effect B2 - B1 matters
  for them) -> proceed to Stage 2.
* **D in +4 .. +8 pp**, or the gain is only in oracle -> Stage 2 NOT run;
  record as underpowered, Path 3 stays open but unspent.
* **D < +4 pp** -> Path 3 CLOSED on measurement. Stop. No slot.
* B1 > B2 or B1 ~ B2 means the analogue residues add nothing beyond the Ser
  pocket; Stage 2 then uses B1 only if B1 - B0 clears the same bar.

## Stage 2 (NOT authorised until Stage 1 passes; filed in outline)

Run the winning arm on the blinded compounds the shipped pose is least likely
to have right: the `d_core >= 2 A` set from `crystal_core_check.py`
(site-gated, 56). Gate every constrained pose with the production gate
(`d_cat` <= 11.83 A, full pb22, stereo). Swap only where the constrained pose
(a) is admissible and (b) its core agrees with the analogue's, and (c) the
shipped pose's own `d_core >= 3 A`. Payload must be large enough for S to show
it (~20 swaps) or it is folded into the final archive as a decision, not sent
as an experiment (F238). Needs the user's go-ahead before any upload.

## Do not do

* Do not read B2 against `d_core` on the blinded set as evidence: constraints
  derive from the same analogues.
* Do not spend a slot on Stage 1 results.
* Do not tune `max_distance`, residue counts or thresholds after seeing a score.

---

## RESULT (Stage 1, 2026-12-09, all three arms scored by one instrument)

150 queries x 5 samples each, seed 42, `protenix_base_constraint_v0.5.0`, wiring
gate passed for every arm (150 dirs, 750 cifs; B0 `#pocket:0` x150, B1/B2
`#pocket:>0` x150). `d_cat` <= 11.83 A: B0 702/750 (48 off-site), B1 750/750,
B2 750/750.

| arm | argmax | oracle best-of-5 | selected BiSyRMSD median |
|---|---|---|---|
| B0 none | 40/150 = 26.7 % | 52 | 2.99 A |
| B1 Ser pocket | 44/150 = 29.3 % | 60 | 2.72 A |
| B2 Ser + analogue residues | **51/150 = 34.0 %** | 64 | 2.21 A |

Paired exact McNemar (`scripts/px_constraint_compare.py B2 B0 B1`):

| contrast | argmax | p | oracle | p |
|---|---|---|---|---|
| B2 - B0 | +7.3 pp (14 v 3) | 0.0127 | +8.0 pp | 0.0118 |
| B2 - B1 (orientation) | +4.7 pp (11 v 4) | 0.1185 | +2.7 pp | 0.4545 |
| B1 - B0 (site) | +2.7 pp (8 v 4) | 0.3877 | +5.3 pp | 0.0386 |

Strata for B2 - B0: has-analogue n=121 +7.4 pp (p 0.035); no-analogue n=29
(B2 == B1 by construction) +6.9 pp (2 v 0).

### Decode, applied exactly as filed

* B2 - B0 = +7.3 pp is in the **+4 .. +8 pp** band, below the +8 pp bar; B2
  absolute 34.0 % is below the 40 % bar. -> **Stage 2 NOT run.** The filed
  reading is "underpowered; Path 3 stays open but unspent".
* The amended orientation condition (B2 - B1 >= +4 pp) is met on the point
  estimate (+4.7) but is NOT significant (p 0.12; 11 v 4).
* No threshold was changed after any constrained score.

### Honest reading, stated with its limits

* The ordering B0 < B1 < B2 is monotone on both argmax and oracle, and the
  B2 - B0 contrast is individually significant. That is a real, small effect
  of conditioning this older model.
* Its size is modest relative to what a payload needs: B2 reaches 34 % on
  references held out for v0.5.0. The blinded suspects are the compounds the
  SHIPPED engines get wrong; nothing here shows B2 beats the shipped pose on
  them, and no local reference exists on that set.
* The orientation increment (B2 - B1) is 7 net queries at p = 0.12. It is not
  resolved at n = 150 and no analysis here can resolve it further without new
  queries.
* The analogue residue sets were generic (Ser126 + ~5 recurring residues).
  That is the filed weakness; it was not patched.

Data: `data/cofold_prod/bench_armPXB{0,1,2}_samples.csv`; inputs
`data/px_constraint/`; scripts `px_constraint_inputs.py`,
`px_constraint_compare.py`, `wsl/px_constraint_run.sh`, `wsl/px_constraint_drive.sh`.
Cost: 0 slots, ~4.5 GPU-hours, plus an unplanned 5.3 GB ESM2-3B download
(required by this checkpoint; cached in WSL `~/.cache/torch/hub`).
