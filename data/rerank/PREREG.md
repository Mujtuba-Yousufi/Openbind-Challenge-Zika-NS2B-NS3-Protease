# Pre-registration — ensemble-consistency reranker

Written 2026-11-22, **before** any candidate pose was scored. The candidate
generation job was running when this was written; no score had been computed
against it.

Context: PLAN.md 7e/7f closed the transplant as a *producer* (27-30 % through
the three gates). The surviving idea is the library as a *judge*. A cofold run
emits ~5 poses and the submission takes one; PoseBusters does not discriminate
pose accuracy (7f: 22 of 27 failures are pose-gate failures, only 5 are
PoseBusters-only), so a selector is the open slot.

## Measured first, used as the null

The field is crowded and every score must be read against that, not against
zero ([[fnac-must-be-read-against-the-flat-null]]):

* 180 site-0 ligands, 4052 heavy atoms in a ~2226 A^3 occupied region
  = **1.82 atoms/A^3**, ~55x bulk water density.
* True ligand atoms, own entry held out: nearest other-entry atom
  **median 0.15 A, 98.9 % within 1.0 A**.
* Random points inside the occupied region: **median 1.03 A, 48.3 % within
  1.0 A**. So **48 % is the floor for `cov`**, not 0 %.

Parameters fixed from that geometry and not tuned afterwards:
`COV_R = 1.0 A`, `SIGMA = 0.5 A`, `CON_OUT = 3.0 A`. A sweep over `COV_R` is
reported as a sensitivity check, not as a choice.

## Hypotheses and decision rules

**H1 — sanity.** With the query's own entry held out, each score ranks the true
crystal pose above a 2.0 A translated decoy for **>= 90 % of the 180 site-0
entries**. Any score failing this is dropped before H4. This proves little on
its own: a translated ligand pushes into protein, so passing H1 is necessary and
nowhere near sufficient.

**H2 — chemical-holdout floor.** Repeat H1 holding out every field entry with
Tanimoto > 0.4 to the query. Reported as a measurement, no pass/fail: it
separates "a near-twin is in the library" from "the pocket has a shape". The
permissive number is what a real submission sees; the strict number is the floor.

**H3 — headroom, and this one can close the arm.** On the 37 x 5 candidate set,
oracle top-1 (lowest true BiSyRMSD) must clear all three gates for at least
**incumbent + 3** queries. If the oracle is not meaningfully better than the
incumbent blind rule, no selector can matter and the arm closes here regardless
of H1/H2.

**H4 — the real claim.** The best score from H1 selects top-1 per query. To
count as working it must **both**:
 1. clear the gates for strictly more queries than the incumbent
    (`rank_incumbent == 0`, i.e. max `n_mcs`), and
 2. win a paired sign test over the 37 queries on the selected pose's BiSyRMSD,
    more wins than losses, one-sided p < 0.05.

Beating random selection is **not** sufficient — the incumbent is the baseline.

**Stated in advance:** if H4 fails, this is reported as a null result and the
reranker is not used. No post-hoc score, radius, or subgroup will be promoted
to rescue it; any such exploration is labelled exploratory and is not the
verdict.

## Amendment 1 — H3's oracle was mis-defined (recorded, not rewritten)

Made after the 12-query interim, before the full run was evaluated. The interim
produced an impossible number: `occ` cleared 7/12 while "oracle" cleared 6/12.
A selector cannot beat an oracle, so the oracle was wrong.

Cause: H3 above defines the oracle as **lowest true BiSyRMSD**, but clearing the
gates is not a monotone function of BiSyRMSD — the lowest-RMSD candidate can
fail PoseBusters while a slightly worse one passes. An RMSD-oracle can therefore
clear fewer queries than a real selector.

Fix: headroom is measured against a **gate-oracle** (does *any* candidate clear
all three gates). Both are reported. This makes H3 harder, not easier: on the
interim the gate-oracle ceiling is 7 rather than 6. The H4 criteria are
unchanged.

A second, secondary statistic is added and **labelled as not pre-registered**:
McNemar on the gate outcome. The interim showed the pre-registered sign test is
dominated by ties (6 of 12 queries pick the same pose), so it cannot reach
p < 0.05 on a small discordant set. McNemar does not overturn the primary test;
it distinguishes "failed for lack of power" from "failed for lack of effect".

## Power, computed before the n=37 result was read

[[sample-size-does-not-buy-resolution]]: state the detectable effect before
claiming one. Exact binomial tail for the discordant pairs (b = queries the
score clears and the incumbent does not, c = the reverse):

| b | c=0 | c=1 | c=2 |
|---|---|---|---|
| 4 | 0.0625 | 0.1875 | 0.3438 |
| 5 | **0.0312** | 0.1094 | 0.2266 |
| 7 | 0.0078 | **0.0352** | 0.0898 |
| 9 | 0.0020 | 0.0107 | **0.0327** |

So p < 0.05 needs **b >= 5 with c = 0**, b >= 7 with c = 1, b >= 9 with c = 2.
The smallest detectable improvement is about **+5 queries clean** (10/37 ->
15/37). Anything smaller is inside the noise at this n however good the point
estimate looks, and the 12-query interim's 4-0 (p = 0.0625) is exactly that
case: it could not have reached 0.05 no matter how clean it was.

## Known limitations, acknowledged in advance

* The candidates are *transplants*, not cofold poses. They are realistic in the
  ways that matter here (physically embedded, in the pocket, whole-body
  placement wrong by 1-10 A) but a cofold pose set has a different error
  distribution, so H4 transfers as a direction, not as a number.
* n = 37 queries. A selector improvement smaller than ~3 queries is inside the
  noise ([[sample-size-does-not-buy-resolution]] — compute the power before
  claiming a resolution).
* `cfp` is scored against the candidate's *shipped* receptor, which is a
  template's, so receptor-conformer error is inside the score. That is correct
  for the production case.

## Outcome, recorded 2026-11-22 after the n=37 run

* **H1 PASS** for `occ`, `con`, `cfp`. **FAIL** for `cov` (76.8 %) and
  `cov_typed` (89.3 %), both with a true median of exactly 1.000 — saturated,
  dropped before the selector test as the rule required.
* **H2**: the strict chemical holdout barely moves H1 (margins 1.497 → 1.337
  for `occ`). The signal is pocket shape, not scaffold memory.
* **H3 PASS**: incumbent 10/37, gate-oracle 16/37, headroom **+6** (line: +3).
  Only 13 of 37 queries are decidable at all.
* **H4 FAIL for every score.** `con` 15/37 (+5) but sign test 11-10, p = 0.50;
  `occ` 13/37 (+3), 12-10, p = 0.42. The secondary McNemar gives `con`
  b=5 c=0, p = 0.031 — but that **does not survive the strict holdout**
  (b=5 c=1, p = 0.109), so the exploratory statistic does not rescue it either.

**The stated consequence applies: this is a null result and the reranker is not
used.** The ablation and the direction test say the idea is not refuted — `cen`
is at chance (18/34) while `occ`'s within-query direction is correct in 29/37
(p = 0.00038) — so what failed is this score's top-1 resolution, not the premise
that the ensemble is a judge. Follow-ups are listed in PLAN.md 7g and none is a
claim.

A third flaw in this document, found only after it failed: the primary test is a
sign test on **raw BiSyRMSD**, which counts a 6 Å pose becoming 8 Å as a loss
although both fail every gate. For a gated metric the outcome variable should be
the gate. That is why McNemar and the sign test disagree here. It stands as
primary because it was registered; the fix is a new pre-registered test on fresh
data.
