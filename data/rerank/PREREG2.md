# Pre-registration 2 — contact-profile score, redesigned against the distribution

Written 2026-11-22, **before** the new score was implemented and before any
fresh candidate existed. It supersedes nothing in `PREREG.md`; that document's
verdict (H4 failed, the reranker is not used) stands and is not reopened here.

## What this tests and why

PLAN.md Finding 21 diagnosed `cfp`'s failure rather than merely recording it.
Two convenient explanations were refuted: it is **not** a receptor confound
(fixing the receptor moves within-query rho only +0.033 → −0.100) and **not** an
insensitive profile (the within-query spread exceeds the ensemble IQR for 5 of
the 8 canonical residues, reaching 2.67× at B135). The profile moves; the score
fails to read it.

The named defect is the **target**. `cfp` charges `|x − median| / IQR`, which
rewards a pose for being *typical*. The median is an average over 177 ligands
spanning 7–58 heavy atoms, so a large, correctly placed ligand that legitimately
reaches closer to B150 than a typical fragment is penalised for being correct.
That is a location model where the data supports a distribution model.

This pre-registers the implied fix and a test of it on queries that the
diagnosis never touched.

## The new score, fully specified before implementation

Unchanged from `rerank_consistency.py`: `CANON_POCKET` (B51, B130, B131, B132,
B135, B150, B151, B161), `contact_profile` (per residue, the minimum
ligand-heavy-atom to residue-heavy-atom distance), the exclusion sets (own entry
always; Tanimoto > 0.4 twins under the strict holdout), the 1.0 Å frame gate.

**`cfd` — contact-profile density (PRIMARY).** For each canonical residue k:

    V_k   = { prof_k(e) : e in the held-out ensemble }, NaN dropped
    h_k   = max( 0.9 * min(sd(V_k), IQR(V_k)/1.34) * n^(-1/5), 0.25 )   # Silverman, floored
    p_k(x)= (1 / (n * h_k * sqrt(2*pi))) * SUM_v exp( -(x - v)^2 / (2 * h_k^2) )
    m_k   = max of p_k over 512 grid points on [min(V_k) - 3h_k, max(V_k) + 3h_k]
    s_k   = log( p_k(x_k) / m_k + FLOOR ),   FLOOR = 1e-3

    cfd = mean over residues with a valid x_k of s_k      # higher is better

Dividing by each residue's own peak density makes the terms dimensionless and
comparable across residues, and `FLOOR` caps any single residue's penalty at
log(1e-3) = −6.91 so one unreachable residue cannot dominate the mean. The
bandwidth floor of 0.25 Å stops a tight cluster of ensemble values producing a
spike that only an exact match could sit on.

Why this is the fix and not a tweak: `−log p` is nearly flat across the whole
region the ensemble actually occupies and rises steeply only where it does not
go. A value that is unusual but observed costs almost nothing; a value outside
the observed range costs a great deal. "Be plausible" replaces "be typical".

⚠️ Stated in advance as the cost of this change: if a residue's ensemble
distribution is broad, `cfd` will be close to flat across the bulk and will
discriminate mainly in the tails. That is the intended trade and it is also the
most likely way this fails.

**`cfs` — size-matched variant (SECONDARY, one named variant only).** Identical,
except V_k is built only from ensemble entries whose heavy-atom count n_e
satisfies |log2(n_e / n_q)| ≤ 0.5 (within ~1.41× of the query). If fewer than 30
entries qualify, widen the window in steps of 0.1 in log2 until 30 do.

Every constant above is fixed now and will not be changed in response to a
result. No other variant — different bandwidth rule, different FLOOR, a trimmed
residue set, a different k — will be reported as a candidate.

## The test set: fresh, and the whole of what is left

**72 queries**: every site-0 library entry that is outside the 4–10 Å NaN band
and was **not** among the 37 of PREREG 1 (`data/rerank/queries72.txt`). No
selection of any kind inside that pool — it is the complete complement, so there
is no room to pick a favourable subset.

Candidates: the same generator, `make_candidate_poses.py --k 5 --n-conf 24`, so
k is held fixed and this test changes exactly one thing. Candidate 0 is the
incumbent blind rule `(n_mcs, −size_disparity)`, giving a free paired baseline.

## Hypotheses and decision rules

**H5 — sanity.** Leave-one-out over the site-0 crystals, `cfd` must rank the true
pose above a 2.0 Å translated decoy for **≥ 90 %** of entries, the same line H1
used. Failing drops `cfd` before H6. This uses no benchmark pose, so it may be
run before the candidates finish, and it proves little on its own.

**H6 — PRIMARY.** On the 72 fresh queries, top-1 selection by `cfd` must **both**:
 1. clear all three gates for strictly more queries than the incumbent, and
 2. win a one-sided exact **McNemar** test on the **gate outcome**, p < 0.05.

> **Deliberate change from PREREG 1, made before any new data exists.** PREREG 1's
> primary was a sign test on raw BiSyRMSD, which charges a 6 Å pose becoming an
> 8 Å pose as a loss although both fail every gate. For a hard-gated metric the
> outcome variable must be the gate. That flaw was found only after PREREG 1
> failed, so it could not be fixed there; it is fixed here, in advance, in the
> only legitimate way — a new pre-registration on data not yet seen. The sign
> test on BiSyRMSD is still computed and reported, now as a secondary.

**H7 — direction (reported as a measurement, with a line stated).** Within-query
Spearman between `cfd` and BiSyRMSD has the correct (negative) sign in more than
half of the queries with ≥ 3 evaluable candidates, exact binomial one-sided
p < 0.05. This is precisely what `cfp` failed (5/12, chance) and `occ` passed
(29/37, p = 0.00038). **A pass here with a failure at H6 means the target fix
worked and the top-1 conversion is still the bottleneck** — that is a real
finding about the redesign and is not a pass of H6.

**H8 — out-of-sample replication, pre-registered so it cannot be read
selectively.** `con` and `occ` are carried through unchanged on the fresh 72.
Lines stated before the data: on the discovery set `con` cleared +5 over the
incumbent and `occ` +3, with within-query direction correct in 24/35 and 29/37.
A replication = clears strictly more than the incumbent **and** the direction
test holds. This changes nothing about §7g's verdict either way; it is here so
that a failure to replicate is recorded as readily as a success.

**Stated in advance.** If H6 fails, `cfd` is a null result and the `cfp` line
closes — no post-hoc score, radius, subgroup, or the `cfs` variant will be
promoted to rescue it. If `cfd` fails H6 and `cfs` passes it, that is a
**hypothesis for a third test on new data**, not a result. If H6 passes, a
consistency judge goes into the pipeline at the point a pose set exists to judge.

## Power, computed before any result is read

Discovery set: 13 of 37 queries (35 %) were decidable at all — in the rest every
candidate agreed on the gates — and `occ` produced 7 discordant pairs. Scaling to
72 queries: expect **~25 decidable, ~14 discordant**.

Exact one-sided McNemar tail, P(X ≥ b | b+c, 0.5):

| b | c=0 | c=1 | c=2 | c=3 | c=4 |
|---|---|---|---|---|---|
| 5 | 0.0312 | 0.1094 | 0.2266 | 0.3633 | 0.5000 |
| 7 | 0.0078 | 0.0352 | 0.0898 | 0.1719 | 0.2744 |
| 9 | 0.0020 | 0.0107 | **0.0327** | 0.0730 | 0.1334 |
| 10 | 0.0010 | 0.0059 | 0.0193 | **0.0461** | 0.0898 |
| 12 | 0.0002 | 0.0017 | 0.0065 | 0.0176 | **0.0384** |

At ~14 discordant pairs, p < 0.05 needs **b ≥ 9 with c ≤ 2** — a net gain of
about **+7 queries**.

⚠️ **Doubling n does not halve the detectable effect**
([[sample-size-does-not-buy-resolution]]). The significance line sits near
1.64·√(b+c), so the detectable *net* gain rises from ~4.3 at 7 discordant pairs
to ~6.1 at 14. What improves is resolution as a **fraction of the decidable
queries**: 5/13 = 38 % on the discovery set against 6/25 = 24 % here, about
**1.6× better**. That is the whole gain from 72 queries, and it is stated now so
it cannot be oversold afterwards.

## Known limitations, acknowledged in advance

* **The fresh 72 are not a random draw.** §7f selected its 39 queries stratified
  across `n_mcs`, so what remains is the complement of a stratified sample and
  skews larger: median 26 heavy atoms against 22 on the discovery set. The paired
  comparison *inside* the fresh set is unaffected, but the incumbent's base rate
  here need not be 27 %, and the two sets' success rates are **not** directly
  comparable. Worth saying plainly: this skew runs in the direction that
  **favours** the hypothesis, since the diagnosed defect was large ligands being
  penalised. So a pass is weaker evidence than it looks, and a failure is
  stronger.
* Candidates are transplants, not cofold poses. The error distribution differs,
  so a result transfers as a direction, not a number.
* The field for a fresh query still contains the other 71 fresh entries. Holding
  out the query removes only itself; the Tanimoto 0.4 holdout is the control for
  chemical twins, exactly as in PREREG 1, and both holdouts are reported.
* `cfd` is scored against the candidate's own shipped receptor, as `cfp` was.
  Finding 21 showed that choice is worth ~0.13 in rho, and it is the correct
  condition for production.

## H5 outcome, recorded 2026-11-22 before any fresh candidate was scored

Leave-one-out over the 177 site-0 crystals, entry-only holdout, identical
harness and identical 90 % line to H1.

| score | true median | vs translate 2 Å | vs rot 90° | vs rot 180° | H5 |
|---|---|---|---|---|---|
| `cfp` (the old target) | −0.448 | 99.4 % | 98.9 % | 98.3 % | pass |
| **`cfd`** | −0.288 | **100.0 %** | 100.0 % | 97.7 % | **PASS** |
| **`cfs`** | −0.233 | **100.0 %** | 100.0 % | 97.2 % | **PASS** |

Both clear, so neither is dropped before H6. The margin is where the change
shows: true-minus-translated goes from a median +1.276 (10th percentile +0.831)
for `cfp` to **+2.612 (10th +1.516)** for `cfd` and +2.897 (+1.758) for `cfs`.
The distribution target roughly doubles the separation on this task.

⚠️ That is a sanity gate and it proves very little, exactly as stated above: a
translated ligand drives into protein and a field that merely knew "where there
is room" would pass. `cfp` passed H1 too, and then scored at chance within a
query. Nothing here anticipates H6.

Recorded for the record before the fresh candidates exist: the canonical
residues' ensemble IQRs are **0.31–1.33 Å**, so `cfp`'s `max(IQR, 0.5)` scaling
was floored at 0.5 for 5 of the 8 residues — it was close to an unweighted mean
absolute deviation. `cfd`'s bandwidth floor is 0.25 Å, so it resolves finer.

## ⛔ ERRATUM, found 2026-11-23 while running the H6 pipeline

**The premise quoted in this document for H7 is wrong, and the error is mine.**

This document states that `cfp` "failed (5/12, chance)" on within-query
direction, taken from PLAN.md Finding 21. That number was computed by
`diagnose_cfp.py` on the **12-query interim set** (`data/rerank/partial/`,
65 candidates), not on the 37-query discovery set. Re-running the identical
script on the full 37 queries:

| quantity | Finding 21 / this document | full 37-query set |
|---|---|---|
| `cfp` within-query mean rho | +0.033 | **-0.232** |
| `cfp` correct sign | **5/12 (chance)** | **25/37 (p = 0.024)** |
| receptor confound | +0.033 -> -0.100 | -0.232 -> **-0.216** |
| residues where within-query SD > ensemble IQR | 5 of 8 | **4 of 8** |
| largest ratio (B135) | 2.67x | **1.72x** |

Consequences, stated plainly:

1. **`cfp` was never at chance within a query.** On the full set its direction
   was already correct and significant, sitting between `con` (24/37) and `occ`
   (29/37). H7's framing here — "this is precisely what `cfp` failed" — is
   false, so **a `cfd` pass at H7 is not evidence the redesign fixed anything.**
2. **The defect was mis-located.** Finding 21 concluded "the profile moves and
   the score fails to read it". On the full set the score does read it. What
   `cfp` actually fails is the **top-1 conversion** (10/37, b=2 c=2, identical
   to the incumbent) — which is Finding 19.3's conclusion for every score in
   this family, not a defect specific to the median target.
3. **H6 is unaffected and still stands.** It is a fixed decision rule applied to
   data that did not exist when it was written. The erratum damages the
   *motivation* for the redesign and the *interpretation* of H7. It does not
   touch the primary test, and the primary test is not reopened because of it.

The general lesson, recorded because it cost a whole arm: an interim number
from a smaller subset was promoted into a named Finding and from there into a
pre-registration, where it became the stated reason for a redesign. A figure
carried between scripts must carry its n with it.

## H6 outcome, recorded 2026-11-23 — the primary FAILS

313 candidates generated for the 72 fresh queries (46 embed failures, 1 no-MCS,
6KK2 produced none); 303 evaluable, **69 queries** with truth. PoseBusters
variant pb22 (pb18 identical). Frame fit median 0.423 A, max 0.498 A.

| score | cleared /69 | vs inc | b | c | McNemar p | H6 |
|---|---|---|---|---|---|---|
| incumbent | 39 (56.5 %) | — | — | — | — | — |
| `occ` | 41 | +2 | 4 | 2 | 0.344 | FAIL |
| `con` | 44 | +5 | 5 | 0 | 0.031 | PASS |
| `cfp` | 41 | +2 | 5 | 3 | 0.363 | FAIL |
| **`cfd` (PRIMARY)** | **41** | **+2** | **6** | **4** | **0.377** | **FAIL** |
| `cfs` | 41 | +2 | 6 | 4 | 0.377 | FAIL |
| `cen` (trivial) | 36 | -3 | 5 | 8 | 0.867 | FAIL |
| gate-oracle | 47 (68.1 %) | +8 | | | | ceiling |

Tanimoto 0.4 holdout: `cfd` identical (41, +2, p = 0.377); `cfs` 42 (+3,
p = 0.254). Both fail.

**The stated consequence applies, unchanged:** `cfd` is a null result and the
`cfp` line closes. `cfs` did not pass either, so even the hypothesis-for-a-
third-test clause is not invoked. Nothing here is reinterpreted, re-thresholded
or sub-grouped.

Worth recording: the redesign did not move the selection at all. `cfp`, `cfd`
and `cfs` each clear exactly 41. The target change roughly doubled the H5
margins and changed the top-1 picks almost not at all.

**H7 passes for `cfd` (41/62, p = 0.0076) and the pass is worthless.** `cfd` is
*worse* than the `cfp` it replaced (43/62), and the trivial `cen` ablation
passes more strongly (43/62, p = 0.0016) while selecting 3 queries *below* the
incumbent. A significant within-query direction therefore does not distinguish
this machinery from "distance from where ligands usually sit", and H7 was
mis-written as a test that could credit the redesign. Combined with the erratum
above, the entire H7 framing is withdrawn.

**H8: `con` replicates, `occ` does not survive the twin holdout.** `con` +5
entry-only (p = 0.031) and +4 under Tanimoto 0.4, direction 47/62 both ways —
a second pre-registered clearance on a disjoint query set. `occ` +2 entry-only
but **+0** under Tanimoto 0.4, so part of its discovery margin was scaffold
memory. Neither is promoted by this document; `con` has earned a third
pre-registration of its own, with `cen` as a mandatory ablation.
