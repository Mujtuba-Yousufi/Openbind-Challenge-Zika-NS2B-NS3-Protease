# Pre-registration 3 — `con` (local contrast) as the declared primary

Written 2026-11-24, **before** any candidate pose for this test existed and
before any consistency score was computed on one. Everything in §§1–8 below —
the test set, every constant, the primary decision rule, the mandatory
ablation disqualifier and the power calculation — is fixed by this document and
will not be changed in response to a result.

It supersedes nothing. `PREREG.md`'s verdict (H4 failed; the reranker is not
used) and `PREREG2.md`'s verdict (`cfd` is a null result; the `cfp` line
closes) both stand and are not reopened.

## 1. Why there is a third document at all, and what it is not

`con` is the only score in this arm that has cleared a pre-registered bar twice
on disjoint query sets:

| set | n | incumbent | `con` | b | c | McNemar p | Tanimoto 0.4 |
|---|---|---|---|---|---|---|---|
| discovery (PREREG 1, §7g) | 37 | 10 | 15 (+5) | 5 | 0 | 0.031 | +4, b=5 c=1 p=0.109 |
| fresh (PREREG2 H8, §7h) | 69 | 39 | 44 (+5) | 5 | 0 | 0.031 | +4, direction held |

Neither counts as a result, for one reason each, and both reasons are the point
of this document:

* On the **discovery set** `con`'s McNemar was a *secondary* statistic added by
  Amendment 1 after the primary (a sign test on raw BiSyRMSD) had been found to
  be dominated by ties. PREREG 1's own primary was mis-specified — it charges a
  6 Å pose becoming 8 Å as a loss although both fail every gate — so the number
  that reached p < 0.05 was never the registered test.
* On the **fresh 72** `con` rode along under H8, a pre-registered
  *replication clause* inside a document whose declared primary was `cfd`.
  PREREG2 says so explicitly: "`con` has earned a third pre-registration of its
  own, with `cen` as a mandatory ablation."

So `con` has never been the declared primary of anything. This document makes
it one. The two prior figures are the **reason to test**, not evidence of a
working score, and nothing below treats them as evidence.

⚠️ Recorded so it cannot be quoted later as a result: pooling the two sets gives
b = 10, c = 0 over 106 queries, which as a nominal McNemar tail is
p = 2⁻¹⁰ = 0.00098. **That is not a test.** Those 106 queries are the data from
which `con` was selected out of a family of five scores — two of which
(`cov`, `cov_typed`) were dropped on them and three of which (`cfp`, `cfd`,
`cfs`) were tried on them. A p-value computed on the data that chose the
hypothesis is a description of the search, not inference.

## 2. The test set — the hard part, and the reasoning in full

The 109 site-0 library entries outside the lDDT-PLI NaN band are **completely
consumed**: 37 by PREREG 1, the remaining 72 by PREREG2. Verified against
`data/library/library.csv` — the set difference is empty, there is no untouched
complement, and n cannot be increased by looking harder. Four options were
weighed. Three are rejected on the record; the fourth is used.

### Option A — a held-out slice of the 400 blinded challenge SMILES. REJECTED

The only reference-free gate is PoseBusters. BiSyRMSD and lDDT-PLI both require
the deposited structure, which for a blind challenge does not exist yet. So the
primary outcome variable mandated by §3 below — all three gates — is not
computable on the 400 at all, and the one gate that is computable is the one
7f Finding 12 showed **does not discriminate pose accuracy**: of 27 failures
there, 22 were pose-gate failures and only 5 were PoseBusters-only. A
PoseBusters-only primary would measure physical plausibility, which is not what
a selector is for.

Using the **leaderboard** as the reference was also considered: submit a
`con`-selected and an incumbent-selected submission and compare rates. It fails
on the statistics, not the slots. The leaderboard returns an aggregate success
rate and no per-compound outcome, so b and c cannot be formed and McNemar is
impossible; the two submissions share all 400 compounds, so the naive
two-proportion test is wrong in an unknown direction. It would also spend two
of ~50 submission slots on a test that cannot support a conclusion.

### Option B — entries currently excluded as `site != 0`. REJECTED, twice over

13 entries exist (2 at site 1, 2 at site 2, 1 at site 3, 7 at site 4, 1 at
site 5), of which 6 are outside the NaN band.

1. **Power is zero.** At the discordant rate `con` has actually shown
   (10 discordant pairs in 106 queries, §6), the exact probability of reaching
   p < 0.05 is **0.005 at n = 13** and **0.000 at n = 6**. The minimum
   significant outcome is b = 5 with c = 0; at n = 13 the expected b is 1.2.
2. **The field is the wrong field.** `con` is built from 177 **site-0** ligands.
   For a site-4 query it would be scoring "does this pose sit where *site-0*
   ligands sit", which is a different question with a known answer. A pass would
   be uninterpretable and a failure would be about the field's domain, not the
   score.

### Option C — k-fold or repeated splits over the full 109. REJECTED

This reuses data already read. `con`'s outcome on both halves of the 109 is
known, so any resampling scheme over their union is a deterministic function of
numbers already in `PLAN.md` §§7g–7h: it generates no new information and
cannot be confirmatory, whatever the resampling SE looks like. Its only honest
use is as an *estimate with an interval*, never as a test. Recorded as Option C
so that nobody later mistakes a cross-validated figure on the 109 for a third
clearance.

### Option D — the NaN band, submitted NS3-only. USED

**71 site-0 library entries sit inside the 4–10 Å lDDT-PLI NaN band** and were
therefore excluded from both prior tests. §7c established why the band exists
and that it is **reference-driven**: `SCRMSDScorer` selects the *target's*
binding site at `bs_radius = 4.0` while `LDDTPLIScorer` uses
`lddt_pli_radius + max(thresholds) = 6.0 + 4.0 = 10.0`, so a protein chain whose
nearest approach to the **reference** ligand falls between those radii is kept
by one scorer and dropped by the other, the chain mappings differ in size, and
the challenge's `score_single_structure` raises `ValueError` → NaN. §7c's
`nan_driver_test.py` showed moving *our* ligand rescues 0/4 and moving the
*reference's* rescues 4/4. The pose cannot fix it.

What §7c also recorded, and what makes this option exist, is the one defence
that does work: **ship NS3 only**. `data/nan/nan_diagnosis.json` already had the
configuration — for the two band entries in it (7IB3, 7IAW), `m=ns3|r=auto`
returns lDDT-PLI 1.000 and BiSyRMSD ≈ 0 where `m=auto|r=auto` returns NaN.

**So the first thing this document did was establish what can and cannot be
scored in the band, before fixing any hypothesis.** This uses crystal poses
only — no candidate, no `con`, no selection — so it is a measurement of the
instrument, not of the score.

#### Instrument qualification, measured 2026-11-24 before §§3–8 were written

All 71 band entries were rebuilt as NS3-only predictions carrying their own
crystal ligand (a perfect pose) and scored through all three gates against the
**unmodified two-chain crystal reference**:

```
make_selftest_set.py --protein-chains ns3  →  data/rerank/band/qual_ns3/
score_submission.py  (pred = NS3-only, ref = data/exposure/complexes/)
```

| | result |
|---|---|
| two-chain submission (what the prior tests would have shipped) | **0 / 71** — every entry NaN |
| **NS3-only submission, all three gates (pb22)** | **66 / 71 = 93 %** |
| perfect-pose lDDT-PLI over the 66 | min **0.981**, median 1.000 (gate 0.8) |
| perfect-pose BiSyRMSD over the 66 | max **0.000**, median 0.000 (gate 1.5) |

The band is scorable and, decisively, **the budget is not squeezed**. §7c warned
that NS3-only costs lDDT-PLI 1.000 → 0.886–0.947 at a perfect pose and so eats
most of the 1.2 Å error budget — but that is for *contacting* compounds. For
band entries the reference ligand is ≥ 4 Å from NS2B, so NS2B contributes almost
nothing inside `lddt_pli_radius = 6.0`, and the measurement confirms it: the
worst of the 66 is 0.981, with a 0.181 margin over the gate. **None of the 66 is
below 0.95**, including the 10 whose reference ligand sits at 4.2–6.0 Å. The
error budget on this set is therefore the same ~1.2 Å budget the earlier tests
had, not a reduced one.

**The 5 entries that fail at a perfect pose are excluded**, by a criterion fixed
here and computed before any hypothesis below: an entry cannot be a query if its
own crystal pose does not clear all three gates, because no selector could ever
clear it.

| entry | d(lig,NS2B) | why it fails at a perfect pose |
|---|---|---|
| 5YOD | 8.32 Å | LIG connectivity does not match the CCD SMILES |
| 7ZVV | 4.06 Å | LIG connectivity does not match the CCD SMILES; also still NaN |
| 7H24 | 9.14 Å | PoseBusters `minimum_distance_to_protein` on the crystal |
| 7I1M | 8.10 Å | PoseBusters `minimum_distance_to_protein` on the crystal |
| 7H1N | 9.78 Å | copy mismatch — perfect-pose BiSyRMSD 9.14 Å, PLI 0.241 |

**→ n = 66 queries**, `data/rerank/band/queries_band_qualified.txt`. This is
every qualified band entry with no selection of any kind, so there is no
favourable subset to pick and n is not a free parameter: 66 is what the band
has.

#### What the band set is, measured before the hypotheses were fixed

Three properties, all measured from SMILES and the library alone
(`data/rerank/band/nmcs_profile.json`, `data/rerank/band/ns2b_dist.json`):

1. ⭐ **It is intrinsically chemically held out.** Tanimoto > 0.4 twins in the
   177-ligand field: **median 0, mean 1.1, and 46 of the 66 queries have no twin
   at all** — against median 5 on the discovery 37 and median 11 on the fresh
   72. The scaffold-memory objection that collapsed `occ` to +0 under the strict
   holdout (§7h Finding 24) therefore barely applies here. Stated as a
   consequence *in advance*: the Tanimoto 0.4 holdout is close to a no-op on
   this set, so a pass under it is **not** independent confirmation and will not
   be reported as one.
2. ⚠️ **It is a low-`n_mcs` regime, which runs against the hypothesis.** Query
   size median 13 heavy atoms (range 8–26); best-template `n_mcs` median 10
   (range 3–21), `mcs_frac` median 0.750. Binned onto 7f Finding 11's measured
   per-bin success rates — 22 queries in 3–8 (measured 0 %), 23 in 9–11 (17 %),
   12 in 12–15 (22 %), 3 in 16–20 (25 %), 5 in 21+ (71 %) — the forecast
   incumbent base rate is **~17 %**, against 27 % on the discovery 37 and 56.5 %
   on the fresh 72. 65 of 66 queries find ≥ 1 usable template; 65 find 5.
3. **The field is less well matched to this part of the pocket**, and the size of
   that is measured, not assumed: see H11 in §7, run before any candidate
   existed.

Property 2 is the live risk to this whole design and §6 confronts it rather than
hoping: a low base rate can leave too little **headroom** for the primary to be
capable of significance at all. §5 therefore pre-registers a readability gate
that is read *first* and can void the test.

#### Acknowledged in advance as the cost of Option D

* **The band is not a random draw from the library** any more than the fresh 72
  were. It is the sub-population whose ligands sit 4.2–9.97 Å from NS2B,
  i.e. further from the NS2B face of the site-0 pocket, and it is smaller and
  more fragment-like. The paired comparison *inside* the set is unaffected, but
  the base rate here is not comparable to 27 % or 56.5 %, and no cross-set rate
  comparison will be made.
* **The submission format differs from the prior tests** (NS3-only, forced by
  the band). It is held identical across every arm — incumbent, `con`, `cen` and
  every secondary see exactly the same receptor content — so the paired
  comparison is clean, but the absolute rates are again not cross-set
  comparable.
* **PoseBusters sees only NS3**, so a candidate pose that drove into NS2B would
  not be caught by `minimum_distance_to_protein`. This is faithful to what an
  NS3-only submission would actually be scored on, and it is identical across
  arms. It is nevertheless quantified rather than left to be discovered later:
  M3 in §8 reports how many candidates sit closer than 2.55 Å to the template's
  NS2B. That measurement carries no decision.
* **The other 70 band entries stay in the field** when one of them is the query.
  Holding out the query removes only itself, exactly as in both prior tests.

## 3. The primary outcome variable is the GATE. Fixed, and why

The primary outcome is **all three gates cleared** (BiSyRMSD < 1.5 Å **and**
lDDT-PLI > 0.8 **and** PoseBusters pass), tested by a **one-sided exact McNemar
test on that binary outcome**, paired per query against the incumbent.

Raw BiSyRMSD is **not** the primary and will not be promoted to it under any
outcome. PREREG 1's primary was a sign test on raw BiSyRMSD and it is
mis-specified for a hard-gated metric: it charges a 6 Å pose becoming 8 Å as a
loss although both score zero, and it is dominated by ties when candidates
agree. That is why McNemar and the sign test disagreed in §7g Finding 19. The
sign test on BiSyRMSD is still computed and reported, as a secondary with no
decision attached (M2, §8).

Two declared changes to how the gate is counted, both fixed now:

* **PoseBusters variant: `pb22` is primary**, `pb18` reported. Same as PREREG2.
* ⭐ **A non-evaluable (NaN) candidate is counted as a FAILURE, not dropped.**
  `evaluate_rerank.py` under `--prereg 1|2` drops candidates whose OST score is
  NaN. That is wrong for a gate-based primary — the official pipeline scores NaN
  as a hard failure (BiSyRMSD → 20 Å, lDDT-PLI → 0), which `score_submission.py`
  already writes — and it has a second, worse effect: if the rank-0 candidate is
  dropped, `pick("incumbent")` silently falls back to the next-best rank, giving
  the baseline a pose it would never have shipped. Under `--prereg 3` NaN
  candidates are kept with `success = False`. Expected count is near zero (the
  NS3-only pred has no second protein chain to mis-map, and 0 of the 66
  qualified entries was NaN at the crystal pose), so this is a correctness fix,
  not a lever.

## 4. The score, the generator and every constant

**`con` — local contrast (THE DECLARED PRIMARY).** Unchanged from
`scripts/rerank_consistency.py` as it stood for PREREG 1 and PREREG2. No
parameter is re-derived, re-fitted or swept here.

| constant | value | fixed by |
|---|---|---|
| `COV_R` | 1.0 Å | §7g Finding 14 field geometry, before any benchmark |
| `SIGMA` | 0.5 Å | same |
| `CON_OUT` | 3.0 Å | same |
| field | 177 site-0 ligands, `template_ligands.sdf` | §7d |
| reference frame | entry `6KK4` | PREREG 1 |
| frame-fit gate | 1.0 Å, pose above it is not scored at all | §7g |
| `CANON_POCKET` | B51,B130,B131,B132,B135,B150,B151,B161 | PREREG 1 (all NS3) |
| holdouts | own entry always; Tanimoto > 0.4 variant | PREREG 1 H1/H2 |

**Generator.** `make_candidate_poses.py`, `--n-conf 24`, `SEARCH_WIDTH 30`, one
candidate per distinct template molecule, candidates ordered by the incumbent
blind key `(n_mcs, −size_disparity)` so candidate 0 **is** what
`transplant.py` ships and the incumbent baseline is free and exactly paired. The
query contributes its SMILES only; its own molecule is excluded from the
template pool on canonical SMILES with and without stereo.

### ⚠️ `--k 8`, not 5. Declared now, with the reason and the cost

PREREG2 held `k = 5` so that it changed exactly one thing. This document changes
two — the query population **and** `k` — and that is a real loss of
attributability, so here is why it is accepted.

The binding constraint on this test is not the sample size, it is the
**headroom**: b (queries `con` clears and the incumbent does not) can never
exceed the gate-oracle minus the incumbent, and the smallest outcome that
reaches p < 0.05 is b = 5 with c = 0 (§6). The band set's forecast incumbent
base rate is ~17 % (§2, property 2), so there is a genuine possibility that
headroom ≤ 4 and the primary is **incapable of significance under any result**.
`k` is the only lever on headroom available without new data, and raising it:

* can only **raise** the gate-oracle, never lower it;
* leaves the incumbent **bit-identical** — it is `rank_incumbent == 0`, which is
  chosen from the same ordered list and does not depend on `k`;
* makes the selector's job **harder**, not easier: with 8 poses `con` must rank
  correctly among more candidates, so both b *and* c can rise and the direction
  of the effect on the primary p-value is not determined in advance. That is
  what makes this a legitimate pre-registered change and not a thumb on the
  scale;
* was named as follow-up #2 in §7g for precisely this reason, and is closer to
  the production case — a cofold run emits ~5–25 poses;
* is cheap here, because the band's ligands are 8–26 heavy atoms and contain
  none of the 46–47-atom macrocyclic peptides that dominated PREREG2's 16-hour
  generation.

**Because `picks` is built by walking the incumbent-ordered list and taking the
first `k` distinct templates, the k = 5 candidate set is exactly nested inside
the k = 8 set.** So the k = 5 figure is obtained for free. It is declared **now**
as a secondary with no verdict (M4, §8), and **only the k = 8 verdict decides
the outcome**. Fixing that order in advance is what stops it becoming a choice
made after seeing both.

Stated as the cost: a failure on this set cannot be attributed to the query
population or to `k` separately. The primary is a within-set paired comparison,
so attribution across sets is not what it measures in any case.

## 5. H10 — readability gate. Read FIRST, and it can void the primary

Let `K_inc` be the queries the incumbent clears and `K_orc` the **gate-oracle**
(a query counts if *any* of its candidates clears all three gates — the
gate-oracle, not an RMSD-oracle, for the reason recorded in PREREG 1
Amendment 1).

    headroom = K_orc - K_inc

Because the primary's b is bounded above by `headroom`, and because the smallest
b that reaches p < 0.05 is **b = 5 with c = 0** (§6):

> **If headroom ≤ 4, the primary cannot reach p < 0.05 under any possible
> outcome. H9 is then NOT read. The test is recorded as VOID for want of
> headroom and the arm closes, with that as the stated reason.**

This replaces PREREG 1's "headroom ≥ +3" line, which was written before the
power table made the bound explicit; +3 is not sufficient for a readable test.
H10 is read before H9 and can only close the arm, never credit a score, so
reading it first creates no multiplicity.

## 6. Power, computed BEFORE the sample size was fixed

Exact one-sided McNemar tail, P(X ≥ b | b+c, p = 0.5):

| b | c=0 | c=1 | c=2 | c=3 | c=4 |
|---|---|---|---|---|---|
| 4 | 0.0625 | 0.1875 | 0.3438 | 0.5000 | 0.6367 |
| 5 | **0.0312** | 0.1094 | 0.2266 | 0.3633 | 0.5000 |
| 7 | 0.0078 | **0.0352** | 0.0898 | 0.1719 | 0.2744 |
| 9 | 0.0020 | 0.0107 | **0.0327** | 0.0730 | 0.1334 |
| 10 | 0.0010 | 0.0059 | 0.0193 | **0.0461** | 0.0898 |
| 12 | 0.0002 | 0.0017 | 0.0065 | 0.0176 | **0.0384** |

**What is detectable at n = 66.** p < 0.05 requires

| losses c | minimum b | net gain | discordant pairs |
|---|---|---|---|
| 0 | 5 | **+5** | 5 |
| 1 | 7 | +6 | 8 |
| 2 | 9 | +7 | 11 |
| 3 | 10 | +7 | 13 |

⚠️ **Doubling n does not halve the detectable effect**
([[sample-size-does-not-buy-resolution]]). The significance line sits near
1.64·√(b+c): 3.67 at 5 discordant pairs, 4.64 at 8, 5.19 at 10. Both prior
documents state this and it is not rediscovered here. The detectable **net
gain** at n = 66 is +5 and no smaller, exactly as at n = 37 and n = 69. What n
buys is the probability of *getting* 5 wins with no loss, not a finer resolution.

**Prospective power, exact.** Model each query as independently a `con` win with
probability π_b, a `con` loss with probability π_c, or concordant. The two prior
sets give b = 10, c = 0 over 106 queries → π_b ≈ 0.094, and π_c ≈ 0.005–0.010
(zero observed is not a credible rate). P(p < 0.05), summed exactly over the
multinomial:

| π_b | π_c=0.005 | π_c=0.010 | π_c=0.020 | π_c=0.030 |
|---|---|---|---|---|
| 0.050 | 0.18 | 0.14 | 0.08 | 0.05 |
| 0.070 | 0.40 | 0.32 | 0.21 | 0.13 |
| **0.094** (observed) | **0.65** | **0.56** | 0.40 | 0.29 |
| 0.120 | 0.83 | 0.75 | 0.61 | 0.48 |
| 0.150 | 0.94 | 0.89 | 0.79 | 0.68 |

**→ Power against the effect `con` has actually shown is 0.56–0.65 at n = 66.**
`k = 8` can only raise the discordant rate, so this is a floor, not a point
estimate.

⭐⭐ **This also exposes something neither prior document stated: both previous
tests were badly underpowered against the very effect `con` produced.** The same
calculation gives **0.20 at n = 37** and **0.59 at n = 69**. PREREG 1's `con`
result was a ~20 %-probability draw landing exactly on the significance
boundary, and PREREG2's H8 clearance was a coin flip. This is the first test in
the arm with better-than-even power, and it is still only ~0.6.

### The asymmetry this creates, declared now so a failure is not reinterpreted

At power ~0.6, **a failure is weak evidence** — roughly a 40 % chance of missing
a real effect of the observed size. So:

* A **PASS** is strong: `con` would have cleared a declared primary on a third
  disjoint, chemically-held-out query set, with the trivial ablation
  disqualified.
* A **FAIL** means "unproven at the resolution available", **not** "refuted".

Either way **the arm closes on a failure**, and the reason is stated in advance
and is not about the score: the 109 non-band site-0 entries are consumed, the
band's 66 are consumed by this test, Options A–C above cannot support a gate
primary, and there is no GPU for a cofold pose set. There is no fourth
uncontaminated test to run, so a failure ends the arm by exhaustion of data, and
that is how it will be recorded.

## 7. Hypotheses and decision rules

**H11 — sanity, run BEFORE any candidate exists.** Leave-one-out over the
qualified band entries as queries with the field unchanged, `con` must rank the
true crystal pose above a 2.0 Å translated decoy for **≥ 90 %** of them — the
same line H1 and H5 used. Failing drops `con` and closes the arm. This uses no
benchmark pose and it proves very little on its own: a translated ligand drives
into protein. **Outcome is recorded in §9 and it was read before §§3–8 were
finalised**, which is legitimate because it cannot credit a selection.

**H9 — PRIMARY. Four conditions, ALL required.** On the 66 qualified band
queries with k = 8 candidates and the entry-only holdout (the production
condition), top-1 selection by `con` must satisfy:

1. `K_con > K_inc` — strictly more queries cleared than the incumbent;
2. one-sided **exact McNemar on the gate outcome** vs the incumbent,
   **p < 0.05**;
3. under the **Tanimoto 0.4 holdout**: `K_con(T04) > K_inc` and `b > c`.
   Direction preserved only — **no second significance line**, because splitting
   α across two near-perfectly-correlated tests at power 0.6 would make the
   design unpassable, and because §2 property 1 established in advance that T04
   is close to a no-op on this set (median 0 twins). A *sign flip* under T04
   closes the arm; a loss of significance under it does not, and §7g's objection
   to `con`'s discovery-set significance (b=5 c=1, p=0.109 under T04) is a
   power artefact at 6 discordant pairs rather than a reversal;
4. the **`cen` disqualifier D1 does not fire**.

**D1 — the `cen` centroid ablation, pre-registered as a DISQUALIFIER.** `cen` is
run on the identical candidate set, holdout and gate. **D1 fires if either:**

* (a) `cen`'s own one-sided exact McNemar vs the incumbent reaches p < 0.05; or
* (b) `K_cen > K_con − 3`, i.e. `con` fails to clear at least 3 more queries
  than `cen`.

**If D1 fires the arm closes even if H9 (1)–(3) are all satisfied**, and the
recorded conclusion is that the field machinery adds nothing over "how far is
this ligand from where ligands usually sit".

The margin of 3 is not chosen from this data. It is the smallest gate-count
difference this project has ever treated as outside the noise — PREREG 1:
"a selector improvement smaller than ~3 queries is inside the noise at this n",
and the same +3 was H3's headroom line. For reference, `cen` has never beaten
the incumbent (10/37 = incumbent on discovery; 36/69 = incumbent −3 on the
fresh set, where `con` was 44, a gap of 8), so a margin of 3 is comfortably
clear of what `con` has shown and is not reverse-engineered to pass.

This is mandatory and it is a disqualifier, not a footnote, because of §7h
Finding 23: on the fresh 72 the trivial `cen` **passed the within-query
direction test more strongly than the score it was ablating** (43/62,
p = 0.0016) while selecting 3 queries *below* the incumbent.

### ⛔ No within-query direction statistic is a hypothesis in this document

There is deliberately **no H-numbered direction test**. PREREG2's H7 was written
as a test that could credit a score, and §7h withdrew the entire framing: on the
fresh 72 `cen` has the 3rd-best direction and the worst selection of anything
tested, so direction and selection are close to independent here. Direction is
computed for every score and for `cen` and is reported as **M1 (§8), a
measurement with no decision attached**. It cannot pass, fail, qualify or
disqualify anything, and no outcome of it will be offered as evidence about
`con`.

## 8. Secondary measurements — reported, none carrying any decision

* **M1 — within-query Spearman direction**, all scores and `cen`. Non-probative
  by construction; see above.
* **M2 — the paired sign test on raw BiSyRMSD.** Carried for continuity with
  PREREG 1. Explicitly not the primary (§3).
* **M3 — NS2B clash exposure.** For every candidate, the minimum
  ligand-heavy-atom to template-NS2B distance, and the count below 2.55 Å
  (PoseBusters' ~0.75× vdW sum for C–C). Quantifies how much the NS3-only
  PoseBusters gate could be inflated. Identical across arms; no decision.
* **M4 — the nested k = 5 subset** (candidates 0–4 of the same ordered list).
  Reported for comparability with PREREG 1/2. **No verdict**; only k = 8 decides
  (§4).
* **M5 — `occ`, `cfp`, `cfd`, `cfs`** carried through unchanged. `cfd` and `cfs`
  are closed by PREREG2 and nothing here reopens them; they are printed because
  suppressing them would make this document's score table selective.
* **M6 — frame-fit RMSD** median and max against the 1.0 Å gate, and the
  candidate build/embed failure counts.

## 9. H11 outcome, recorded 2026-11-24 before any candidate for this test existed

Leave-one-out with the query set restricted to the 66 qualified band entries,
field unchanged at 177, entry-only holdout, identical harness and identical 90 %
line to H1/H5 (`scripts/validate_field_h1.py --entries`,
`data/rerank/band/h11_band_entryonly.log`).

| score | true median | vs translate 2 Å | vs rot 90° | vs rot 180° | H11 |
|---|---|---|---|---|---|
| **`con`** | **0.903** | **100.0 %** | 100.0 % | 98.5 % | **PASS** |
| `occ` | 3.707 | 100.0 % | 100.0 % | 100.0 % | pass |
| `cfp` | −0.447 | 100.0 % | 98.5 % | 98.5 % | pass |
| `cfd` | −0.308 | 100.0 % | 97.0 % | 98.5 % | pass |
| `cov` | 1.000 | 62.1 % | 86.4 % | 77.3 % | fail (as on 177) |

**`con` PASSES H11**, so it is not dropped before H9.

The number worth having is the margin, and it confirms §2 property 3 in the
direction stated: `con`'s true-minus-translated margin is **+1.290 (10th
percentile +0.558)** on the band against **+1.413 (+0.696)** on all 177. The
field *is* slightly less informative about this part of the pocket — the band's
ligands sit further from the NS2B face and the field is dominated by the 109
contacting entries. That makes the band a modestly harder test, which runs
against the hypothesis and is therefore the safe direction.

⚠️ This is a sanity gate and it proves very little, exactly as PREREG 1 and
PREREG2 said of H1 and H5. `cfp` passed H1 and then selected at chance; `cfd`
roughly doubled its H5 margin and changed its top-1 picks almost not at all.
Nothing here anticipates H9.

## 10. Stated in advance — the consequences, in full

* **If H10's headroom ≤ 4**, H9 is not read, the test is VOID for want of
  headroom, and the arm closes.
* **If H9 fails on any of its four conditions**, `con` is a **null result**, the
  reranker arm closes for the third and last time, and this is recorded as
  "unproven at the resolution available" with the ~0.6 power stated beside it,
  not as a refutation. The arm closes by **exhaustion of uncontaminated data**
  (§6), which is a fact about the project and not about the score.
* **If D1 fires**, the arm closes and the recorded conclusion is that the field
  machinery is unnecessary.
* **If H9 passes in full**, `con` has cleared a declared primary on a third
  disjoint query set, chemically held out by construction, with the trivial
  ablation disqualified. A consistency judge then goes into the pipeline at the
  point a pose set exists to judge — which needs the GPU, so it is a plan and
  not a submission change.
* ⛔ **No post-hoc rescue.** No other score, radius, `k`, PoseBusters variant,
  holdout, subgroup, or re-threshold will be promoted if H9 fails. No
  sub-grouping on `n_mcs`, ligand size, NS2B distance or decidability. The
  "decidable queries only" figure that §7g Finding 20 flagged as **not a usable
  number** (it is defined using the answers) will not be quoted as a result
  here either. Anything found after a failure is labelled exploratory and is not
  the verdict.
* **The verdict is written into `PLAN.md` §7i either way**, a failure included.

## 11. Execution plan — the exact commands, fixed here

Run from the project root with `.venv/Scripts/python.exe -I`. Generation is
backgrounded with no inner `&`; progress is verified by an output file's mtime,
not by a reported exit code ([[background-launch-false-success]]).

```
# 1. candidates (k = 8), refs = unmodified two-chain crystals
make_candidate_poses.py --library data/library/library.json \
  --sdf data/library/ligands/template_ligands.sdf \
  --aligned-dir data/library/aligned \
  --ref-complex-dir data/exposure/complexes \
  --queries data/rerank/band/queries_band_qualified.txt \
  --out-dir data/rerank/band/run --k 8 --n-conf 24

# 2. NS3-only predictions (the band's only defence; refs untouched)
strip_to_ns3.py --in-dir  data/rerank/band/run/preds \
                --out-dir data/rerank/band/run/preds_ns3

# 3. truth: all three gates, pred = NS3-only, ref = two-chain
score_submission.py --pred-dir data/rerank/band/run/preds_ns3 \
  --ref-dir data/rerank/band/run/refs \
  --smiles  data/rerank/band/run/queries_smiles.csv \
  --out     data/rerank/band/run/scored

# 4. con / cen / secondaries, on the UNSTRIPPED preds so the frame fit and the
#    contact profile see exactly what PREREG 1 and PREREG2 gave them
rerank_consistency.py --npz data/library/ligand_coords_aligned.npz \
  --library-csv data/library/library.csv \
  --sdf data/library/ligands/template_ligands.sdf \
  --aligned-dir data/library/aligned \
  --pred-dir data/rerank/band/run/preds \
  --candidates data/rerank/band/run/candidates.csv \
  --query-smiles data/rerank/band/run/queries_smiles.csv \
  --out data/rerank/band/run/consistency.csv
#    ... and again with --holdout-tanimoto 0.4 --out consistency_t04.csv

# 5. the verdict (k = 8, the primary)
evaluate_rerank.py --consistency data/rerank/band/run/consistency.csv \
  --consistency-t04 data/rerank/band/run/consistency_t04.csv \
  --truth data/rerank/band/run/scored/per_compound.csv \
  --pb pb22 --prereg 3 --primary con \
  --out data/rerank/band/run/selectors.csv

# 6. M4, the nested k = 5 subset -- NO verdict, reported for comparability
#    (add --max-k 5, --out selectors_k5.csv)

# 7. M3, NS2B clash exposure, on the UNSTRIPPED preds
ns2b_clash_exposure.py --pred-dir data/rerank/band/run/preds \
  --out data/rerank/band/run/ns2b_exposure.csv
```

`--prereg 3` must implement exactly §§3, 5 and 7: NaN kept as a failure, H10
read first as a void gate, H9's four conditions, D1 as a disqualifier, and
direction printed with no verdict.

Tooling written to this spec **before step 1 ran**, changing no constant,
hypothesis or decision rule in §§1–10: `strip_to_ns3.py` (step 2),
`--prereg 3` / `--consistency-t04` / `--max-k` in `evaluate_rerank.py` (steps
5–6), and `ns2b_clash_exposure.py` for the M3 measurement §8 already declared
(step 7). `validate_field_h1.py --entries` was added for H11 and is already on
disk, with its outcome in §9. The `--prereg 3` code path was smoke-tested on
PREREG2's already-read fresh-72 files to check it runs; those numbers are a code
check on data whose verdict is published in §7h and are discarded.

---

## 12. OUTCOME, recorded 2026-11-24 — the primary FAILS; the arm closes

Executed exactly as §11 fixes it, in that order, with no constant, hypothesis or
decision rule changed after §§1–11 went to disk. Artefacts:
`data/rerank/band/run/` (`gen.log`, `score.log`, `eval.log`, `eval_k5.log`,
`selectors.csv`, `selectors_k5.csv`, `consistency.csv`, `consistency_t04.csv`,
`ns2b_exposure.csv`, `scored/per_compound.csv`).

### 12.1 What was generated, and the one loss

464 of a possible 520 candidates over **65** of the 66 queries, at 52–68 s/query
(64 min total — the small-ligand regime §2 predicted, against PREREG2's 16 h).
**`6L50` built no candidate at all**, so neither arm has a pose for it: it is a
concordant failure in both arms, cannot enter *b* or *c*, and the paired *n* is
**65**, not 66. It is recorded here rather than dropped silently (M6).

### 12.2 The instrument held on real poses

**464/464 evaluable — not one NaN.** §2's qualification was measured at a
perfect pose; it now holds for poses that are wrong by a median 5 Å. Candidate
gate rate 12.7 % (pb22), against §2's forecast incumbent base rate of ~17 %.
Frame fit to 6KK4: median **0.416 Å**, max **0.502 Å** against the 1.0 Å gate
(M6).

### 12.3 H10 — the readability gate, read first: **PASS**

| | queries cleared /65 |
|---|---|
| incumbent `(n_mcs, −size_disparity)` | **12** (18.5 %) |
| gate-oracle (any clearing candidate) | **22** (33.8 %) |
| **headroom** | **+10** |

Headroom +10 ≥ +5, so the primary is readable and H9 is read. 21 of 63 queries
with ≥2 candidates are decidable (the candidates disagree on the gates).

### 12.4 H9 — the primary, `con`, at k = 8: **FAIL**

| condition | result |
|---|---|
| 1. cleared > incumbent | **PASS** — 15 vs 12 (+3) |
| 2. one-sided exact McNemar on the gate, p < 0.05 | ⛔ **FAIL** — b = 5, c = 2, **p = 0.2266** |
| 3. Tanimoto 0.4 holdout, K > K_inc and b > c | PASS — 14 vs 12, b = 5, c = 3 (p = 0.3633, reported, not a line) |
| 4. D1, the `cen` disqualifier, does not fire | PASS |

**`con` FAILS the declared primary.** §10 applies as written: this is a **null
result**, the reranker arm **closes**, and it is recorded as *unproven at the
resolution available* — power ~0.6, so roughly a 40 % chance of missing a real
effect of the size `con` had shown — **not as a refutation**.

The failure is clean rather than marginal in a way worth stating precisely: §6
fixed **+5 as the smallest detectable net gain at this n, and no smaller**.
`con` delivered **+3**. The observed effect sits *below the detectable floor
this document declared before the data existed*. Two of the three discordant
losses would have had to be wins for p to reach 0.031.

### 12.5 D1 — the `cen` ablation: does **not** fire

`cen` clears **9/65 (−3 vs the incumbent)**, b = 3, c = 6, p = 0.9102. Neither
sub-rule trips: (a) `cen` reaches no significance; (b) K_cen = 9 is not
> K_con − 3 = 12. So the field machinery is **not** shown to be unnecessary —
`cen` is actively worse than shipping candidate 0, and on this set the trivial
ablation finally behaves like an ablation. That is the one thing this test
settles in the score's favour, and it is not enough to carry the primary.

It also closes the PREREG2 ambiguity §7h Finding 23 left open: there, `cen`
passed within-query direction at 43/62 (p = 0.0016) while selecting 3 queries
below the incumbent. Here `cen` again passes direction (50/63, p < 0.0001) and
again *selects* worse (−3). Direction and selection are independent on both
sets, measured twice, which retires the direction statistic as evidence for
anything.

### 12.6 Secondaries — reported, none carrying a decision

* **M1 (direction)** — `con` 44/63 correct sign (p = 0.00111), mean ρ −0.277.
  Non-probative by construction (§7); `cen`'s 50/63 is the standing
  demonstration.
* **M2 (sign test on raw BiSyRMSD)** — `con` 29 W / 19 L, p = 0.0967. Not the
  primary (§3), and it does not clear even as a continuity figure.
* **M3 (NS2B clash exposure)** — min ligand-to-template-NS2B distance over all
  464 candidates: min 0.76, 5th pct 2.67, median 7.63, max 14.35 Å.
  **21/464 = 4.5 %** sit below PoseBusters' 2.55 Å, i.e. that fraction of
  candidates is spared a `minimum_distance_to_protein` failure the two-chain
  receptor would have caught. Identical pool across arms; no decision.
* **M4 (nested k = 5, NO verdict)** — `con` is **unchanged**: 15/65, +3,
  b = 5, c = 2, p = 0.2266. So the §4 `k = 8` decision cost nothing and bought
  nothing for the primary, and the "two things changed at once" risk §4 recorded
  did not materialise for `con`.
  ⛔ On this no-verdict subset `cfp` (+6, p = 0.0352) and `cfs` (+5, p = 0.0312)
  cross 0.05. **Neither is promoted, and neither is a finding.** They are M5
  secondaries on a subset declared in advance to carry no verdict; 6 scores × 2
  values of `k` is 12 looks, under which a nominal 0.03 is expected noise; and
  `cfd`/`cfs` were already closed by PREREG2 (§7h), which nothing here reopens.
  They are printed because suppressing them would make this table selective
  (§8, M5). This is exactly the post-hoc rescue §10 forbids.
* **M5** — at k = 8: `occ` +2 (p = 0.3770), `cfp` +1 (p = 0.5000), `cfd` +3
  (p = 0.1875), `cfs` +3 (p = 0.1250). No score clears the primary's bar.
* **M6** — frame fit as in §12.2; 464/520 candidate builds, 1 query lost
  entirely (§12.1).

### 12.7 What closes, and what this test is worth

The reranker arm **closes for the third and last time**. It closes by
**exhaustion of uncontaminated data**, not by refutation: with 37 + 72 + 66
queries consumed, the 177-entry site-0 library — band included — holds no
further untouched set, and §2 rejected every other candidate test set on the
record.

The honest summary of all three tests together: `con` has produced +5, +5 and
+3 against the incumbent on three disjoint sets, each test underpowered
(0.20 / 0.59 / ~0.6), with one nominal clearance landing on the minimum
significant outcome and two failures. That pattern is what a small real effect
and a null are both expected to produce, and this project cannot now tell them
apart. The pre-registered consequence is to stop, and it is being honoured.

⛔ Nothing below the line was read before the verdict above was fixed, and
nothing found afterwards is the verdict.
