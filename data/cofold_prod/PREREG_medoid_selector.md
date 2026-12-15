# Pre-registration: does a within-pool consensus (medoid) selector capture the oracle headroom?

Written 2026-12-01 **after** computing the null distribution and the incumbent
on arm A, and **before** computing a single medoid. The null distribution does
not depend on the candidate rule, so fixing the bar from it first is legitimate;
the candidate's score is what has not been looked at.

## Why this rule, when eleven others already failed

Finding 106 measured eleven selection rules and all landed at chance; Finding
110 showed the engine's own `sample_ranking_score` is *worse* than chance
(z = &minus;3.77 on n = 400). Three pre-registrations of a template-agreement
judge ended at +3, p = 0.2266, and that arm is closed.

Every one of those rules scores a pose against something **outside** the pool:
a confidence head, or a library of public poses. The medoid uses only the
**pool's own geometry** — it asks which pose the other samples agree with. That
family is untested here, and it is the natural rule given the structure measured
today: `of3_400_spread.csv` shows the blinded 400's sample pools are mostly
degenerate, and where they are not, they split into a small number of discrete
clusters rather than a continuum.

## The instrument, and what it can and cannot resolve

| | |
|---|---|
| pool | **arm A**: Boltz-2 2.2.1 template-free, 5 samples, `bench150` |
| n | **149** compounds (pilot 40 + stage2 109) |
| held out | deposited &ge; 2023-06-01, i.e. relative to **Boltz-2**, which is the engine that produced these poses. ⛔ These numbers say nothing about of3-ob, whose window swallows this set ([[heldout-is-relative-to-a-model]]) |
| success | the challenge's own conjunction, as already scored in `bench_oracle_AD150.csv` |

| comparator | successes / 149 | rate |
|---|---|---|
| oracle best-of-5 (ceiling on every rule) | **45** | 30.2 % |
| random pick, exact expectation | **30.80** | 20.7 % |
| incumbent: confidence argmax | **32** | 21.5 % |
| SD of a random pick | **2.154 compounds** | &mdash; |

⚠️ **Power, stated before the test rather than after.** The whole oracle
headroom is 14.2 compounds. A 2-SD margin over random is 4.3 compounds, so this
instrument can only resolve a rule that captures **&ge; 37 % of the available
headroom**. A rule worth 1 or 2 compounds is real but invisible at n = 149, and
no additional queries exist to buy — 149 is the entire held-out set for this
engine on this target.

## Declared rule

For each compound, superpose each of the 5 samples onto sample 1 over protein CA
atoms (Kabsch), then pick the pose minimising the **sum of ligand heavy-atom
RMSD to the other four**. Ligand atom-name lists are asserted identical across
the 5 samples before any RMSD is taken; a compound failing that assertion is
reported, not silently dropped.

## Pre-registered decision

| outcome | consequence |
|---|---|
| medoid **&ge; 36** and **> 32** | adopt; apply to the 74 multi-cluster compounds of the blinded 400 |
| medoid 33&ndash;35 | **not adopted.** Inside noise, and recorded as a null |
| medoid **&le; 32** | **not adopted**, and the consensus family is closed alongside confidence |

⛔ No re-reading. If the result lands at 33&ndash;35 it is a null, not
"promising"; the bar is 36 and it was set before the number existed.

## Secondary, reported but not decisive

- The same three comparators computed on **arm D** (n = 149, the pocket-conditioned arm) as a replication.
- Whether the medoid's margin concentrates in the 23 compounds with a *mixed* success pattern, which are the only compounds where any rule can act.

---

## Result, 2026-12-01: primary FAILED, secondary disagrees, not adopted

PLAN.md §8k, Finding 120.

| | arm A (primary) | arm D (secondary) |
|---|---|---|
| oracle best-of-5 | 45 | 50 |
| **medoid** | **29 (19.5 %)** | **41 (27.5 %)** |
| confidence argmax | 32 (21.5 %) | 37 (24.8 %) |
| random, exact | 30.80 (SD 2.154) | 36.20 (SD 2.349) |
| **medoid − random** | **−1.80, z = −0.84** | **+4.80, z = +2.04** |
| on MIXED compounds only | medoid 7 / argmax 10 / random 8.8 / oracle 23 | medoid 18 / argmax 14 / random 13.2 / oracle 27 |

⛔ **Primary outcome: 29 ≤ 32, so the declared consequence is "not
adopted, and the consensus family is closed alongside confidence."**

⚠️ **Scope erratum, 2026-12-02.** "Closed" was over-stated. Two entrants
above us select by this very rule on **Protenix** pools, and a selector's value
is engine-specific exactly as the `d_cat` gate's was (Finding 109). The null
stands as measured and is narrowed to **closed on Boltz-2 pools**; the arm is
re-opened for Protenix under pre-registered prediction P1 in
`PREREG_second_engine.md`, which asks first whether Protenix's pools are less
degenerate than of3-ob's 18.5 % multi-cluster — because if they are not, the
medoid cannot be what earns their scores. It missed
the bar of 36 by 7 compounds and finished below both random and the incumbent.

⚠️ The secondary is positive at z = +2.04, and arm D is the
pocket-conditioned pool, which resembles of3-ob's on-site pools more than arm A
does. **That is post-hoc rescue and is not acted on.** Pooled over both arms the
rule is +3.00 compounds on a pooled SD of 3.19 — **z = +0.94**.

⛔ What would settle it does not exist: a pool both on-site and held out for
of3-ob is arm Cho, which has **0 mixed compounds and therefore 0.0 pp of
resolvable headroom**. The live board cannot resolve it either, since the rule
touches ~37 of the scored 200 against a binomial SE of ~7 compounds.

⭐ The finding that makes this moot is Finding 118: **81.5 % of the blinded
400's pools contain a single answer**, so the ceiling on *any* selector over
this pool is +9 to +10 pp — 60.0 % → ~70 % with a perfect oracle, against
a leader at 81.0 %. Selection is not where the gap lives.
