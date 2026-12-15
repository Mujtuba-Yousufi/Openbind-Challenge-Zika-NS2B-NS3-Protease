# Pre-registration: gating and selecting the OpenBind-0 400

Written 2026-12-01 **before computing d_cat, PoseBusters or any selector on the
blinded 400**. The 4000 structures exist on disk (400 compounds x 10 diffusion
samples, seed 42, `COUNT_ASSERT` and `SEED_ASSERT` OK on all four chunks); not
one of them has been measured yet.

## The rule, in order, fixed now

1. **`d_cat <= 11.83 Å` first.** Ligand centroid to the catalytic Ser OG,
   located by the `GTSGSP` motif and verified by residue name, never by a
   hard-coded number. Proven in `dcat_bound_slack.py`: across 150 crystal
   references the true range is 3.97–9.69 Å with 0.64 Å of superposition slack,
   so a pose beyond 11.83 Å **cannot** reach `BiSyRMSD < 1.5 Å`. It is a proven
   zero, not a heuristic.
   ⛔ This gate runs **before** PoseBusters, because an off-site pose trivially
   passes `minimum_distance_to_protein` (Finding 84). Reversing the order is
   what produced all 10 off-site poses in the Boltz-2 submission.
2. **Full PoseBusters pb22**, the `redock`-equivalent 22-check including
   `tetrahedral_chirality`, using the 18-check `dock` verdict plus the 4
   identity checks against an ETKDG conformer embedded from the input SMILES
   (never the embedded conformer's RMSD). Established as the backend's real
   gate in §8g.
3. **Tie-break among survivors: argmax `sample_ranking_score`.**

## Why that tie-break, given Finding 106 says it is worthless

Two reasons, and neither is "it works":

- It is the **engine's own default**, and `baseline-OpenBind-0` scores 59.5 %
  on the live board shipped that way. Matching the configuration of the
  baseline we are trying to reproduce is the conservative choice.
- Finding 106 measured eleven rules on the pilot 40 and **all** of them land
  within about one SD of a random pick (expectation 18.8/40); this one scored
  17/40, which is 1.8 compounds below random and **not significant**. So there
  is no evidence to prefer any other rule. And the one rule I did
  pre-register, `chain_pair_iptm[(B, C)]`, **missed its declared +5 bar and was
  recorded as not adopted** — adopting it here anyway would make that
  pre-registration worthless.

⚠️ So the tie-break is explicitly **not** expected to add anything. All the
selection value in this pipeline is claimed for steps 1 and 2, which are
deterministic and reference-free.

## Fallback ladder, declared now

All 400 compounds must ship a pose, so when a gate empties the pool:

| survivors | rule |
|---|---|
| >= 1 pass d_cat **and** pb22 | argmax `sample_ranking_score` among them |
| >= 1 passes d_cat, none passes pb22 | argmax among d_cat passers; **record as a pb22 casualty** |
| none passes d_cat | argmax over all 10; **record as an off-site casualty** |

⛔ The two casualty counts get reported as counts, not quietly absorbed. They
are the honest upper bound on what this submission leaves on the table.

## Pre-registered predictions

| # | prediction | result |
|---|---|---|
| G1 | **>= 90 %** of the 4000 samples pass `d_cat <= 11.83 Å`, and **<= 15** of 400 compounds have no d_cat-passing sample | ✅ **HIT, beyond the band** 4000/4000 = 100.0 %, **0** casualties; median 5.01 Å vs a crystal range of 3.97–9.69 |
| G2 | **>= 93 %** of 400 compounds have at least one pb22-clean sample (i.e. <= 28 pb22 casualties), given `baseline-OpenBind-0`'s report PB22 of 94.25 % | ✅ **HIT** 17 casualties, 383/400 = **95.8 %** clean (per-sample pb18 91.7 %, pb22 82.3 %) |
| G3 | **10–60** of the 400 compounds have their only gate-passing sample among samples **6–10** | ⛔ **MISS, below the band: 6.** pb22 failure is compound-determined (189 clean in all 10, 17 in none), so **n = 5 next time** |

G3 is the measurable promised in Finding 108: it is the entire return on raising
n from 5 to 10, which cost ~2.3 extra GPU hours. If G3 lands near 0, the extra
samples bought nothing and n = 5 is the right setting next time. If it lands
above 60, the pool was far more gate-limited than the pilot suggested.

⚠️ **G1 and G2 are not accuracy.** This is blinded data with no references, so
BiSyRMSD and lDDT-PLI are unmeasurable here and **no number in this document
will be quoted as a score forecast.** The live board is the only instrument
that can measure a blinded 400, and a submission is one slot of ~32.

⛔ No pocket conditioning is applied in this run, unlike the Boltz-2
submission. If G1 fails, pocket conditioning (proven to repair 10/10 off-site
poses) is the first repair to reach for — not a selector change.

---

## Result, 2026-12-01: two hits, one miss, and an unplanned finding

G1 and G2 hit; **G3 missed low and is recorded as a miss.** PLAN.md §8i has
the detail. The unplanned result is the one that matters most:

⛔⛔ **The tie-break is not merely useless, it is harmful.** Selecting by
`sample_ranking_score` alone would ship a pb22-clean pose for **309/400
(77.2 %)** against a random pick's exact expectation of **329.2 (82.3 %)** —
20.2 compounds below chance, **z = −3.77**. The loss is entirely in the
physics checks (z = −3.82) and not in chirality (z = −1.10), and the
engine's own `has_clash` is 0.0 on all 4000 poses while PoseBusters finds 324
clashes, so the score has no clash term to oppose its preference for a tight
interface.

⭐ This vindicates the pre-registered **order** rather than the rule: gating
on pb22 first and ranking only among survivors is worth **+18.6 pp of validity**
(95.8 % against 77.2 %). Ranking after the gate cannot do harm; ranking before
it does. The declared tie-break stands as written, because among gate survivors
it is choosing between poses that are all already clean.
