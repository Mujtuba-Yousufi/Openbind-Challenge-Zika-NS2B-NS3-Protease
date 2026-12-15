# Pre-registration — does the shipped selection rule help or hurt BiSyRMSD?

Written **2026-11-29**, after the PoseBusters pass over the held-out pool and
after measuring how many queries each rule moves, and **before reading a single
success rate**. The move counts are structure, not effect: they bound the
discordance and therefore the power, which is exactly what has to be known
first (PLAN.md §7y, §7z).

## The question

The shipped submission moved **118 of 400** poses off the confidence argmax,
**89 of them "pb22-preferring"**. §7z established the backend does not score
the pb22 bracket. Boltz emits samples sorted by confidence, so sample 0 is the
confidence argmax in all 149 held-out queries (verified) — every departure is a
departure from the best-confidence pose. Did those departures cost BiSyRMSD,
the only gate that binds?

## What the pool can and cannot answer

Queries on which each rule picks a different sample than the confidence
baseline, out of 149:

| rule | moves | verdict on power |
|---|---|---|
| pb18 + conf | 28 | **powered** |
| **pb18 + pb22 + conf  [SHIPPED]** | **33** | **powered — PRIMARY** |
| pb18 + site + conf | 28 | identical to pb18+conf on all 149; adds nothing |
| site + conf | **1** | ⛔ **inert. Not evaluable on this set** |
| ABLATION anti-pb22 | 33 | powered against baseline, not against pb18+conf |

⛔ **Two things this set cannot decide, declared now rather than discovered
later:**

1. **The marginal pb22 contrast — the one I actually care about — is not
   resolvable here.** SHIPPED and pb18+conf differ on only **6** queries, where
   even a perfect 6:0 split gives p = 0.031 and any realistic discordance of
   2–4 cannot reach 0.05. The cause is a population difference, not sampling:
   the pb22 preference *fires* on 5/149 = 3.4 % of bench queries against
   89/400 = 22.2 % in production, a 6.5× gap. Rank 0 passes pb18 but fails
   pb22 on just 15/149 here, and a pb22-passing alternative exists in only 5 of
   those. **So the aggregate result below constrains the whole rule, not the
   pb22 preference specifically.** I will report the 6-query contrast
   descriptively and will not decide anything on it.
2. **The site filter cannot be evaluated.** It moves 1 query, because the
   held-out poses are essentially all in-site — unlike the blinded 400, which
   carry 10 systematic off-site poses. Its value in production is real and
   simply not measurable here.

## PRIMARY

**SHIPPED (pb18+pb22+conf) against plain confidence, paired exact McNemar on
BiSyRMSD < 1.5 Å over 149 queries.** Max discordance 33; a consistent effect
resolves at a 10:2 split (p = 0.0386) or a 13:3 split (p = 0.0213).

Secondary, also powered: pb18+conf against plain confidence (28 moves).

## Point predictions

I genuinely do not know the sign, and I would rather say so than manufacture a
direction. The two mechanisms pull opposite ways: a pb18 failure is dominated
by `minimum_distance_to_protein` (185 of 189 sample-level failures), and a
clashing pose is *probably* a wrong pose, which argues the filter helps; but
the clashes are soft (median relative distance 0.693) and the replacement is
always a **lower-confidence** pose, and confidence does carry accuracy here
(argmax 21.5 % against a 30.2 % oracle), which argues it hurts.

| quantity | prediction | band |
|---|---|---|
| SHIPPED − conf effect | **−1 pp** | −8 to +5 pp |
| discordance, SHIPPED vs conf | **14** | 8 to 22 |
| SHIPPED vs conf p | **0.35** | 0.01 to 1.0 |
| pb18+conf − conf effect | **−1 pp** | −7 to +5 pp |
| random-swap band width (2.5–97.5 pct) | **±5 pp** | ±3 to ±9 pp |

Most likely outcome: **near-neutral and not resolvable**, i.e. the 118 trades
neither bought nor cost measurable accuracy.

## Decision bands, declared in advance

| outcome | decision |
|---|---|
| SHIPPED worse than conf, p < 0.05 | **re-derive the selection rule for accuracy and rebuild the pose choice** (no new GPU: all 2000 production samples and their PB rows exist) |
| SHIPPED better than conf, p < 0.05 | the rule earns its keep — keep the submission, record it |
| p >= 0.05 | **no action. Do not touch 118 poses on a null.** Record as "the trades are not measurably costing accuracy" |
| any rule beats conf at p < 0.05 **and** beats the random-swap 97.5th percentile | adopt that rule |

⛔ **A rule that does not beat the random-swap band is not a rule**, however
good its headline rate: that band is what "change this many poses arbitrarily"
achieves, and the pool's slack would otherwise be credited to the rule. This
is the [[direction-test-passed-by-trivial-ablation]] guard.

⛔ **The anti-pb22 ablation must hurt if pb22-preferring helps.** If both look
alike, the rule is not doing what it claims and neither direction is evidence.

⛔ No other cut is admissible: not a heavy-atom bin, not restricting to the
queries a rule moves (that conditions on the rule and inflates it), not the
6-query marginal contrast, not lDDT-PLI in place of BiSyRMSD.

## What would make me distrust the instrument

* any pb22-passing sample that fails pb18 (must be 0; measured 0 of 745)
* the baseline rate drifting from the 21.5 % already measured in §7y — it is
  fixed and must reproduce exactly
* pb18+site+conf differing from pb18+conf on any query, which would mean the
  site filter is firing where it was just measured not to
