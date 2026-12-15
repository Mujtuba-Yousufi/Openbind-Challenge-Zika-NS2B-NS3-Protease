# Pre-registration — Boltz-1 vs Boltz-2 on the remaining 110 (stage 2)

Written **2026-11-29, before the run finished** and before any stage-2 number
was seen. The pilot result is PLAN.md §7x / Findings 69–71: arm A (Boltz-2)
22.5 % argmax, arm D (Boltz-1) 40.0 %, +17.5 pp, exact McNemar p = 0.0923.

Both engines' cutoffs (2023-06-01 and 2021-09-30) precede all 150 deposits
(2023-06-14 to 2026-04-15), so every entry is held out from both. The 110
stage-2 YAMLs are byte-identical between the arms; the only difference is
`--model`.

## The primary readout is stage 2 ALONE, not the combined 150

⛔ This matters and it is easy to get wrong. I did not decide to run the extra
110 until *after* seeing +17.5 pp on the pilot. So the pilot estimate is
conditioned on having looked interesting, and the combined n = 150 figure
inherits that. **The stage-2-only comparison is the unbiased estimate** and is
therefore the primary outcome. The combined 150 is reported second, for power,
and is expected to sit slightly above the stage-2 value for this reason alone.

## Point predictions

Stage 2 is slightly larger-ligand than the pilot (23–28 HA: 30.0 % vs 20.0 %;
>=29 HA: 8.2 % vs 5.0 %; 17–22 HA: 22.7 % vs 32.5 %). Applying the pilot's
per-bin rates to the stage-2 composition:

| stage 2, n = 110 | predicted argmax | band |
|---|---|---|
| arm A (Boltz-2) | **18.9 %** | 14–25 % |
| arm D (Boltz-1) | **40.2 %** | 32–45 % |
| effect | **+21 pp** | +12 to +25 pp |

⚠️ Those per-bin rates come from bins of n = 17 / 13 / 8 / **2**, so the >=29
rate (50 %, one query of two) carries essentially no information. The band is
wide on purpose.

Secondary predictions:
* combined n = 150 effect **+15 to +22 pp**, exact McNemar **p < 0.01**
* arm D oracle best-of-5 on stage 2: **45–55 %** (pilot 50.0 %)
* arm D median best-of-5 BiSyRMSD stays **below 2.0 Å** (pilot 1.38 Å)
* discordance rate **25–40 %** (pilot 32.5 %); if it comes in far lower, the
  effect ceiling shrinks with it (Finding 57)

## Decision bands, declared in advance

Read against the **stage-2-only** effect and its exact McNemar p:

| stage-2 outcome | decision |
|---|---|
| effect >= +10 pp **and** p < 0.05 | **rebuild the 400-pose submission with Boltz-1** |
| effect +5 to +10 pp and p < 0.05 | rebuild **only if** the oracle gap is also >= +10 pp; otherwise record and stop |
| p >= 0.05 | **do not rebuild.** The pilot was underpowered and stays that way |
| arm D worse by any margin | the pilot was noise; record the reversal and keep Boltz-2 |

⛔ No other cut is admissible as a reason to rebuild. In particular: a win that
appears only after restricting to a size bin, only in the oracle, or only in
the combined 150 while stage 2 alone is null, is **not** a result — it is the
shape of [[openbind-prereg3-con-primary]] and of the `cen` ablation failure.

## What would make me distrust the instrument rather than the result

* arm D's unscoreable-sample rate rising above ~5 % of samples (pilot: 5/200,
  all one query, verified genuine by atom count and centroid offset)
* any query where the two arms' *reference* scores differ — the reference is
  identical for both, so this would mean a scoring-path bug
* arm A's stage-2 argmax landing outside 14–25 %, which would say the two
  subsets are not exchangeable and the pilot comparison was not either

## Cost if the answer is "rebuild"

400 queries x 5 samples with Boltz-1 at the measured ~70 s/query is about 8 h,
plus scoring, selection and PoseBusters. Submissions close **2026-12-16**, so
this fits with room, but it is the last engine change that does.
