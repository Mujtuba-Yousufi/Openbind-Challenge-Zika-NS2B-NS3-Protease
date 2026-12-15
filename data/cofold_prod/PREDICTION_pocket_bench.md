# Pre-registration — does pocket conditioning help where a reference exists?

Written **2026-11-29**, after measuring the structure of the held-out set and
the power that structure allows, and **before building a single
pocket-conditioned bench input**.

## What this does and does not test

§8b repaired 10 blinded poses with pocket conditioning on a **proof**: they sat
18.8–23.0 Å from the catalytic Ser, the references top out at 9.69 Å, and the
measured superposition slack is 0.64 Å, so d_cat > 11.83 Å cannot reach
BiSyRMSD < 1.5 Å. That argument needs no test and this run cannot overturn it.

What §8b left open is an **extrapolation**: the +2.43 expected successes was
obtained by mapping the repaired poses through band rates measured on
*unconstrained* samples. Conditioning fixes where the centroid sits; it does not
follow that a conditioned pose at 5.3 Å is as likely to be right as an
unconstrained pose at 5.3 Å. That is testable, and it is the first primary below.

⛔ **The repair mechanism is nearly absent from the held-out set, so a null here
would not weaken §8b.** Of arm A's 149 selected poses, exactly **1** is off-site
and only **20 (13.4 %)** sit at d_cat ≥ 7 Å, against **93/400 (23.2 %)** in the
blinded submission — a 1.7× population gap, and on the off-site tail a 1-versus-10
gap. This is the same shape of limitation as §8a's pb22 contrast (6.5× gap) and
§8a's site filter (1 move of 149), and it is declared here rather than discovered
in the readout.

## The structure, measured before any outcome

Arm A (unconstrained Boltz-2, bench150, template-free), selected pose =
confidence argmax = sample 0 in all 149:

| d_cat band | queries | held-out success rate in that band |
|---|---|---|
| 0–5 Å | 37 | 54.9 % |
| 5–6 Å | 60 | 23.5 % |
| 6–7 Å | 32 | 10.3 % |
| 7–8 Å | 17 | 0 % |
| 8–9 Å | 2 | 8.3 % |
| > 12 Å | 1 | 0 % |

Arm A baseline: **32/149 = 21.5 %** selected, 30.2 % oracle best-of-5, selected
BiSyRMSD median **4.03 Å**, best-of-5 median 3.49 Å. 9 of 149 queries have
*every* sample at ≥ 7 Å.

The sign of the effect is genuinely unknown, and the two mechanisms are
quantified rather than hand-waved. Pulling the 52 queries at ≥ 6 Å into the
5–6 band would be worth about **+8.7 poses**; pushing the 37 already under 5 Å
out to 5–6 would cost about **−11.8**. Conditioning does both and I cannot say
which dominates. That is the reason to run it.

## Power, computed before the run

The honest proxy for how much two co-fold runs disagree on the same queries is
**arm A against arm D** (Boltz-1, §7y): discordance **45** of 149.

| if discordance is | McNemar needs | which is |
|---|---|---|
| 20 | 15:5 | +6.7 pp |
| 30 | 21:9 | +8.1 pp |
| **45 (the proxy)** | **30:15** | **+10.1 pp** |

⛔ **So the binary success comparison is underpowered below about +10 pp**, and
+10 pp would be an extraordinary result. It is therefore **secondary**, with
this bound stated now so a null is not later read as "no effect".

A **sign test on the paired continuous RMSD** is far better powered at the same
n: 60 % of queries improving gives p = 0.0215, 62 % gives p = 0.0052. That is
the §7z lesson — choose the continuous paired statistic when the binary one
cannot resolve.

## PRIMARY 1 — does conditioning preserve the band rate? (validates §8b)

Among pocket-conditioned selected poses landing in the **5–6 Å** d_cat band,
the BiSyRMSD success rate, against what unconstrained poses achieve in that
band. Two-proportion comparison, and I expect ~90 bench queries to land there,
so the rate is measurable to roughly ±9 pp.

**Amendment, made before any arm P output existed.** I first wrote the
comparator as 23.5 % (48/204). That figure is the *pb18-passing subset* of
samples in the band, which is not the right match for a selected pose that may
or may not pass pb18. Both correctly matched forms were computed on arm A alone
and they agree, so nothing turns on the choice:

| band | arm A **selected** poses | arm A **all** samples |
|---|---|---|
| 0–5 Å | 18/37 = **48.6 %** | 83/179 = 46.4 % |
| **5–6 Å** | **12/60 = 20.0 %** | 58/278 = 20.9 % |
| 6–7 Å | 2/32 = 6.2 % | 12/142 = 8.5 % |
| ≥ 7 Å | **0/20 = 0.0 %** | 1/146 = 0.7 % |

The comparator is therefore **20.0 % (12/60)**, with 20.9 % (58/278) reported
beside it. The band table in "the structure" above quotes the pb18-passing
rates and is left as written; these are the matched ones.

**This is the number that tells me whether §8b's +2.43 was real.** If
conditioned poses in a band succeed at the unconstrained rate, the
extrapolation holds; if they succeed at half the rate, §8b's gain estimate
must be halved (its *floor* argument survives either way).

## PRIMARY 2 — should the blinded 400 be conditioned?

**Sign test on the per-query selected-pose BiSyRMSD difference** (pocket − arm A)
over the queries both arms predict, ties dropped.

## SECONDARY, explicitly not decisive

* binary success McNemar (bound: ±10 pp, above)
* d_cat distribution shift: median, count at ≥ 7 Å, count off-site
* oracle best-of-5 in both arms
* pb18 rate of the conditioned poses

## Point predictions

| quantity | prediction | band |
|---|---|---|
| PRIMARY 1: success rate of conditioned poses in the 5–6 Å band (arm A: 20.0 %) | **22 %** | 10 to 35 % |
| PRIMARY 2: fraction of queries with lower RMSD under conditioning | **56 %** | 45 to 68 % |
| PRIMARY 2 p-value | **0.20** | 0.00 to 1.0 |
| selected-pose success rate, pocket arm | **23.5 %** | 15 to 30 % |
| discordance, pocket vs arm A | **40** | 25 to 55 |
| median d_cat, pocket arm (arm A: 5.72 Å) | **5.40 Å** | 4.8 to 6.2 Å |
| queries at d_cat ≥ 7 Å (arm A: 20) | **8** | 2 to 18 |
| queries off-site (arm A: 1) | **0** | 0 to 1 |
| pb18 rate of the selected conditioned poses | **75 %** | 55 to 95 % |

Most likely outcome: **the d_cat distribution tightens clearly, and neither
primary resolves** — because the held-out set is already in-site, so most of
what conditioning can fix is not broken here.

## Decision bands, declared in advance

| outcome | decision |
|---|---|
| PRIMARY 2 better, p < 0.05 | **condition the whole 400** (a ~6 h production re-run) and re-derive the submission |
| PRIMARY 2 worse, p < 0.05 | **do not condition the 400.** The 10 §8b repairs still stand on their proof; re-examine whether to keep them by `w` alone |
| PRIMARY 2 null | **do not condition the 400**, and record the power bound. A null does not license blind application |
| PRIMARY 1 within ~10 pp of 20.0 % | §8b's +2.43 extrapolation stands as written |
| PRIMARY 1 far below 20.0 % | **patch §8b**: the floor argument survives, the +2.43 does not |

⛔ **No post-hoc subsetting.** Not by heavy-atom bin, not restricted to the 20
queries at ≥ 7 Å (n = 20 cannot resolve anything and conditions on arm A's
outcome), not to the 9 all-far queries, not lDDT-PLI in place of BiSyRMSD.
⛔ **I will not extend the sample on a near-miss.** bench150 is every entry
clearing the cutoff filter; there is nothing to extend to. This is the §7y rule.
⛔ **A d_cat improvement is not a success improvement.** If the distribution
tightens and the primaries are null, the recorded finding is "conditioning moves
the ligand where I aimed it and that did not convert into accuracy" — not a
qualified win. That is the mistake §8b's own ⚠️ was guarding against.

## What would make me distrust the instrument

* arm A's baseline not reproducing at **32/149 = 21.5 %** and median 4.03 Å —
  it is fixed and must come back exactly
* any pocket YAML differing from its arm A counterpart by anything other than
  the `constraints` block (asserted per file, not spot-checked)
* a conditioned pose with d_cat below the 3.97 Å reference minimum — the
  ligand jammed onto the serine, which the constraint can cause
* the receptor triad outside Ser OG–His NE2 ∈ [2.5, 4.0] Å
* fewer than 150 prediction directories while boltz prints
  "Number of failed examples: 0" and exits 0 — **count the directories**
* `8A15_KPO` missing again: its `[H]`-leading SMILES is the one that broke
  silently in §7y, so its YAML is round-tripped and its presence asserted
