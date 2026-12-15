# Pre-registration — does chirality correctness predict BiSyRMSD?

Written **2026-11-29**, after computing the pool structure and the achievable
power, and **before joining chirality to any RMSD value**. Written in direct
response to the failure recorded in PLAN.md §7y: a 1-in-11 phantom was chased
for 4 GPU-hours because the power was computed after the effect was seen.

## Why this question and not "fix the 29"

The 29 chirality failures in the shipped 400 are failures of PoseBusters'
`tetrahedral_chirality`, which lives only in the 22-check bracket. **The
challenge backend does not run it:** the AF3 baseline scores 361/400 on pb22
(36 chirality failures) and the leaderboard gives that same upload 400/400 for
PoseBusters ([[openbind-bisyrmsd-is-the-only-gate]]). So repairing chirality
to satisfy pb22 buys **zero** leaderboard points, and pool selection for
chirality is already exhausted at 55/84 anyway.

Chirality is still interesting for one reason: it is the only pose property
measurable on a **blinded** compound, because the SMILES is given. If
chirality correctness predicts BiSyRMSD — the only gate that binds — it is a
free selection signal for the gate that counts. If it does not, the whole
chirality line is closed and should be recorded as closed.

## The pool, measured before any RMSD was looked at

Boltz-2 on the held-out bench150, 36 compounds with a testable centre,
175 decidable samples over 35 compounds:

| | compounds |
|---|---|
| always wrong (0/5) | 12 |
| **mixed (1–4/5)** | **14** |
| always right (5/5) | 9 |

Per-sample correct **83/175 = 47.4 %** — an independent replication of the
"Boltz-2 is at chance on stereochemistry" result
([[openbind-cofold-chance-stereochemistry]], 50.0 % on the blinded 400), and
the first one measured against real crystal references rather than ETKDG
embeddings.

## Primary design, chosen on power, not on preference

⛔ The obvious test — McNemar on BiSyRMSD success between a chirality-preferring
rule and plain confidence — **cannot work here.** Only discordant compounds
contribute, and with 14 mixed compounds the discordant count will be ~4–6. At
m = 5 the best achievable two-sided p is 0.0625: a *perfect* result could not
reach significance. Running it as primary would repeat §7y exactly.

**PRIMARY: sign test on 14 within-compound RMSD differences.** For each mixed
compound, compare the mean BiSyRMSD of its chirality-correct samples against
the mean of its chirality-wrong samples. Every compound contributes a signed
difference, so the test resolves a consistent effect down to a 12:2 split
(p = 0.0129); 11:3 gives p = 0.0574 and is the edge.

Within-compound is also the right *causal* contrast: it holds compound
difficulty fixed. A between-compound comparison of the 12 always-wrong against
the 9 always-right is confounded — hard compounds may get chirality wrong
*because* they are hard — and is reported descriptively only, never as
evidence.

## Point predictions

My expectation is a **small real effect, not resolvable at n = 14.** An
inverted centre is a genuine geometric error: swapping two substituents at
~1.5 Å moves each ~2.4 Å, but symmetry-corrected RMSD over a whole ligand
dilutes one centre's contribution, and 32 of 36 compounds here have exactly
one centre.

| quantity | prediction | band |
|---|---|---|
| sign-test split (correct better : worse) | **9:5** | 7:7 to 12:2 |
| median within-compound ΔRMSD (wrong − correct) | **+0.25 Å** | −0.1 to +0.8 Å |
| sign-test p | **0.42** | 0.01 to 1.0 |
| discordant pairs for the binary design | **5** | 3 to 7 |

So I expect to **fail to resolve it**, and I am saying so first. The value of
running it is that the answer is cheap (no GPU — the poses and scores exist)
and it closes or opens the line on evidence rather than on my intuition.

## Decision bands, declared in advance

| outcome | decision |
|---|---|
| p < 0.05 **and** median ΔRMSD >= +0.3 Å | chirality is a real selection signal — build a chirality-preferring selection rule and test it against the oracle ceiling |
| p < 0.05 **and** median ΔRMSD < +0.3 Å | real but too small to act on; record and close |
| p >= 0.05 | **not resolvable at this n. Close the chirality line.** Do not extend: see below |
| correct samples are *worse* | record the reversal and close |

⛔ **If p >= 0.05 I will not extend the sample to chase it.** There is no
larger pool available without new GPU time, the effect I predict (+0.25 Å)
would need roughly n = 40–60 mixed compounds to resolve, and the blinded 400
offers no RMSD at all. Deciding to extend *after* seeing a near-miss is the
§7y error. The honest outcome of an underpowered null is "closed, unresolved",
not "promising".

⛔ No other cut is admissible: not restricting to single-centre compounds, not
restricting to compounds whose pose is already in-site, not the
between-compound 12-vs-9 contrast, and not the per-sample pooled association
(175 samples look like power but are clustered in 35 compounds and confound
compound difficulty with chirality).

## What would make me distrust the instrument

* any compound where the chirality labeller returns a different verdict for
  two samples with near-identical coordinates
* the per-sample correct rate landing far from the 47.4 % already measured
  (it is fixed now and must not move)
* more than ~2 of the 14 mixed compounds having no scoreable sample on one
  side of the split, which would quietly shrink n below the power calculation
