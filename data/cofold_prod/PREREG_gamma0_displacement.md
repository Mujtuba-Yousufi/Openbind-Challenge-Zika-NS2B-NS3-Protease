# PREREG — does `gamma0 = 0` systematically displace poses? (2026-12-06, before any run)

## Why this is the only surviving form of the sampling arm

§8am / Finding 209 closed the `gamma0` arm on two grounds: the hit-rate test is
unreadable (8 of 300 discordant, detection needs a perfect sweep), and the
compounds that could gain need a median **1.99 Å** improvement while a different
stochastic draw moves poses **0.073 Å** — 27x short.

⚠️ That 27x bounds the **noise-driven** component only. Setting `gamma0 = 0`
removes the noise re-injection entirely and makes sampling a deterministic
ODE-like trajectory, whose endpoint may be **systematically displaced** rather
than merely less jittery. That displacement has never been measured. It is a
different mechanism from the one that motivated the arm ("collapse variance to
reach the mode"), and it is the only one left.

## The one knob, and how one-knob-ness is enforced

| held identical | value |
|---|---|
| checkpoint | `protenix_base_20250630_v1.0.0` |
| seed | `42` (the production seed) |
| input JSON | a **subset of the production** `px_blinded0{0..3}.json`, so the cached a3m alignments are the same objects |
| `model.N_cycle` | 10 (unchanged; the sys-args override must not disturb it) |
| `sample_diffusion.N_step` | 200 |
| samples per query | 5 |
| **the knob** | `sample_diffusion.gamma0`: **0.8 (control) vs 0.0 (test)** |

⛔⛔ **Both arms are run NOW, through the same code path**, not compared against
the existing production pool. The production pool came from the `protenix pred`
click CLI; this probe must use `runner/inference.py` directly because the CLI
does not expose `gamma0`. Comparing a new runner arm against an old CLI arm would
put **two** differences in flight ([[comparison-needs-one-instrument]],
[[reus-rng-streams-comparator-gate]]). The control arm exists solely to make the
comparison single-knob.

## Compounds — n = 62, stratified, fixed here

From `data/cofold_prod/gamma0_targets.json`, derived from `sampling_power.csv`:

* **A, miss under both seeds: 47.** The only compounds that can gain. 15 of them
  sit within 1 Å of the 2.0 Å threshold.
* **B, hit under both but worst-of-two `d_core` > 1.75 Å: 7.** These bound the
  **downside** — a regime change can lose compounds.
* **C, draw-flippers: 8.** Known to be sampling-sensitive, so the knob should
  act most visibly here. A null in C is a strong null.

## Primary measurement — a DISPLACEMENT, not a hit rate

Median **systematic ligand displacement** between the arms: for each compound,
the symmetry-aware RMSD (`CalcRMS`, no re-alignment) between the `gamma0 = 0`
pose and the `gamma0 = 0.8` pose, both brought into the shipped receptor frame.

⭐ A continuous measure is chosen deliberately: it needs no threshold and no
McNemar, so every one of the 62 compounds is informative, where the hit-rate
test threw away 97.3 % of them ([[mcnemar-churn-resolves-worse]]).

## ⛔ KILL RULE, fixed before the read

**Median systematic displacement < 0.5 Å ⇒ the arm is DEAD.** No further GPU, no
submission, record it and stop. Rationale: the compounds that could gain need
~1.99 Å; a knob that moves poses less than 0.5 Å cannot deliver that, and a
quarter of the requirement is already a generous allowance.

**≥ 0.5 Å ⇒ read the secondaries**, and only then consider a 400-compound run.

## Secondaries — read ONLY if the kill rule is passed

1. `Δd_core` on stratum A (sign test, direction only). ⛔ Not a score:
   `d_core` compares a shared core against a *different* molecule's crystal pose.
2. Within-arm pairwise spread. The mechanism predicts `gamma0 = 0` **collapses**
   it toward 0. If the spread does not collapse, the knob did not do what the
   config says and the run is suspect, not the hypothesis.
3. Stratum B: any compound whose `d_core` crosses 2.0 Å **upward** is a loss.

## Stop rules

* ⛔ **Nothing from this probe is submitted.** 62 compounds is not an archive,
  and the live `corr9` entry is the only thing going out today.
* ⛔ Do not quote `Δd_core` as an expected score change.
* ⛔ If the control arm's poses do not reproduce the production pool to within
  the known build noise, **stop and diagnose** — the code path differs and
  nothing in the comparison is trustworthy.
* ⚠️ If the run does not finish by **08:45 UTC**, abandon it rather than rush
  the submission; the slot matters more than the probe.

## Honest prior

**The kill rule fires.** `gamma0` scales noise re-injection inside a posterior
that is already 92.2 % single-cluster with 0.30 Å median pairwise spread, so the
deterministic limit should sit close to where the stochastic samples already are.
Predicted median displacement **0.1–0.4 Å**. A result above 0.5 Å would be a
genuine surprise and would reopen a closed arm — which is exactly why the
threshold is written down before the number is seen.

---

## Outcome, 2026-12-06 07:06 UTC — ⛔ KILL RULE FIRED. ARM DEAD.

Filed in full as `PLAN.md` §8an, Findings 210–211. Nothing from this probe was
submitted, as this document required.

### Execution

Both arms completed through the direct runner (`runner/inference.py`), same
checkpoint `protenix_base_20250630_v1.0.0`, same seed 42, same 62-compound
subset of the production JSONs, `N_sample 5`, `N_cycle 10`, `N_step 200`.
Override binding was proved **before** the run by
`scripts/wsl/_gamma0_binds.sh`, which also confirmed that an invalid
`--sample_diffusion.*` key is rejected rather than silently dropped.

| | ctrl (`gamma0` 0.8) | test (`gamma0` 0.0) |
|---|---|---|
| exit | 0 | 0 |
| wall | 1803 s | 1916 s |
| dirs / cif | 62 / 310 | 62 / 310 |
| errors in log | 0 | 0 |
| converted, `d_cat` ≤ 11.83 Å | 310/310 | 310/310 |

Finished 06:59:28 UTC, comfortably inside the 08:45 UTC abandon deadline.

### Control stop rule: fired, diagnosed, cleared

`gamma0_control_check.py` reported median **0.377 Å** (best of the control's 5
samples vs production sample 0) against this document's 0.30 Å tolerance and
**FAILED**. Per the stop rule the primary was **not** read; the failure was
diagnosed first.

⛔ **The defect was in the yardstick.** The check computed a **min-over-5**
statistic and compared it to §8ac's **median-pairwise** 0.30 Å — two different
estimators. Worse, this document's claim that "the expectation is near-identity"
contradicted the project's own §8ac result that **a Protenix seed is
exchangeable with a sample index**: the control arm is five fresh draws from the
same distribution, not a replay.

`gamma0_control_diag.py` ran the null through the identical construction with
equal draw counts (production samples 1–4 vs control samples 0–3):

| best-of-4 vs production sample 0 | median | p75 | max |
|---|---|---|---|
| NULL — production vs itself | **0.406 Å** | 0.640 | 6.964 |
| CTRL — the probe's control arm | **0.386 Å** | 1.090 | 4.255 |

Sign test: 35 worse / 27 better / 0 ties, two-sided exact **p = 0.3742**.
Decision rule for the diagnosis was fixed before its numbers were seen
(median(CTRL) ≤ median(NULL) + 0.15 Å **and** p > 0.05); **both passed.** The
control arm reproduces production as well as production reproduces itself, so
the entry point is sound and the primary became readable.

### Primary, read against the pre-fixed kill rule

| quantity | value | rule |
|---|---|---|
| **median systematic displacement** | **0.407 Å** | **< 0.5 Å ⇒ DEAD** |
| p25 / p75 / p90 / max | 0.219 / 0.729 / 2.068 / 5.040 Å | |
| receptor fit, worst | 0.310 Å | gate 1.5 Å ✅ |
| within-arm spread, ctrl | 0.635 Å | |
| within-arm spread, test | **0.041 Å** | predicted to collapse ✅ |

⛔ **KILL RULE FIRED at 0.407 Å.** Secondaries (stratum A `d_core` sign test,
within-arm collapse as a gated read, stratum B losses) were **not read**, as
this document required. No further GPU, no submission.

### Why this is a clean negative rather than a failed experiment

⭐⭐⭐ **The mechanism check passed emphatically.** The spread collapsed **15x**
(0.635 → 0.041 Å, 6 % of control), so `gamma0 = 0` genuinely converted the
sampler to a near-deterministic ODE — the knob did exactly what the config says.
The arm therefore did not die of a botched intervention. It died because **the
deterministic limit exists, we reached it, and it sits 0.407 Å from where the
stochastic samples already were.** The ODE endpoint is *inside* the stochastic
cloud (0.407 Å displacement vs 0.635 Å control spread), so there is no hidden
systematic shift toward the mode.

⛔ **4.9x short of relevance.** Stratum A needs a median 1.99 Å improvement to
convert a miss into a hit.

### Prior vs outcome

Predicted median displacement **0.1–0.4 Å**; measured **0.407 Å**. The honest
prior written before the GPU ran was correct, and because the 0.5 Å threshold
was on paper first there was no room to re-read 0.407 Å as encouraging.
