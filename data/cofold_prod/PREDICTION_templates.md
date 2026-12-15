# Pre-registration — templates arm, and the first real accuracy measurement

Written 2026-11-27, **before** any input is built or any GPU time is spent.

## Why this exists

Finding 50 established that **BiSyRMSD < 1.5 Å is the only gate that binds** in
this challenge: across all 12 interim-leaderboard rows, `Successes` equals
`BiSyRMSD Successes` to within 1, PoseBusters runs 98–100 % for everyone, and
lDDT-PLI always passes more often than BiSyRMSD.

Every number this project has produced so far is a **gate** or a **proxy**:
PoseBusters pass rates, `f_NAC`-style plausibility measures, catalytic-serine
distances, MCS transplant scores. **Pose accuracy has never been measured**,
because BiSyRMSD needs a reference and the challenge references are withheld.

That gap is closable. It is the point of this experiment.

## The instrument: a held-out benchmark that mirrors the real task

`data/library/library.csv` holds 193 public ZIKV NS2B-NS3 holo entries. Of
these, **150 are deposited on or after 2023-06-01 and have their ligand in the
active site** (`site == 0`).

Boltz-2's `boltz2_conf.ckpt` has a stated structural training cutoff of
**2023-06-01** (`BOLTZ2_REPORT.md`). So all 150 are **after the cutoff** and
cannot have been memorised. They are the same target, the same construct family
and the same fragment campaign as the blinded 400, and they come with
**ground-truth crystal poses**, so BiSyRMSD and lDDT-PLI are directly
computable with the challenge's own OST scorer (`scripts/ost_score.py`).

**The benchmark mirrors the blinded task in the one way that matters.** Checked
before writing this: of the 400 blinded compounds, **0 match any public ZIKV
protease ligand** — not by InChIKey, not even by connectivity skeleton. Yet
close analogues are plentiful (`data/template_coverage.csv`: typical best-MCS
fraction 0.857, Tanimoto 0.5–0.6). So the real task is *"analogues available,
this exact compound withheld"*, and the benchmark reproduces it by
**leave-one-out**: for each query, exclude its own PDB entry and every entry
sharing its ligand code, but **keep the analogues**. Excluding analogues too
would make the benchmark harder than the challenge and bias against templates.

### Known threat to the instrument, recorded now

The recorded finding [[openbind-nan-distance-band]] says the OST scorer returns
NaN when the *reference* ligand sits 4–10 Å from NS2B, and that 110 of the 400
blinded compounds were projected into that band. **66 of these 150 benchmark
entries are flagged the same way.**

That finding is now in doubt, and this benchmark will settle it: the AF3
baseline submitted the full 3-chain construct and scored **325/400 = 81.2 %**.
If a 4–10 Å reference band NaN'd ~27 % of compounds, no full-construct
submission could exceed ~73 %. So either the band is much narrower than
recorded or it does not cause NaN at all. **The NaN rate on these 150 is a
reported outcome of this experiment, not a nuisance to be worked around.**
If it does fire, the affected queries are dropped from the primary analysis and
the drop is reported with its exact count.

## Arms

All arms use the **official construct** (chain A 46 aa, chain B 168 aa, from
`inputs/NS2B-NS3_protein_sequence.fasta`), fixing Finding 46. One MSA, fetched
once, shared by every arm. Same seed, 5 diffusion samples, `--no_kernels`,
template-free MSA pairing — one knob changes between arms and nothing else.

| arm | ligand input | templates |
|---|---|---|
| **A (control)** | SMILES | none |
| **B** | SMILES | leave-one-out, from the public post-cutoff set |

Arm A is deliberately the *current production pipeline* transplanted onto the
official construct, so it doubles as a check on Finding 47 at the level of
predictions rather than scoring.

## Primary outcome and analysis

**Challenge success** per compound: `BiSyRMSD < 1.5 Å AND lDDT-PLI > 0.8`.
PoseBusters is **reported but not gated**, per Finding 49 — the backend does not
apply the checks I was measuring.

Selection within the 5 samples is **confidence argmax (rank 0)** in both arms.
No PoseBusters filtering, no site filtering, no chirality swapping. Those are
submission-rule questions; this experiment is about the model's accuracy, and
mixing the two is how Finding 51 happened.

Paired design, same compounds in both arms. Test: **exact two-sided McNemar**
on the discordant pairs, α = 0.05.

## Power, computed before choosing n

Simulated (20 000 trials per cell), paired binary outcome, exact McNemar,
two-sided α = 0.05, assuming the arms disagree on 25 % of compounds:

| n | +5 pp | +8 pp | +10 pp | +15 pp | +20 pp |
|---|---|---|---|---|---|
| 40 | 0.05 | 0.10 | 0.15 | 0.37 | **0.68** |
| 75 | 0.09 | 0.22 | 0.33 | **0.71** | 0.96 |
| 150 | 0.19 | 0.44 | **0.64** | 0.96 | 1.00 |

⛔ Per [[sample-size-does-not-buy-resolution]], this table is the reason for the
staging, not a decoration. **n = 40 can only see a large effect.**

**Stage 1: n = 40**, drawn by stratified sampling on heavy-atom count across the
150 (the set spans 8–51 heavy atoms, median 21). Pre-declared readings:

| observed templates effect | pre-declared conclusion |
|---|---|
| **≥ +20 pp** | real and large; act on it |
| +8 to +19 pp | **underpowered at this n**; descriptive only, escalate to Stage 2 |
| −7 to +7 pp | no decision possible at n = 40; escalate only if a reason beyond this number exists |
| **≤ −8 pp** | templates hurt; do not escalate |

**Stage 2: the remaining 110**, run only on the middle two readings, giving
n = 150 and a 0.64 power read at +10 pp.

## Point predictions, recorded before the run

* **Arm A (control) success rate: 55 %.** The baselines put AF3 at 81.2 % and
  Boltz-2's rank-1 18-check validity far below AF3's (67.8 % vs 92.25 % in my
  own measurements), so Boltz-2 should land well under AF3's number.
* **Templates effect: +20 pp**, i.e. arm B at ~75 %. This is close to ideal
  template territory — same protein, same site, close analogues at MCS 0.86 —
  and it is the top of the pre-declared "act on it" band, so I am predicting the
  best case and will be measured against it.
* **NaN rate on the 150: under 5 %**, contradicting the recorded 27 % band
  projection, on the strength of AF3's 81.2 %.

## The CCD question — declared secondary, and why it is not an arm

The user raised Huddleston & Walters, *If You Give a Cofolding Model a CCD ID*
(2026-11-18, doi 10.5281/zenodo.24326120). Its finding is that **Boltz-2 gains
~22 pp from CCD input, and the gain is memorisation of deposited atom names**:
swapping deposited names for generic ones removes the gain *while keeping the
stored conformer* (PXR 60 → 33 %, CYP3A4 62 → 48 %), so the conformer
contributes nothing.

Decisively for us, **the gain disappears or reverses after the training
cutoff**:

| set | SMILES → CCD, before cutoff | SMILES → CCD, after cutoff |
|---|---|---|
| PXR | 47 → 80 % | 24 → **20 %** |
| CYP3A4 | 42 → 68 % | 40 → **45 %** |
| random PDB | 84 → 92 % | 50 → **46 %** |

The challenge references are withheld, unreleased structures — post-cutoff by
construction. Two of the three post-cutoff comparisons are **negative**. So the
expected effect here is zero to slightly negative, and building a CCD arm as a
primary would be optimising a leakage channel that cannot fire.

It is also largely unavailable: **126 of the 150** benchmark ligands carry
new-style 5-character codes (`A1B9J`-type, minted 2023+), which Boltz's
`~/.boltz/mols` cache predates. A CCD arm would be restricted to the 24
three-character-code entries — far below any useful power.

**What will be done instead:** report how many of the 400 blinded compounds have
*any* CCD code in Boltz's local cache, by InChIKey. If that number is
materially large, the question gets its own pre-registration with its own power
calculation. It is not folded into this experiment.

## Stop rules

1. If the official-construct MSA fetch or the template parse fails, stop and
   report; do not substitute the 231-residue construct.
2. If arm A's NaN rate exceeds 20 %, stop before arm B — the instrument is
   broken and the comparison would be meaningless.
3. If arm A's success rate exceeds 85 %, treat the benchmark as suspect for
   leakage despite the cutoff, and report that before reading arm B.
4. Nothing in the submission changes on the strength of this experiment until
   both arms are scored and the reading falls in the "act on it" band.

---

## OUTCOME (filled in 2026-11-27, after the run)

| pre-registered | predicted | observed |
|---|---|---|
| arm A (control) success | 55 % | **22.5 %** (9/40) |
| templates effect | +20 pp | **+2.5 pp** |
| NaN rate | < 5 % | 45 % strict / **0 % genuine** — stop rule 2 fired and was traced to the tutorial scorer, not the data (Finding 54) |

**Verdict, read off the pre-declared bands with no re-thresholding:** +2.5 pp
falls in the −7 to +7 pp band → **"no decision possible at n = 40"**. Exact
two-sided McNemar p = 1.0000 on 3 discordant pairs of 40.

**Stage 2 (n = 150) is NOT escalated.** Reason, recorded before looking for
others: the observed discordance is 7.5 %, and an effect cannot exceed the rate
at which the arms disagree, so the maximum resolvable effect here is ±7.5 pp.
At n = 150 the power is 0.52 at +5 pp and 0.97 at +7 pp — adequate, and still
pointed at a quantity that cannot matter, because the gap to the leaderboard is
~50 pp. ~3.5 h of GPU for ≤7 pp is the wrong purchase.

**Two unplanned checks were added and both were decisive** (§7u):

1. **Positive control** — every reference scored against itself: 40/40,
   max BiSyRMSD 1.55e-06 Å. The instrument is sound, so 22.5 % is real.
2. **Oracle best-of-5** — 30.0 % (arm A). Selection headroom is +7.5 pp and in
   23 of 40 queries no sample lands within 3 Å. This bounds every reranking
   idea at once and moves the search to the model itself.

**Stop rule 2's own lesson:** it fired correctly and it was right to stop. What
it caught was the instrument, exactly as intended — but only because the rate
was checked against a prediction. A 45 % NaN rate accepted as "a property of
this target" would have voided the whole benchmark.
