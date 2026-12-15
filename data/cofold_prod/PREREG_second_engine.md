# Pre-registration: the generation arm — a second co-folding engine

Written 2026-12-02, **before Protenix has produced a single pose on this
machine.** Deadline 16 December; ~28 submission slots remain at 1 per 12 h.

## Why generation rather than selection

Finding 118: **326 of 400 compounds (81.5 %) have a single-cluster sample pool**
at the 3.0 Å threshold where clusters are mutually exclusive answers. Finding
119: the ceiling on *any* selector over that pool is **+9 to +10 pp**, i.e.
60.0 % → ~70 %, against a leader at 81.0 %. **Selection cannot close the gap
even with a perfect oracle, so the pool has to change.**

And the pool demonstrably *can* change. On the 15 compounds held out from both
engines (deposited after 2025-06-30), with references and one scorer:

| | oracle | random pick |
|---|---|---|
| Boltz-2, 5 samples | 2/15 | 0.40 |
| of3-ob, 5 samples | 1/15 | 1.00 |
| **union, 10 poses** | **3/15 (20.0 %)** | 0.70 |

⭐ **The two engines' successes are disjoint** — Boltz-2 solves 7IAX and 7IB7,
of3-ob solves 7IAT, and neither solves the other's. A second engine adds correct
poses the first misses.

⛔⛔ **But that is a CEILING, and the same arithmetic kills the naive version of
this arm.** A random pick over the union expects 0.70/15 = 4.7 %, *worse* than
of3-ob's own 1.00/15 = 6.7 %. **Pooling a weaker engine's poses lowers the
expected quality of any pick that cannot tell the engines apart** — and Finding
110 showed our selectors cannot. So "pool two engines" is not the arm. The arm
is **a second engine of comparable strength**, where agreement between two
independently trained models is itself the selection signal.

## The engine, and its licence basis

`protenix_base_20250630_v1.0.0` — 368 M parameters, PDB cutoff **2025-06-30**,
identical to of3-ob's. That matching matters twice over: the two engines are
held out on exactly the same structures, so no comparison between them inherits
a contamination asymmetry ([[heldout-is-relative-to-a-model]]).

⚠️ **Licence, recorded because it was checked rather than assumed.** The
Protenix README states "The Protenix project including both code and model
parameters is released under the Apache 2.0 License", the repository LICENSE is
Apache-2.0, and the **only** carve-out named anywhere is for *Protenix-v2*,
whose weights are "proprietary and confidential ... not released under any
open-source license". `docs/supported_models.md` carries no licence text at all
and the Hugging Face model card returned HTTP 401. So no page names this
checkpoint's licence directly; the basis is the general sentence plus a carve-out
explicitly scoped to v2, which this is not. ⛔ **Protenix-v2 will not be used.**
The weights host is to be inspected at download for any licence shipped beside
the file, and the finding recorded here.

## Stage 1 — pipeline validation on the 15 (NOT a decision)

Run Protenix-2025 on the same 15 held-out compounds, 5 samples, our cached MSAs,
and score with the same OpenStructure path.

⚠️ **This stage decides nothing about engine quality.** n = 15 with 3 total
successes across both existing engines cannot resolve a difference between
engines; Finding 119 already showed this pool has **0 mixed compounds and 0.0 pp
of resolvable headroom**. Treating a number from it as a verdict would be the
error of [[sample-size-does-not-buy-resolution]] all over again. Its job is to
prove the pipeline: that inputs build, MSAs are read, poses land at the site
(`d_cat` is a free validator), and the scorer runs.

| gate | pass condition |
|---|---|
| S1a | 15/15 queries produce 5 poses each; no silent skips (count the files, the exit code lies) |
| S1b | **75/75 poses pass `d_cat` ≤ 11.83 Å** — of3-ob managed 4000/4000, so anything less is a pipeline fault, not a model result |
| S1c | peak VRAM < 8 GB at our ~240-token target |

## Stage 2 — Protenix-2025 ALONE on the blinded 400

10 samples, the identical gate-first selection as the scored entry
(`d_cat` ≤ 11.83 Å → full pb22 → argmax among survivors), then **submit it as a
standalone entry**.

⭐ **Alone, and before any consensus.** A consensus entry confounds two
unknowns: whether Protenix is a peer and whether consensus helps. If a combined
entry scored 58 % we could not say which half caused it. This is the same error
the project has now made three times by stating a comparison without fixing one
instrument and one object ([[comparison-needs-one-instrument]]). One engine, one
number, one slot.

### Pre-registered reading, with the bar fixed now

The board is the only instrument that can measure a blinded 400. Our incumbent
is **120/200 = 60.0 %**. The two totals are measured on the same 200 compounds
so they are correlated and the board does not expose the pairing, which means a
McNemar test is impossible and only a difference of totals is available.
A binomial SE at p = 0.6, n = 200 is 3.46 pp ≈ **6.9 compounds**, so:

| Protenix-2025 alone | reading | consequence |
|---|---|---|
| **≥ 120** | a peer or better | proceed to Stage 3 consensus |
| 110–119 | same class, slightly weaker | Stage 3, but weighted to of3-ob on ties |
| 100–109 | weaker; inside ~3 SE | **Stage 3 only if its failures look disjoint**, else stop |
| **< 100** | not a peer, pooling is dilution | ⛔ **arm closed**, revert, write it up as a null |

⛔ **Declared now: a loss does not get re-read as encouraging.** The ladder
above is the whole decision; "promising" is not one of its rungs.

## Stage 3 — consensus, only if Stage 2 earns it

Pool of3-ob's 10 and Protenix's 10, gate both, and prefer a pose that the other
engine independently reproduces (minimum cross-engine ligand RMSD after CA
superposition). ⛔ It must be scored against **both** single-engine entries and
against a random pick over the pooled candidates, on one instrument, before it
is submitted — the ablation that `cen` passed while selecting the worst pose
([[direction-test-passed-by-trivial-ablation]]).

## Slot hygiene, which is a real risk and not a formality

⛔⛔ **The board counts only the latest valid submission, so every test
submission REPLACES our 60.0 %.** The scored archive is preserved at
`openbind_bc1_of3.zip`, md5 `1eb43f9e4cf087050a54da93620017e1`, and is
re-uploadable. Rules fixed now:

1. After each experimental submission is scored, **re-upload whichever archive
   scored highest** rather than leaving the experiment live.
2. ⛔ **No experimental submission within 48 h of the 16 December deadline.**
   Whatever is live at the close is the final entry.
3. Every submission is logged in `SUBMISSION_LOG.md` with its md5 before it is
   sent, so the best archive can always be identified and restored.

---

## Addendum, 2026-12-02: four competitors' published method reports

Read **before any Protenix pose existed on this machine**, which is why the
prediction below is a prediction. Four entrants above us published method
reports; these are their own unverified claims, so what follows is treated as
**leads to test, not results to adopt**. ⚠️ The reports also contain real
internal inconsistencies — one page's header says "Protenix fine-tune" while its
method section describes no fine-tuning, the same page's method describes a
72.5 % entry rather than the row it is attached to, and one states a live score
(68.5 %) different from its board row. So no number below is quoted as fact.

### What three or four of them agree on

| claim | who | bearing on us |
|---|---|---|
| **Protenix `protenix_base_20250630_v1.0.0`** is the co-folding engine | 3 of 4; two name this exact checkpoint | ⭐⭐ independent convergence on the engine this pre-registration already chose |
| it **beats OpenBind-0** (claimed +8.8 points per sample over 590 interfaces) | 1, with a paired test | a claim, not a measurement of ours; Stage 2 is still how we find out |
| **model confidence is at or below random** for selection | 3 of 4 | ⭐⭐ independently replicates our Finding 110 (z = −3.77) |
| **pocket conditioning is negative** (one reports p = 1e-23; another 19.5 % vs 24.4 %) | 2 | confirms Finding 109, and goes further than our "inert" |
| **paired MSA makes no difference** (p = 1.000) | 1 | ⭐ exactly reproduces Finding 104's zero discordance |
| **no geometry repair**: a 0.96 Å repair displacement costs 0.96 Å of BiSyRMSD | 1 | supports Finding 115, that repair is worth ≈ 0 |
| **nobody uses a catalytic-serine contact** | 0 of 4 | our `d_cat` bound appears to be ours alone — and is inert anyway |

⭐⭐ So five of our own negative results are independently corroborated by
entrants scoring 9–17 pp above us. That is the strongest evidence yet that our
instrument is sound and that the gap is **not** in anything we have been
measuring.

### ⛔⛔ And one of our results needs its scope narrowed, not retracted

Two of the four select by a **consensus/medoid rule** — "medoid over the passing
samples, computed after superposition" with symmetry-corrected RMSD, and "the
one with the largest number of other samples within 2.0 Å". That is the rule
Finding 120 filed as a null yesterday.

The null stands as measured, but **it was measured on Boltz-2 pools** (arms A and
D), and like the `d_cat` gate before it, a selector's value is engine-specific
(Finding 109). The declared consequence in `PREREG_medoid_selector.md` — "the
consensus family is closed" — is therefore **over-stated and is hereby narrowed
to: closed on Boltz-2 pools.** It is re-opened for Protenix, on one condition
set out now rather than after the fact.

### Pre-registered prediction P1, the one that matters

Finding 118 explains *why* the medoid did nothing for us: **81.5 % of of3-ob's
pools are a single cluster at 3.0 Å** — there is nothing to be medoid of. For a
medoid rule to be doing the work two entrants credit it with, **Protenix's pools
must be materially less degenerate than of3-ob's.** That is measurable with the
instrument already built (`scripts/pose_spread.py`), needs no references, and
costs nothing beyond the poses.

| P1 | multi-cluster fraction of Protenix pools at 3.0 Å single-linkage | consequence |
|---|---|---|
| **≥ 30 %** | pools are genuinely diverse; the medoid has room | adopt the medoid for Protenix and say so |
| 22–29 % | ambiguous | measure the medoid against its oracle and a random ablation before adopting |
| **18–21 %** | **indistinguishable from of3-ob's 18.5 %** | ⛔ the medoid **cannot** be what earns their scores; do not adopt it on their authority, and look for the real cause |
| < 18 % | even more degenerate | ⛔ same, more strongly |

⚠️ **Denominator pinned now, 2026-12-02, before any Protenix pool on the 400
exists.** P1 is read on the **blinded 400**, which is the same object of3-ob's
18.5 % was measured on. It is **not** read on the Stage 1 fifteen: 15 compounds
cannot separate 18 % from 30 % (the 95 % interval on 15 draws at p = 0.185 spans
roughly 4–46 %), so a number from that pool would be unreadable against these
bands — the error of [[sample-size-does-not-buy-resolution]]. Stage 1 measures
the pipeline; P1 waits for Stage 2's poses.

⛔ Declared now: **"two entrants above us do it" is not evidence that it works.**
It is evidence that they believe it works. If P1 lands in the bottom two rows we
have learned something about their reports, not about selection.

### Noted for later, not opened now

One entrant reports template transfer at **39.0 %** against Boltz-2's 24.4 % on
their own 41-complex held-out set, and **88 % (15/17) at MCS coverage ≥ 0.8** —
far above the 27–30 % our own end-to-end transplant measured. The difference
they name is **protein-aware flat-bottom minimisation** (every protein heavy
atom within 6 Å held fixed, close pairs pushed to 0.80 × the vdW sum) and a
per-compound receptor chosen to match the donor's Tyr161 rotamer. ⚠️ Our
`transplant.py` minimises **in vacuum** with `CLASH_CUT = 2.4 Å`, which is
exactly `CLAUDE.md` defect 3 and has never been fixed, so our 27–30 % may be a
measurement of that defect rather than of the method. **This is a separate arm
and is not opened here**; it is recorded so the number is not re-quoted as a
property of transplantation.

---

## Results

### Stage 1 — all three gates PASS (2026-12-02)

Run: `protenix pred -s 42 -e 5 -n protenix_base_20250630_v1.0.0`, template-free,
our cached a3m pair, 426 s wall for 15 queries on the RTX 4060.

| gate | result |
|---|---|
| S1a 15/15 queries x 5 poses | ✅ 15 dirs, **75 cif**, 15 "succeeded" lines, 0 errors |
| S1b 75/75 within `d_cat` <= 11.83 Å | ✅ **75/75**; min 4.02, median 5.70, max 8.29 Å |
| S1c peak VRAM < 8 GB | ✅ **3527 MiB** peak over 209 samples at `N_token` 227 |

⭐ The weights fetch, which `PREREG` asked to have recorded: the checkpoint
came from **`https://protenix.tos-cn-beijing.volces.com/checkpoint/protenix_base_20250630_v1.0.0.pt`**
(a Volcengine TOS bucket), together with `components.cif`,
`clusters-by-entity-40.txt` and `obsolete_release_date.csv`. **No licence file
was shipped beside the weights**, so the Apache-2.0 basis remains the README
sentence plus the v2-scoped carve-out, exactly as recorded above and no stronger.

⭐ Two input properties were verified rather than assumed, because both are
places a silent fault would have invalidated the engine comparison:

* **our MSAs were consumed, not re-searched.** `msa_search` logged "do not need
  to update msa result, so return itself", the run reported `use_msa=True` and
  `N_msa 927`, and the input JSON points at the same four a3m files of3-ob read.
* **no templates.** `InferenceTemplateFeaturizer` requires a `templatesPath` key
  on the protein chain; our JSON has none, so `t_path` is empty and the template
  branch is never entered. of3-ob was also run template-free, so neither side of
  the comparison carries structural information the other lacks.

`scripts/px_to_pdb.py` additionally asserted, per pose: both chains match the
**official 46+168 construct by sequence** (not by residue count — a count
matches a wrong construct too, which is `CLAUDE.md` defect 2), exactly one
ligand residue, zero hydrogens, heavy-atom count equal to RDKit's count for that
SMILES, unique ligand atom names, and the written PDB re-read. Query attribution
is by **output directory**, not a substring search over names.

### Stage 1 scores — and what they are not

Four engines, the SAME 15 compounds, one scorer, 5 samples each
(`scripts/px_heldout_compare.py`):

| arm | selected | oracle best-of-5 | best-of-N BiSyRMSD, median |
|---|---|---|---|
| Boltz-2 | 0/15 (0 %) | 2/15 (13 %) | 3.59 Å |
| of3-ob, unpaired MSA | 1/15 (7 %) | 1/15 (7 %) | 3.52 Å |
| of3-ob, paired MSA | 1/15 (7 %) | 1/15 (7 %) | 3.65 Å |
| **Protenix-2025** | **4/15 (27 %)** | **7/15 (47 %)** | **1.63 Å** |

Paired against the matched-MSA of3-ob arm: **discordance 6-0 in Protenix's
favour, exact two-sided McNemar p = 0.0312.**

⚠️ **6-0 is exactly the minimum split that clears p < 0.05 at n = 15**,
so the result sits precisely on the edge this pre-registration drew. It was
therefore re-read through an instrument sharing no code with OpenStructure
(`scripts/px_verify_independent.py`): protein superposition by **sequence
alignment** rather than residue number, with the fit RMSD gated at 2.0 Å, and
RDKit `CalcRMS`, which is symmetry-corrected and does **not** re-align.

| on the 6 discordant compounds | best-of-N median | under 1.5 Å |
|---|---|---|
| of3-ob, paired MSA | 3.71 Å | **0/5** |
| Protenix-2025 | **0.73 Å** | **4/4** |

Protenix's four measurable best poses are 0.48, 0.49, 0.73 and 0.86 Å;
of3-ob's five are 2.71, 3.47, 3.71, 4.17 and 6.01 Å. Two compounds were
withheld by the fit gate rather than passed through on a bad correspondence, and
the fit quality is the same on both sides (~1.9 Å), so the contrast is not an
artefact of superposition. The single unscoreable pose in the run is Protenix's
and counts as a **failure**, so the one instrument asymmetry present runs
against the engine that won.

⛔⛔ **This still does not decide the arm, and the pre-registration said
so before the number existed.** The 15 are small post-cutoff fragments, and
of3-ob scores **7 % here against 60.0 % on the blinded 400** — the same
pipeline, the same scorer. A pool on which the incumbent under-performs its real
score by 53 pp cannot be used to extrapolate a ratio to the 400. What Stage 1
establishes is the two things it was declared to test — the pipeline runs and
the scorer runs — plus a strong enough prior to justify the GPU hours.
**Stage 2 is the decision, read against the 4-rung ladder.**

### Stage 2 — running, and the selection path dry-run first

Launched 2026-12-02, 4 chunks of 100, `-e 10` to match the scored entry's
selection budget, template-free, same MSAs, seed 42. Expect 4000 cif.
⭐ The user approved submitting the standalone Protenix entry in advance, so
the slot is spent the moment the gates are read; the whole path was therefore
dry-run on the Stage 1 poses first, where a mistake costs nothing.

**The gate-first path now runs on a Protenix pool with no new code.**
`of3_gate_select.py` takes a `--tag` and a `--smiles-source`, so one selector
serves both engines; `px_to_pdb.py` writes `*_model.pdb` with the confidence
JSON beside it under the name that selector already looks for, and the
`ranking_score` / `sample_ranking_score` key difference between the two engines
is absorbed there rather than in a second code path.

⛔ **One hazard found and closed before it could fire:** the output CSV names
were hard-coded to `of3_400_*`, which are the **provenance of the live 60.0 %
entry**. A Protenix run would have silently overwritten the record of what was
actually submitted. `--phase dcat` now refuses to overwrite an existing
inventory without `--force`, and non-`of3` tags no longer carry `_400_` in the
filename, because a count in a filename is a claim about the contents and a
15-compound dry-run must not be called `_400_`.

Dry-run on the Stage 1 fifteen (`--tag px15 --smiles-source bench`):

| phase | result |
|---|---|
| dcat | 75/75 pass, independently reproducing `px_to_pdb.py` |
| pb | **0.45 s/pose**, so the 4000-pose run is ~30 min, not hours |
| select | 15/15 compounds keep a fully gated pose — the gate does not starve |
| scored | **4/15**, the same as confidence argmax; oracle 7/15 |

⭐ That the gate-first rule and plain confidence argmax both land on 4/15 is
what Findings 110 and 119 predict: on a pool this degenerate the selector is
already at its ceiling, and the gate's value is removing off-site and busted
poses rather than ranking good ones.

⚠️ **Two things to watch on the 400, recorded now so they are not
explained away later.**

1. **Protenix clashes more than expected.** Sample-level pb22 pass was
   **62/75 = 82.7 %** (pb18 84.0 %), and 12 of the 13 failures are
   `minimum_distance_to_protein`, i.e. clashes, with 1 `tetrahedral_chirality`.
   Our of3-ob 400 ran at 92.0 % local pb22. If the 400 reproduces ~83 %, the
   gate still has 10 samples to choose from, but any compound whose 10 samples
   all clash becomes a non-scoring row. **Count compounds with zero gated
   samples before selecting, and do not fill them silently.**
2. **One pose in 75 was unscoreable**, reason `no ligand assignment` —
   pose-specific, not a format fault (the other four samples of that compound
   scored 4.0–4.6 Å, so it was lost either way). ⛔ It is **undetectable
   without a reference**, so there is no action available on the blinded 400;
   it is recorded as a ~1.3 % unscoreable rate that applies to any engine, not
   as a Protenix defect.

### Stage 2 — the run, and P1 read (2026-12-02)

Run: 4 chunks of 100, `protenix pred -s 42 -e 10 -n protenix_base_20250630_v1.0.0`,
template-free, the same cached a3m pair, **WALL 20054 s (5.6 h)**, peak VRAM
**3519 MiB** (Stage 1 predicted 3527). Counted rather than trusted: **400 dirs,
4000 cif, 4000 confidence json, 0 dirs off 10 samples, 0 truncated writes.**

`px_to_pdb.py` converted all 4000 with every per-pose assertion passing — both
chains matching the official 46+168 construct **by sequence**, one ligand
residue, zero hydrogens, heavy-atom count equal to RDKit's for that SMILES,
unique atom names, PDB re-read.

**Site selection is not Protenix's failure mode.** `d_cat` median 5.04 Å, p95
6.33, p99 7.34 — inside the 3.97–9.69 Å crystal range. Exactly **1 pose in 4000**
exceeds the proven 11.83 Å bound (`blind_challenge_084` sample 4, 20.57 Å) and
its compound keeps the other nine, so **no compound has zero d_cat-passing
samples**. Two independent instruments (the converter and the selector's own
`--phase dcat`) agree on this to the pose.

#### P1: ⛔⛔ bottom band. The medoid is closed on a second engine.

| engine, blinded 400, 10 samples | single-cluster @ 3.0 Å | multi-cluster (P1) |
|---|---|---|
| of3-ob | 326/400 = 81.5 % | 18.5 % |
| **Protenix-2025** | **369/400 = 92.2 %** | **7.8 %** |

P1 was declared to re-open the medoid family only if Protenix's pools were
**materially less degenerate** than of3-ob's. They are **more** degenerate:
7.8 % falls in the `< 18 %` row, whose pre-registered consequence is "⛔ same,
more strongly". Median pairwise ligand RMSD within a pool is **0.30 Å**, p90
1.16 Å; 325/400 pools agree within 2.0 Å across all ten samples.

Three consequences, all of them pre-committed rather than chosen now:

1. **The medoid is not what earns the two entrants' scores.** Tested on two
   engines, one instrument, a denominator pinned before the poses existed. As
   declared: "we have learned something about their reports, not about selection."
2. **The selector ceiling on Protenix is +7.8 pp**, tighter than of3-ob's
   +9–10 pp. Selection remains capped far below the gap to the leaders.
3. **`-e 10` buys almost no pose diversity** — 92 % of pools hold one answer.
   A future production run can use far fewer samples for nearly the same result,
   which is a 5× budget saving, not an accuracy loss.

### Derived BEFORE the board replied: the admissible sets are nearly NESTED

Computed from `px_pb.csv` and `of3_400_pb.csv` alone — no references, no board.

| | compounds |
|---|---|
| Protenix admissible (>=1 pb22-clean sample) | 343 |
| of3-ob admissible | 383 |
| **both** | **342** |
| **Protenix only** | **1** |
| of3-ob only | 41 |
| neither — unreachable zeros for both engines | 16 |
| union = best-admissible hybrid | **384 = 96.0 %** |

⭐⭐⭐ **Protenix's admissible set is almost a strict subset of of3-ob's.** Only
**one** compound in 400 is rescued by Protenix's gate pass and lost by of3-ob's.
So the gate failures are **nested, not disjoint** — which is directly the
condition the 4-rung ladder's third rung asks about, now answerable without the
board.

Two consequences, both stated before the score exists:

**1. The standalone entry is the right measurement, and it is invertible.**
Its board score is `0.8575 x C_px`, so the result gives Protenix's conditional
accuracy **exactly**: `C_px = score / 0.8575`. A hybrid entry could not do this,
because its score mixes `C_px` and `C_of3` with no way to separate them. That is
the whole reason to spend the slot on the standalone rather than the higher-
scoring hybrid.

**2. A best-admissible hybrid turns "+7.3 pp or bust" into "any improvement
wins".** Shipping the Protenix pose where it is gated and the of3-ob pose
otherwise is strictly non-negative over Protenix standalone, since it only ever
replaces a certain zero. It beats the 60.0 % incumbent iff
`C_px / C_of3 > 342/343 = 0.997` — i.e. iff Protenix is better per admissible
compound **at all**, rather than better by 7.3 pp.

| if C_px is | Protenix standalone | best-admissible hybrid |
|---|---|---|
| 55 % | 47.2 % | 53.6 % |
| 62.7 % (= of3-ob's) | 53.8 % | 60.2 % |
| 70 % | 60.0 % | 66.5 % |
| 75 % | 64.3 % | 70.7 % |

⛔ **So the threshold that actually matters is pre-registered here and now:**
a standalone score **above 53.8 % (≈ 108/200)** implies `C_px > C_of3` and
therefore that the hybrid beats 60.0 %. Below it, Protenix is not better per
admissible compound and the arm closes as declared. This does **not** replace
the 4-rung ladder, which governs Stage 3; it is the separate, strictly
non-negative deployment question, and its answer is fixed in advance so neither
outcome can be re-read.
