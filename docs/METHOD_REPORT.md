# local-cofold — Method Report

**OpenBind Blind Challenge 1 · Structure Track · alias `local-cofold` · ZIKV NS2B-NS3 protease**

> **Revision note, 2026-12-15.** This is the method report that accompanied the entry on the leaderboard, as revised on
> 2026-12-04 (the 71.5 % entry), converted from the published HTML page to Markdown with its wording kept. Text added or
> changed after that date is marked **[2026-12-15]**. The numbers have moved since: the final entry, `arb4`, scores
> 146 / 200 (73.0 %) on the live half and 296 / 400 (74.0 %) on the final board ([FINAL_RESULT.md](FINAL_RESULT.md)). For the final state read [README.md](../README.md), [PIPELINE.md](PIPELINE.md) and
> [LEADERBOARD_HISTORY.md](LEADERBOARD_HISTORY.md). Two statements below were true on 2026-12-04 and are not true of the final
> entry; both are corrected where they occur: "385 of 400 poses are raw engine output" (for `arb4`: 374 raw, 26 constructed)
> and "Code is not currently public" (it is: this repository).

Two open co-folding engines merged under a reference-free gate, on one 8 GB laptop GPU, with every pose a raw engine
output except fifteen that were rebuilt to fix inverted stereocentres. It scores **71.5 %** at rank 13, above every
organizer baseline. The method that produced the last eleven points is not a model — it is treating the leaderboard as a
controlled experiment.

*Revised 4 December 2026 · alias: local-cofold · 400 / 400 complexes · live score 71.5 %, rank 13 · ZIKV NS2B-NS3 protease*

---

## 1. Summary

400 complexes from two engines — Protenix and OpenFold3 under the open OpenBind-0 weights — generated on an 8 GB RTX 4060
laptop GPU, merged per compound by a gate fixed in writing beforehand, then fifteen poses rebuilt to correct engine
stereochemistry.

The organizers state the aim is "not simply to produce a leaderboard, but to understand where methods succeed, where they
fail, and how they can be improved." This report is written to that brief. It leads with what we got wrong, carries every
retraction we have had to make, and reports four levers we closed by measurement — which is most of the work.

Five scored submissions on the same 200 compounds. Each step is attributed below; the board was the only instrument
entitled to measure any of them.

| Entry | Score | Rank | PB | What changed |
|---|---:|---:|---:|---|
| Boltz-2 | 22.5 % | 67 / 72 | 182 | first entry |
| OpenBind-0 | 60.0 % | 38 / 76 | 189 | engine swap |
| Protenix | 60.0 % | 38 | 169 | engine swap, flat score |
| Hybrid | 67.0 % | 26 | 189 | merge the two |
| **Hybrid + stereo repair** | **71.5 %** | **13** | **199** | 15 poses rebuilt |

> **Where we stood against the organizers' own baselines (2026-12-04).** Conditional on being admissible, our poses are at
> **71.9 %** against `baseline-OpenBind-0` 63.6 %, `baseline-AlphaFold3` 51.9 %, `baseline-gnina` 44.7 % and
> `baseline-boltz2` 33.3 %. Our earlier report said honestly that we were a faithful reproduction of a published baseline.
> That is no longer true, and the two things that changed it are both in this document: **the merge (§3) and the
> stereochemistry rebuild (§4)**.

Three results we would most like others to check, all reference-free:

1. **A gated score factorises, so a submission merged from already-scored archives turns the leaderboard into a two-sided
   control** (§3). This is how we measured a +7.4 pp generation effect on a fixed denominator, with no references.
2. **Co-folding engines pick a fixed hand for a stereocentre, so re-sampling cannot fix chirality — but the pose can be
   rebuilt** (§4). Rebuilt poses scored at 90 %, above our own engines' 71.9 %.
3. **Local refinement of a co-folded pose is net negative, and the standard way of validating it says the opposite** (§6).
   Perturb-and-recover overstated the method five-fold.

The live entry as scored on the board's 200 of 400 compounds on 2026-12-04. Conditional figures are decoded as in §7.

| Quantity | Value |
|---|---:|
| Predicted complexes | 400 / 400 |
| **Success rate** | **71.5 % (rank 13 at scoring; 16 on 4 Dec)** |
| Successes / BiSyRMSD successes | 143 / 143 |
| PoseBusters successes | 199 / 200 |
| BiSyRMSD, raw board mean | 1.7311 Å |
| BiSyRMSD, mean over admissible poses | 1.639 Å |
| (rank 1, same measure) | 1.168 Å |
| Conditional accuracy | 143 / 199 = 71.9 % |
| Poses shipped as raw engine output | 385 / 400 |
| Poses rebuilt (stereochemistry only) | 15 / 400 |

---

## 2. Generation

One receptor construct for all 400 compounds, taken verbatim from the challenge FASTA: NS2B 46 aa as chain A, NS3 168 aa as
chain B, 214 residues, ligand as chain C. The MSA is fetched once and referenced from all 400 inputs, so no server call
occurs at inference time and **no blinded SMILES left the machine**.

The two production runs. Both are open weights on consumer hardware; neither was fine-tuned by us, and no proprietary data
was used.

| | Arm A | Arm B |
|---|---|---|
| Engine | OpenFold3 0.5.1 | Protenix |
| Weights | `of3-ob-2025-06-30-174k` | open release |
| Templates | off | off |
| Samples per compound | 10 | 10 |
| Hardware | RTX 4060 Laptop, 8 GB VRAM — 2.7 GB peak for OpenFold3 | (same) |
| Conditional accuracy | 63.5 % | 71.0 % |
| Admissible (PB) of 200 | 189 | 169 |

The two engines are **complementary rather than redundant**, and that is the whole basis of the merge. Protenix places
poses better; OpenFold3 under OpenBind-0 produces admissible poses far more often. Neither ordering of a single engine
beats using both.

> **A defect worth naming: the MSA `key` column is a pairing index.** In the Boltz-format MSA CSV, `key` is a **pairing
> index**: keys 0–124 are genuine cross-chain paired rows and `key = −1` is unpaired. Flattening the file to a single a3m
> discards the paired block entirely — for an *obligate heterodimer*, the one case where pairing should matter most. We
> fixed it, then measured it on 15 held-out compounds with one knob changed: **zero discordant pairs, maximum possible
> effect 0.0 pp**. The fix stays because it is the honest configuration; it buys nothing on this target.

---

## 3. The merge, and a leaderboard used as a control

The rule is one line: **take the Protenix pose where it is admissible, otherwise the OpenFold3 pose.** The interesting part
is that this construction lets a blinded leaderboard measure generation and gating separately, with no references.

> **A gated score factorises.**
>
> `score = (admissible fraction) × (accuracy among admissible)`
>
> The left factor is **measurable on blinded data** — PoseBusters needs no reference. So if a new submission shares one
> factor with an already-scored one, the board reports the other in isolation. Build the new entry out of *already-scored
> components* and the board stops being a scoreboard and becomes a two-sided control.

The same merged entry read against each of its two parents. Each comparison holds one factor fixed, so each isolates the
other.

| Comparison | Admissible | Successes | What it isolates |
|---|---:|---:|---|
| Hybrid vs OpenFold3 | 189 → 189 | 120 → 134 | **pure generation: +7.4 pp** on an identical denominator |
| Hybrid vs Protenix | 169 → 189 | 120 → 134 | **pure gate**: conditional flat at 71.0 → 70.9 % |

The identical 189 is not a coincidence we noticed afterwards — the near-nesting of the two admissible sets was measured
beforehand and predicted it. That is what makes the +14 compounds readable as generation rather than as gate coverage.

> **Why this matters more than the points.** Our Protenix entry scored **60.0 %, exactly tying the entry it replaced**.
> Read naively, a flat board score says the new engine did nothing. Decomposed, it says conditional accuracy rose **63.5 →
> 71.0 %** and was cancelled exactly by a 20-compound gate loss — which is why merging the two was worth +7 pp and was
> predicted in writing beforehand (60.9 % forecast against 60.8 % delivered). **A flat score is not a null result until you
> have decomposed it.**

---

## 4. Stereochemistry: deterministic, and repairable

Sixteen compounds were blocked by one thing: the engine built the mirror image of the specified stereocentre. This is the
only place in the 2026-12-04 pipeline where a pose is not raw engine output. **[2026-12-15]** The final entry has further
constructed poses (§ "Later work" in [PIPELINE.md](PIPELINE.md)): one more stereochemistry rebuild, nine poses corrected
against public crystal analogues, and the arbitration swaps, which are raw poses of the other engine.

### It is not sampling noise

Across all 84 chiral compounds and every sample of both engines, handedness is **near-deterministic: 44 compounds always
wrong, 26 always right, 13 mixed.** An engine commits to a hand. So *more sampling cannot fix chirality*, and neither can
swapping poses within a pool — both ideas die on this measurement, which cost one pass over data we already had.

Usefully, **the engines are decorrelated**: OpenFold3 produces the correct hand for 61 % of the compounds Protenix gets
wrong. That is a large part of why the merge in §3 gained what it did.

> **We checked the checker before believing it.** Two independent engines agreeing on an inverted centre for 20 of 20
> compounds is better explained by a broken test than by two models making the same error. So we read CIP labels **straight
> off the 3D coordinates**, bypassing PoseBusters entirely (`RemoveAllHs`, `AssignStereochemistryFrom3D`,
> `FindMolChiralCenters(useLegacyImplementation=False)`). The poses really are inverted. The legacy RDKit implementation
> labels 1 of 3 centres on these molecules and would have hidden it.

### The rebuild

A stereocentre inverts when the carbon passes through the plane of its three heavy substituents. The substituents stay
where the engine put them, so **the binding mode is preserved and only the hand changes**. We embed the reference SMILES
with all heavy atoms constrained to the engine's coordinates, then restrained-minimise, then verify CIP *after*
minimisation — stiff restraints can pull a centre back through itself, which happened and is why the ladder softens.

Fifteen of sixteen rebuilt. Checks applied before anything was shipped.

| Check | Result |
|---|---:|
| Rebuilt with correct stereochemistry | 15 / 16 |
| Heavy-atom RMSD to the engine pose | 0.11 – 0.50 Å |
| Out-of-plane height at the rebuilt centre | 0.40 – 0.47 Å |
| Full 22-check PoseBusters after rebuild | 15 / 15 |
| Never shipped with more protein clash than the source | enforced |

The out-of-plane height matters: an ideal sp3 centre sits near 0.5 Å above its substituent plane, so a near-zero height
would mean we had flattened the carbon rather than inverted it. The one failure, `blind_challenge_186`, is a **quaternary**
centre in a ring — it has no hydrogen to move to the far side, so no clash-free candidate exists. **[2026-12-15]** A later
anchored rebuild produced an admissible pose for 186 (PoseBusters 200/200) that did not score; it is in the final archive.

> **Result: constructed poses scored better than generated ones.** The archive shipped 15 rebuilt poses and **385
> byte-identical files** from an already-scored entry, so the board could only move through the repairs. PoseBusters went
> **189 → 199 (+10)** and successes **134 → 143 (+9)**: ten repairs fell in the scored 200 and **nine of ten scored, 90 %**,
> against our own engines' 71.9 %.
>
> Four outcome bands were registered before upload, including one in which the repairs would gate but not score. That band
> would have meant the engines had the whole binding mode wrong rather than just the hand. It did not fire.

---

## 5. Selection and the site gate

One pose per compound, in a fixed order: **site bound first, then PoseBusters, then rank among survivors.** The order is
load-bearing and the rank step is worth nothing.

> **A reference-free bound on the site, reusable by anyone.** For a serine protease the catalytic triad is positioned by the
> enzyme, not the ligand, so `d_cat` — ligand centroid to catalytic Ser OG — is computable from one's own output. A centroid
> cannot move further than the atoms defining it, so if BiSyRMSD < 1.5 Å then `|d_cat_pred − d_cat_ref| < 1.5 + s`. We
> measured the superposition slack *s* rather than assuming it (≤ 0.64 Å over 149 predictions), and across 150 public holo
> complexes `d_cat` spans 3.97–9.69 Å. **Anything beyond 11.83 Å cannot score.** Locate the serine by the `GTSGSP` motif,
> never by residue number: numbering across public depositions of this target varies by up to six.

> **Why the site gate runs before the physics gate.** On our Boltz-2 entry, ten ligands sat 18.8–23.0 Å off-site — and *our
> own PoseBusters-preferring selection had put them there.* Among those pools, **16 of 16 in-site samples fail
> `minimum_distance_to_protein` while 10 of 10 off-site poses pass it**: a ligand 22 Å away has nothing to clash with. The
> clash check is predictive inside the pocket and *anti*-predictive outside it. Any pipeline that filters a pool on physical
> plausibility without first constraining the site is exposed to this inversion.
>
> On the engines we now run, the gate finds nothing to remove — both place every compound on-site unprompted. **Size every
> gate against the engine you actually run**; a repair's value does not transfer across generators. We keep the pass because
> it is exactly the check that would catch a regression.

### Ranking is where we have never found anything

Four selector families have now been tested against an explicit ablation, and all four are closed:

| Family | Design | Result |
|---|---|---|
| Engine confidence | 4 rules over 4000 poses, exact random expectation | **Worse than chance**, z = −3.77 |
| Within-pool medoid | Pre-registered bar from the null, two arms pooled | +3.00, **z = +0.94** |
| Third engine as tie-breaker | Boltz-2 over 44 cross-engine disagreements | **7 vs 8**; lands with neither in 29 / 44 |
| Physics rescoring | smina/vinardo over 745 real poses with references | **z = +2.54 ungated, +0.22 gated** |

The last one is the instructive failure. Rescoring genuinely beats a random pick — the *anti*-selector, which deliberately
takes the worst-scoring pose, falls well below random, so the signal is real. But our selection is gate-first, so the
selector only ever sees pb22 survivors inside the site bound, and **on that set it captures 5 % of the oracle gap**. The
entire advantage was clash and site detection that the gate already performs. **A selector must be tested inside the gate it
will run behind.**

> **And the ceiling on all of this is computable without references.** Cluster a compound's samples by ligand RMSD after
> protein superposition. At a 3.0 Å single-linkage threshold the clusters are **mutually exclusive answers**, because two
> poses more than 3.0 Å apart cannot both lie within 1.5 Å of the same truth. On our pools, **81.5 % of compounds are a
> single cluster** — the compound scores whichever pose we ship, or fails whichever we ship. Perfect selection is worth about
> +9 pp, and no rule we have built reaches any of it.
>
> One consequence for anyone with a GPU budget: if your pools are this degenerate, **extra samples are not buying you
> candidates.**

---

## 6. Refinement, and a warning about how it is usually validated

Our misses are ordinary near misses, not gross failures, so local refinement looks like the obvious lever. We measured it.
It is net negative, and the standard validation says the opposite by a factor of five.

The same minimiser (smina/vinardo), the same metric, two different test sets. The middle column is how refinement is
normally validated.

| Starting pose | perturbed crystal ligand | real co-folded pose |
|---|---:|---:|
| n | 290 | 745 |
| Already a hit, kept | 87 % | 93 % |
| **Near miss rescued** | **60 %** | **12 %** |
| Far miss rescued | 22 % | 0 % (1 of 528) |
| Net hits | +47 | −3 |

The perturbation result is not an artefact of drift: against a **random-direction ablation** — move each pose the distance
the minimiser moved it, but in a random direction — it wins by +109 hits. The direction is genuinely informative. It is
simply informative about the wrong error distribution.

> **A synthetic perturbation is not a model of real model error.** A displaced crystal pose has correct internal geometry and
> is wrong only by a rigid move, so its basin is still there to fall into. A co-folded pose 2 Å off is wrong in conformation
> *and* orientation at once, and no local minimiser undoes that. **Validate a corrector on the error distribution it will
> actually meet — a perturbation you generated is an error distribution you invented.**

> **The mechanism, isolated by swapping only the receptor.** Same poses, same minimiser, same metric: in its own co-folded
> pocket a pose moves **0.72 Å**; in the matched *crystal* pocket, 0.91 Å; and near-miss rescue is **12 % either way**. A
> co-folding model relaxes the protein around the ligand it placed, so **the wrong pose is a local minimum of its own pocket**
> and refinement has nothing to pull against. This should be the prior for refining any co-folded complex.

And the arithmetic is structural rather than a tuning problem. We carry **143 hits against 56 misses**, so a 7 % damage rate
costs ten compounds and must be repaid by rescuing 18 % of all misses. Projected onto our submission: **−6 to −8
compounds** with the co-folded receptor, and still −3 to −4 with a matched crystal receptor we could never have for a
blinded compound. **For a corrector, size the damage first** — rescue rate is the number people quote, but `n_good ×
damage_rate` is the number that decides it, and it grows with how good the system already is.

> **Instrument check, run before any of the above was read.** Our pocket-superposed, symmetry-corrected RMSD reproduces
> OpenStructure's BiSyRMSD at **r = 0.9997**, median difference 0.000 Å, and the **same hit/miss verdict on 738 of 740
> poses**. Use `CalcRMS`, not `GetBestRMS`: the latter superposes the ligand and would hide the very error being measured.

---

## 7. Limitations, and four corrections to our own claims

- **No local accuracy forecast is possible.** Every held-out set we own lies inside these engines' training windows, so a
  benchmark that is "held out" for one model is void for a newer one. Scores here were learned from the board, not
  predicted — except where a prediction is explicitly registered, as in §4.
- **One compound ships inadmissible** (2026-12-04), the quaternary stereocentre of §4. The gate is otherwise exhausted at
  199/200. **[2026-12-15]** The final entry is 200/200 by PoseBusters.
- **Code.** *[2026-12-04: "Code is not currently public. Standalone Python over openly licensed components; no proprietary
  data, all weights open. Happy to share specific scripts on request."]* **[2026-12-15]** The code, the tables, the
  pre-registered decision documents and the final archive are public in this repository.

> **Correction 1 — the four Successes columns are nested.** Across 76 rows, with `PoseBusters Successes` spanning 4 to 200,
> there is not one violation of `Successes ⊆ BiSyRMSD Successes ⊆ PoseBusters Successes`. Zero violations in 76 tries says
> the containment is structural: **a pose that fails the backend's PoseBusters cannot be counted a success at any RMSD.**
> When our own row showed `Successes` equal to `BiSyRMSD Successes`, equal cardinality on nested sets meant the sets were
> equal — so PoseBusters was not binding on that entry, and **we retracted our own estimate that chirality repair was worth
> ~2.7 pp there.** It later became worth +4.5 pp on an entry where the gate *did* bind (§4). The rule: *a gate is worth
> something only if it removes a compound that would otherwise have scored.*

> **Correction 2 — how to read a leaderboard row.** The `std` columns are **standard errors**, and the means are
> **mixtures**: a compound that does not score enters as lDDT-LP 0, lDDT-PLI 0 and a BiSyRMSD **penalty of about 20 Å**, not
> zero. Decode with `conditional = (mean × 200 − 20 × failures) / PoseBusters Successes`, which reproduces a leader's figures
> exactly where it has no failures.
>
> Second error, which cost real time: we treated an interim rank-1 entry as a vanilla AlphaFold 3 baseline at 81.2 % and
> used that phantom bar to rule out both OpenBind-0 and template transplant as below-baseline. It was a *participant's*
> entry, on a board with **400** compounds rather than 200. The real `baseline-AlphaFold3` is 47.5 %. **A bare count carried
> across two boards with different denominators is silently invalid**, and that single misread row is upstream of several
> months of wrong decisions.

> **Correction 3 — we published a wrong miss profile, and killed a lever with it.** Having established the decoding above,
> we then computed a "mean error of the misses" from the *raw* board mean — penalties and all — and concluded our failures
> averaged 5.6–7.3 Å against rank 1's ~2.7 Å, i.e. that the leaders fail narrowly while we fail grossly. On that basis we
> declared refinement and most of selection dead.
>
> **It was wrong.** Stripping the penalties and comparing the mean over *admissible* poses — which needs no assumption at all
> — gives **1.639 Å for us against 1.168 Å for rank 1**. We are modestly worse per pose, not grossly wrong, and **the
> leaders' edge is the number of misses (38 against our 56), not their size.**
>
> The failure was not using an unfamiliar column. It was **contradicting a decoding we had already derived and published in
> this very report**. Correct conclusions were reached afterwards for refinement (§6) by measurement rather than by
> arithmetic on a column.

> **Correction 4 — a pilot that reversed, and the rule that followed.** A 40-query pilot showed Boltz-1 beating Boltz-2 by
> +17.5 pp. The pre-registered replication at n = 109 gave **−1.8 pp, p = 0.8601.** The pilot was noise. Since then we
> compute power *before* choosing n, and we report pre-registered misses as misses — including, in this document, a
> replication of the §5 selector that failed on an independent arm (z = +0.97 against a declared bar of z > 2).

### Where the remaining gap is

Rank 1 is at 162/200 against our 143, and the top entries all run PoseBusters 200/200, so the gap is pose accuracy alone.
Our levers are now closed by measurement: the **gate** is spent at 199/200, **refinement** is negative (§6), **selection** is
at random inside the gate (§5), and therefore a **larger pool cannot help either** — extra candidates pay only through the
gate or a selector. What remains is a generator with higher unconditional accuracy, which is a model problem rather than a
pipeline one. Since this revision we have tried the three cheapest routes to one — templates, pocket conditioning and engine
routing — and closed all three by measurement (§9).

---

## 8. Reproducibility

Software and hardware. All model weights are openly licensed; no proprietary data was used.

| Component | Version |
|---|---|
| OpenFold3 / weights | 0.5.1 / `of3-ob-2025-06-30-174k` |
| Protenix | open release, CUDA 12.6 build |
| RDKit | 2026.09.2 |
| PoseBusters | 0.6.5 |
| smina | 2020.12.10 (refinement study only) |
| OpenStructure | 2.12.0, scoring, under WSL2 |
| GPU / OS | RTX 4060 Laptop 8 GB / Windows 11 + WSL2 |

**[2026-12-15]** Exact versions of both engines, the checkpoint names, the MSA files and the invocation are in
[environment/ENGINES.md](../environment/ENGINES.md) and [inputs/](../inputs/).

### Practical notes for anyone reproducing this on one consumer GPU

- **Count the outputs.** OpenFold3 and Boltz both skip failing queries and **exit zero**. Assert the file count and the seed
  directory per chunk; several silent failures were caught only this way.
- **MSA files are matched by file stem**, not argument order. A mis-stemmed file is ignored without a warning.
- **`--num-model-seeds` randomises the seed** rather than taking it from the config; assert the seed directory name in the
  output.
- **Quote SMILES in YAML** or round-trip them. A leading `[`, as in `[H]/N=C...`, parses as a flow sequence and the query is
  dropped while the engine reports zero failures.
- **Verify residue identity, never residue number**, and pair chains across constructs by *sequence offset*: predictions
  renumbered from 1 made a number-based pocket fit reject 745 of 745 poses.
- **Use `RemoveAllHs`, not `RemoveHs`**, before `AssignBondOrdersFromTemplate`, and
  `FindMolChiralCenters(useLegacyImplementation=False)` when counting stereocentres.
- **Read PoseBusters' full report by column, not by its verdict field**, and exclude the identity checks deliberately rather
  than by substring luck.

---

## 9. Three arms closed after the 71.5 % entry

With the gate spent, refinement negative and selection at random, anything further has to raise unconditional accuracy.
These are the three cheapest ways to try, all run after the entry above was scored. All three are negative, and the first is
the one we would most like others to check.

### 9.1 Templates: a maximum over samples depends on variance, not on quality

Templates had been tested once, on a different engine, at 40 queries. We ran them properly: OpenFold3 over all 400
compounds, 10 samples, seed 42, the same MSAs and the same gate-and-select rule — the **only** difference being an
analogue-matched holo template per protein chain, verified identical at the level of the query files, the model config and
the seed.

Templates off against on, same 400 compounds, same engine, one knob. "Admissible" is the quantity the submission actually
keys on: does at least one of the ten samples clear the gate.

| Quantity | off | on | paired test |
|---|---:|---:|---|
| On-site (`d_cat`), per sample | 100.0 % | 100.0 % | — |
| PoseBusters 22, per sample | 82.3 % | 81.2 % | 93 vs 88, p = 0.77 |
| **Admissible, per compound** | **383 / 400** | **374 / 400** | **9 broke, 0 fixed, p = 0.0039** |

Read as two marginals, 383 against 374 looks like noise. Read **paired**, it is 9 – 0 and exact McNemar gives p = 0.0039.
Meanwhile the per-sample figure did not move at all. Those two facts are only consistent in one way.

> **Correction — both numbers in that table are plausibility, not accuracy.** An earlier revision of this section called the
> per-sample figure "pose quality". **It is not.** Both columns are PoseBusters 22 pass rates, and pb22 is a
> *physical-plausibility* gate — bond lengths, clashes, chirality. It says nothing about whether a pose is in the right
> place.
>
> So what templates were shown to do is narrower than we first wrote: they left per-sample **plausibility** unchanged while
> cutting per-compound **admissibility** 9 – 0. **Accuracy was never measured here, and could not be** — the 400 are
> blinded and our held-out set reads 7 % against 60.0 % on them (§9.3), so no local instrument exists for it. Templates are
> **unmeasured on accuracy, not null.**
>
> One further caveat on generalising this arm: it ran on OpenFold3 under OpenBind-0 weights, which are *fine-tuned on this
> target*, so a holo template of it carries little the model does not already encode. A general-PDB model is a different case
> and the null should not be assumed to transfer.

> **The mechanism: a 5× collapse in variance, not a drop in quality.** Measuring how far apart two samples of the *same* run
> sit, templates-off against templates-on: NS2B Cα **2.724 → 0.541 Å**, NS3 Cα 2.663 → 0.529 Å, ligand 0.837 → 0.570 Å. The
> receptor was already 0.69 Å from crystal truth without templates, so **templates made it consistent rather than
> accurate.**
>
> Admissibility is a **maximum over the ten samples**, so it is a function of pool *variance*. Per compound the arithmetic is
> visible: seven of the nine compounds that broke had been failing `tetrahedral_chirality` in eight or nine samples out of
> ten, so one rare correct draw was carrying them, and the collapse cancels that draw. **70 of the 95 newly failing checks
> are chirality.** Those ten samples were buying lottery tickets on handedness, not exploring poses.

> **Three rules we would now apply to any max-over-samples statistic.**
>
> **Report the maximum and the per-item statistic separately.** One moved significantly and the other did not move at all;
> quoting either alone misdescribes the arm — and name what each one measures, which is where we first went wrong.
>
> **Test the maximum paired.** Two marginals hid a p = 0.0039 effect completely.
>
> **Never patch out a treatment's cost.** A deterministic chirality rebuild would have recovered most of the nine — and would
> have made the comparison two knobs instead of one, against a comparator that predates it. The cost was left in and quoted
> as a handicap.

> **Proving the feature reached the model, and two corrections to our own pilot.** Before interpreting a null: 150 template
> cache entries written, 148 log lines selecting a chain at sequence identity 0.988–1.000 and coverage 1.000, and zero
> failures with failure logging enabled. A progress bar and a zero exit code are not evidence.
>
> **Correction.** Our own pilot headline, "templates move the ligand 1.21 Å", overstates by 2.5×: the paired median over all
> 400 is **0.476 Å**. And a 60-compound prefix read 0.277 Å — prefixes of a sorted set are not samples of it.
>
> **Correction.** We nearly read a paired quantity as a null. Samples at the same index in the two arms share a diffusion
> noise draw — same-index 0.277 Å against cross-index 0.587 Å, a factor of 2.11 on 60 of 60 compounds — so the paired
> across-arm figure already has that noise removed and *should* sit below the within-run spread. **Test pairing before
> reading any cross-arm delta**; the receptor channel, at only 1.10×, stays confounded and we do not quote it.

### 9.2 Pocket conditioning: check the checkpoint, not the code

Protenix implements pocket, atom-contact, token-contact and substructure constraints; the arm looked live from the source.
It is not. Our production checkpoint holds **4174 tensors and zero** whose names contain `constraint`, `pocket`, `contact` or
`substructure`, and its only embedders are the input and template embedders. **The weights the input would feed do not
exist**, so no constraint can reach the model.

> **A feature in the code says nothing about the checkpoint.** Constraints ship in a *separate* release, one generation
> older, with no build matching our production weights. Using them would mean changing the base model as well as the
> feature — two knobs, against a comparator built with the other base. The probe that establishes this is three lines against
> the state dict and costs minutes; the arm it replaced was a GPU-day and a submission slot.
>
> We also did not accept the first zero. A count of none can be a wrong dictionary level as easily as a real absence, so the
> probe was re-run printing real parameter names and the full embedder inventory. **Only then is an absence evidence.**

**[2026-12-15]** The separate constraint release (`protenix_base_constraint_v0.5.0`) was later run on a 150-structure
held-out benchmark and, in a blinded group test, on the compounds the crystal instrument condemns. The wiring check passed
and the filed swap rule fired on nothing, so no payload was built. See [PIPELINE.md](PIPELINE.md), "Later work".

### 9.3 Engine routing, and why a third engine inherits the same wall

The merge of §3 takes the Protenix pose wherever it is admissible, which is 343 of 400 compounds, and never consults the
other engine there. If the two engines are right about different compounds, a router would pay. We sized that prize
reference-free, with the clustering bound of §5: two poses more than 3.0 Å apart cannot both lie within 1.5 Å of the same
truth.

Median agreement between the two engines on those compounds is **0.73 Å**, and only **44 of 338 (13.0 %)** are more than
3.0 Å apart. So **44 compounds is the entire routable prize** — about +3.75 pp for a perfect router — and two things stand
between us and any of it.

> **No labelled set exists on which a router could be validated.** The 400 are blinded, and every held-out set we own lies
> inside these engines' training windows, so it cannot rank them (§8). That is structural, not a gap in our data, and **it
> applies identically to adding a third engine**: a new generator pays only through the gate, which is full at 199/200, or
> through a selector, which is at random. A generator that is merely *different* cannot pay.
>
> And the direction points the wrong way. Decoding the already-scored rows through `score = admissible × conditional`, on the
> compounds *both* engines gate, Protenix runs **70.0 %** against OpenFold3's **62.0 %** (+8.0 pp, standard error 5.1) —
> consistent with the 71.0 % and 63.5 % computed independently in §2. Protenix-first is already the better default.

> **A note on reading this board at all.** The leaderboard renders a top 12 and its search box does not filter, so most rows
> are invisible on the page. It publishes the whole table through its own API — `gradio_client` against
> `api_name="/partial_1"` returns every row and column. Anyone using the board as an instrument, as §3 and §7 do, should read
> it there rather than from the rendered page.

---

*Method report for the submission under alias **local-cofold**, OpenBind Blind Challenge 1, Structure Track. First prepared
30 November 2026 for a 22.5 % entry and revised at each scored submission since; this revision covers the 71.5 % entry of 3
December 2026, with §9 added on 4 December for three arms closed after it. Earlier versions are described here too, because
the retractions between them are the most transferable part of this work.*
