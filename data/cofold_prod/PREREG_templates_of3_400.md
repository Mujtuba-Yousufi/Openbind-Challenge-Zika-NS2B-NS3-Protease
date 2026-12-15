# PREREG — pure template-on of3-ob archive vs the scored of3-ob standalone

Written **2026-12-04, before the templates-ON pb22 gate rate was known** and
before any archive was built. Bands are fixed here and read against the board,
not adjusted afterwards.

## Why this comparator and not the hybrid

The shipped 71.5 % entry is 358 Protenix + 42 of3-ob (Finding 160). Templates
touch only the of3-ob pool, and the hybrid rule prefers Protenix wherever
Protenix gates (343/400), so a hybrid-rule swap caps at **+3.5 pp against
±9.5 pp of board resolution** — unmeasurable, for the same structural reason
that closed the anchoring arm.

Finding 161 then closed the last possible mechanism: of3-ob is already
**100 % on-site** (4000/4000 on `d_cat`) and **95.8 % per-compound admissible**,
its 17 gate failures are exactly the 16 `neither` compounds the stereo rebuild
already fixed at 90 %, and board PoseBusters is **199/200**. Templates cannot
buy admissibility at all.

So the only readable version is **one knob on one engine over all 400**, against
an entry the board has ALREADY SCORED:

| | |
|---|---|
| comparator | of3-ob standalone, **120/200 = 60.0 %**, poses byte-identical on disk in `data/cofold_prod/submission_of3/` |
| treatment | the same 400 queries with `template_cif_paths` added, analogue-matched best-MCS raw RCSB depositions |
| knob verified | query sets differ in **that field only**; `model_config.json` byte-identical; same seed 42, same 10 samples, same MSAs |
| cost | the board reads ~60 % for the 12 h until the 71.5 % archive is restored. 12 days remain, well outside the 48 h no-experiments margin. |

## What is already measured (so the bands are not guesses)

- Templates **collapse the within-run receptor spread 5.0x** on both chains
  (2.7 Å -> 0.53 Å). This is the dominant effect.
- The ligand moves **0.476 Å** (paired median, n=400) against a 1.5 Å gate.
  Pairing was tested, not assumed: same-index is 2.11x closer than cross-index
  in 60/60 compounds.
- **The sign is unknown and no reference-free quantity can resolve it.** A
  0.476 Å shift carries a pose across the threshold in either direction.

Discordance proxy: ~28 % of compounds move more than 0.75 Å, giving
SD(delta-hat) = sqrt(0.28/200) = **3.7 pp**, so the board resolves about
**±7.5 pp at 2 SD** for this comparison.

## Bands, fixed now

| band | successes/200 | reading, declared in advance |
|---|---|---|
| **>= +8 pp** | **>= 136** | Templates materially help. The variance collapse is worth more than pool diversity, which is consistent with selection being closed. ACTION: rebuild the hybrid with template-on of3-ob **and re-test the Protenix preference rule across all 400** — that touches 400 compounds, not 42, and is the real prize. |
| +3 to +7 pp | 126-135 | Directionally positive but inside resolution. NOT actionable on its own; do not rebuild the hybrid on it. |
| -2 to +2 pp | 116-125 | Null. The collapse neither helps nor hurts. Close the template arm; keep the 71.5 % archive. |
| -3 to -7 pp | 106-115 | Directionally negative, inside resolution. Close the arm. |
| **<= -8 pp** | **<= 104** | Templates materially hurt: the collapsed consensus is worse than the diffuse pool's selected sample, i.e. the collapse lands on a wrong structure and takes all ten samples with it. Close the arm permanently; never apply templates to this target. |

⛔ Pre-committed, so it cannot be rationalised later: a result in the
**-2 to +7 pp** range closes this arm. It does not license "try more templates",
a different template-selection rule, or more samples — the resolution argument
(Finding 158) applies identically to any of those, and the gate route is shut.

## Submission hygiene

- Log md5 in `SUBMISSION_LOG.md` **before** sending.
- The user uploads manually. Include the Model Report Link, or the entry loses
  final-leaderboard eligibility.
- Restore `openbind_bc1_stereo.zip` (md5 `74799e17a23f905db2016bca02257a51`)
  12 h after, whatever the result.

---

## ⚠ Added AFTER the bands were fixed — the gate result changes whether to RUN this, not how to read it

The bands above are untouched. What follows arrived after them and bears on
whether the experiment is worth a slot at all.

**Templates cost 9 compounds of admissibility, 9–0, exact McNemar p = 0.0039**
(Finding 163), while per-sample pose quality did not move (sign test p = 0.7663).
7 of the 9 had been carried by a single rare right-handed sample; the 5x variance
collapse cancels that draw.

Two consequences:

1. ⛔ **The actionable question is already answered, for free.** **6 of the 9 are
   `of3_rescue` tier** — the very compounds of3-ob contributes to the hybrid.
   Under the hybrid rule of3-ob only ever contributes where it gates, so swapping
   template-on of3-ob into the hybrid would lose **6 of the 41 rescues and gain
   0**. Strictly worse, no board slot needed to know it.
2. ⚠ **The pure read is handicapped by an artefact we would never ship.** It
   carries a known ~-1.4 pp from those 9, and 70 of their 95 failing checks are
   `tetrahedral_chirality` — the thing the stereo rebuild fixes deterministically
   at 15/16 and 90 % scoring. So the pure archive conflates "templates perturb
   poses" (the question) with "templates lose the chirality lottery" (an artefact
   that is repairable). Repairing it here is a second knob against this
   comparator, so this archive cannot be the one that separates them.

⛔ **Recommendation changed: do NOT spend the slot on this archive.** Every
directional signal that can be read without references points negative, and the
one path that could still use a positive pose effect is a **templates + stereo
rebuild** build, which needs its own comparator and its own pre-registration.
The archive stays built and logged (md5 `5ac608f232cbb109060c58c9389b19d6`) so
the option remains open at zero further cost, and the 71.5 % entry stays live.

---

## Result, 2026-12-04/05: arm CLOSED, archive kept, never sent

Labelled here so the outcome is findable from the pre-registration itself; the
reasoning is in the addendum above and PLAN.md §8x (Findings 156–163).

**Verdict: the templates arm is closed and this archive was never submitted.**
Templates caused a **5× receptor variance collapse** (2.7 Å → 0.53 Å), which
cancelled the chirality "lottery tickets" the pool relied on: **9–0 admissibility
loss, p = 0.0039**, with flat per-sample quality (p = 0.77). Admissibility came
out at **374/400** against the scored `of3-ob` standalone's 383/400.

⭐⭐ The transferable result is `max-over-samples-depends-on-variance`: a change
can cost compounds 9–0 while the *per-sample* pass rate does not move at all,
because what the pool spends is its variance.

`openbind_bc1_of3tmpl.zip` stays on disk (md5
`5ac608f232cbb109060c58c9389b19d6`, 374/400 admissible) so the
templates + stereo-rebuild option remains open at zero further cost. ⛔ That
build needs **its own comparator and its own pre-registration** — do not read it
against these bands.
