# PLAN — the pre-processing / input-representation arm

Written 2026-12-05 at the user's request, as a plan only. **Nothing here has been
run beyond the two scoping checks in §0, which are already done.**

Framing accepted: with the data fixed, the two levers are **the data as we
present it** and **the method**. Pre-processing is the data lever, and it is
legitimate — the challenge fixes the SMILES, not the features we derive from it.

---

## §0 — Two ideas are already dead, measured before planning around them

⛔⛔ **CCD-code substitution is impossible for this target.** Of the 400 blinded
compounds, **0 reach Tanimoto 0.90** to any ligand in our 193-crystal template
library (max is below 0.90; `tanimoto >= 0.999` → 0, `>= 0.95` → 0). These
molecules are not in the Chemical Component Dictionary, because they are a competing team
compounds from an unpublished campaign — so there is no CCD code to substitute
and no idealised CCD conformer to look up. ⭐ This also rules out the stronger
version of the idea: **no compound's answer is sitting in the PDB.**

⛔⛤ **Stereochemistry is not under-specified, so it cannot be "completed".**
84 of 400 compounds carry at least one stereocentre and **0 have an undefined
one** (`FindMolChiralCenters(includeUnassigned=True, useLegacyImplementation=False)`);
0 have undefined double-bond geometry. So our measured stereo problem — engines
at **50 % on handedness, deterministic per compound** — is the model failing to
honour stereochemistry it was *given*, not ambiguity we can resolve upstream.
A pre-processing fix cannot work by adding missing information.

⭐ Both checks cost one command. Keep that order: **scope the mechanism before
planning the experiment.**

---

## §0b — Correcting the premise: there is no learning in this pipeline

"Is it the learning that can be optimised?" — **nothing here is trained.** Every
result is pure inference from public checkpoints:

| engine | checkpoint | role |
|---|---|---|
| `of3-ob` (OpenFold3 / OpenBind-0) | `of3-ob-2025-06-30-174k` | scored 60.0 % standalone |
| `Protenix-2025` | `protenix_base_20250630_v1.0.0` | the current pose source |
| Boltz-1 / Boltz-2 | public | benchmarked, not shipped |

⛔ **Fine-tuning is not on the table.** An 8 GB RTX 4060 cannot train an
AF3-scale model, and the only plausible training set we hold is the 193-crystal
template library — far too small, and it is also our evaluation evidence, so
training on it would destroy the one external instrument we own. So the real
levers are exactly three: **input representation (this plan)**, sampling and
selection (largely closed), and post-processing (stereo rebuild, transplants).

---

## §1 — What the misses actually look like, which should drive targeting

From the live board row, decomposed (`PB = 200`, so no penalty terms):

| | count of 200 |
|---|---|
| `Successes` = `BiSyRMSD Successes` | **143** |
| `LDDT-PLI Successes` | 154 |
| pass PLI but **fail** BiSyRMSD (near-misses) | **11** |
| fail PLI (and therefore BiSyRMSD) | **46** |

⭐⭐ **That split is the most actionable number in the project and it was sitting
unused.** Successes equal BiSyRMSD successes exactly, so PLI passers are a
superset: **11 compounds have essentially correct contacts and still miss the
1.5 Å distance gate**, while 46 are genuinely in the wrong place or pose.

⭐⭐ Cross-check against the crystal instrument: only **38 of 300** measurable
compounds disagree with their crystal core by ≥ 3 Å. So **most misses put the
shared scaffold roughly right and still fail** — which points at substituent
placement and small whole-ligand offsets, *not* at gross mislocation. That is
the regime where a better input conformer could plausibly matter, and it is also
the regime where 1.5 Å is brutal.

⛔ Caveat: the 400 → 200 mapping is unknown (we do not know which compounds are
scored), so these counts cannot be attributed to named compounds. Treat them as
a population profile, never as a target list.

---

## §2 — The surviving hypotheses, in priority order

### H1 — The reference conformer changes the output pose *(primary)*
AF3-family engines featurise the ligand with a **reference conformer** (`ref_pos`
and friends) generated internally by RDKit ETKDG. We never chose it. Hypothesis:
supplying a better reference — energy-minimised, correct-stereo, or a
pocket-plausible conformer — shifts the sampled poses.

**Mechanistic reason to care:** memory records that these engines pick a *fixed*
handedness per compound and that sampling cannot move it. A fixed choice implies
a deterministic input feature is driving it, and `ref_pos` is the obvious
candidate. If true, H1 attacks the same defect the stereo rebuild patches
post hoc — at the source, where it would also fix the pose rather than just the
chirality label.

### H2 — Tautomer and protonation state *(secondary)*
We feed the SMILES exactly as given. The bound form may be a different tautomer
or ionisation state, which changes bond orders, aromaticity, formal charges and
hence the whole atom featurisation — a much larger input change than a conformer
swap. Testable on CPU by enumeration; the engines accept the altered SMILES
directly.

### H3 — The receptor side *(mostly closed, listed so it is not re-opened)*
⛔ Pocket conditioning fixed 10/10 off-site poses on Boltz-2 but is **inert on
`of3-ob`**, and Protenix constraints need a `v0.5.0` checkpoint we do not have
(ours holds 0 of 4174 constraint tensors). ⛔ Protenix templates return **0
hits** for this target through the anti-leakage duplicate guard. Do not re-spend
here without a new mechanism.

---

## §3 — The pre-flight gate: prove the INPUT changes before buying GPU

⭐⭐⭐ **This is the step that makes the plan cheap, and the one most likely to
kill it for free.** Before any 400-compound run:

1. **Find the interface.** Determine, per engine, whether a caller-supplied
   conformer can reach the featuriser at all — Boltz accepts CCD codes and (in
   some versions) a file-based molecule; Protenix and `of3` take SMILES or CCD.
   ⛔ If no engine exposes the reference conformer for a non-CCD ligand, **H1 is
   dead at zero cost** and only H2 survives.
2. **Diff the input tensors.** For ~10 compounds, build the feature dict under
   (a) default ETKDG, (b) a minimised conformer, (c) an altered tautomer, and
   compare the actual arrays. ⛔ **If the tensors are identical, the arm is dead
   — no output test needed.** This is exactly how Protenix templates were closed
   for zero GPU-hours: probe the feature, then decide.
3. **Only if the tensors differ materially**, run one 10-sample pilot on ~20
   compounds and check the poses move at all (`pose_spread.py`). A change that
   does not move poses cannot change the score.

---

## §4 — How to check whether the plan would work, honestly

⛔⛔ **The biggest risk is not that the effect is absent — it is that the effect
is real and too small for any instrument we own to confirm.** That must be
settled before spending, not after.

**The instrument:** the held-out pose-accuracy benchmark with ground truth
(Boltz-2 reads ~21–22 % / ~30 % over three concordant measurements).

**Its measured resolution:** on the pre-registered 109, a **−1.8 pp** difference
came back at **p = 0.8601**. So this benchmark resolves roughly **±8–10 pp**.
⛔ A typical input-representation tweak is a **1–3 pp** effect. **The benchmark
cannot see it.** Running it anyway and reading a null would prove nothing, which
is precisely the trap `sample-size-does-not-buy-resolution` names: compute power
**before** pre-registering an n.

⭐⭐⭐ **So the test must concentrate the effect, not dilute it.** Restrict the
evaluation to the compounds the intervention can actually change, where the
per-compound effect is large:

* H1 stereo-driven variant → only the **84** compounds with a stereocentre, and
  ideally only those where the engine's hand is currently wrong. A mechanism
  that flips handedness is a ~100 % per-compound effect on that subset, which a
  paired McNemar test can resolve at n in the dozens.
* H2 → only compounds with a genuinely distinct dominant tautomer at pH 7
  (enumerate first; this may be a handful).

**Pre-registration requirements, fixed before any run:**
1. Power calculation first, with the subset and n derived from the expected
   per-compound effect — not chosen for convenience.
2. ⛔ Paired, same-seed design is **not** reproducible on CUDA for these engines,
   so test one knob inside one run and compare distributions, never seed-matched
   pairs.
3. ⛔ The benchmark is **relative to one model**: a cutoff-filtered held-out set
   is invalid for a newer checkpoint. Re-derive the holdout for whichever engine
   is tested.
4. ⛔ State instrument, denominator and baseline on both sides of any delta.

**Secondary, non-circular read:** `crystal_core_check.py` on the 400 gives a
per-compound external direction test at zero GPU — valid here because the input
change is unrelated to the crystal, unlike the transplant arms where it is
circular by construction.

---

## §5 — Actionable steps

| # | step | cost | kills the arm if… |
|---|---|---|---|
| 1 | ✅ **done** — CCD-match and stereo-completeness scan | 1 command | *(already killed CCD substitution and stereo completion)* |
| 2 | Enumerate dominant tautomers/protonation states at pH 7 for all 400; count how many differ from the given SMILES | CPU, ~1 h | ~0 differ → H2 dead |
| 3 | Locate the reference-conformer interface in each engine's featuriser (read the code, no runs) | CPU, ~1 h | no interface → H1 dead |
| 4 | Diff input tensors across conformer/tautomer variants on ~10 compounds | CPU, ~1 h | tensors identical → arm dead, zero GPU |
| 5 | Power calculation + pre-registration on the **concentrated** subset | ~30 min | required n exceeds what we can run → do not run |
| 6 | 20-compound × 10-sample pilot; check poses move | ~1 h GPU | poses unchanged → arm dead |
| 7 | Full run on the pre-registered subset; read against ground truth | ~6 h GPU | — |
| 8 | Only if it wins: 400-compound run, gate, and a slot | ~6 h GPU + 1 slot | — |

**Steps 1–5 are ~3 h of CPU and no GPU, and any of 2/3/4/5 can close the arm
outright.** That is the whole point of the ordering.

---

## §6 — Honest prior

**Most likely outcome: the arm closes at step 3 or 4 for almost no cost.**
AF3-family models predict coordinates de novo and use the reference conformer
mainly for chemical identity and local geometry, so the published expectation
for a conformer swap is a small effect. Our own history agrees that input-side
changes to these engines disappoint: templates *cost* 9 compounds 9–0, and
pocket conditioning was inert on `of3-ob`.

⭐ The reason to spend the 3 CPU hours anyway is the **stereochemistry link**. A
fixed, deterministic wrong handedness is the signature of a deterministic input
feature, we have never looked at that feature, and the post-hoc patch for it was
worth **+4.5 pp** — the single largest method win in the project. If `ref_pos`
is what pins the hand, fixing it upstream is worth more than patching it
downstream, because it would correct the *pose* and not only the label.

⛔ And if step 4 shows the tensors are identical, that is a genuine result worth
recording: it would mean **no amount of ligand pre-processing can help**, which
closes the data lever entirely and says every remaining slot belongs to
generation and selection.

---

# RESULT, 2026-12-05: the arm is CLOSED. Zero GPU, ~1 hour of CPU.

Every hypothesis died, three of them in the *harmful* direction — the "fixes"
would have made things worse. Scripts: `input_form_scan.py`,
`refconf_stereo_probe.py`, plus engine source reads.

| hypothesis | verdict | evidence |
|---|---|---|
| CCD-code substitution | ⛔ impossible | 0 of 400 reach Tanimoto 0.90 to any CCD ligand |
| complete missing stereo | ⛔ nothing to fix | 84 of 400 have a centre, **0 undefined** |
| H1 — reference conformer pins the wrong hand | ⛔ **REFUTED** | **0 of 84** disagree, stable over 3 repeats |
| H2 — protonate amines for pH 7 | ⛔ **would be HARMFUL** | **0 of 190** CCD ligands are charged |
| H2 — canonical tautomer | ⛔ **would be HARMFUL** | strips stereo from **33** of 45 |

## The two mechanisms found by reading the engines (step 3) — both real, neither usable

⭐⭐ **Protenix derives chirality from the reference conformer, not the SMILES.**
`geometry_featurizer.py`, verbatim: *"Extract chiral-center dihedral signs from
the reference conformer… compute the dihedral angle sign w.r.t. the center
atom"*, with `assert mol.GetNumConformers() > 0`. And `json_parser.py` embeds
with a **bare `AllChem.EmbedMolecule(mol)`** — no ETKDG parameters — falling back
to `useRandomCoords=True`. That is a textbook path to a silently inverted centre,
and it would have explained our fixed, deterministic wrong handedness exactly.

⛔⛔ **It is not what is happening.** Reproducing that exact call on all 84
stereocentre-bearing compounds, reading stereo back off the 3D coordinates with
`AssignStereochemistryFrom3D` and modern CIP labelling: **0 mismatches, 3/3
repeats stable.** The embedding honours the SMILES. **The model is given the
correct hand and produces the wrong one** — a model defect, not an input defect,
so no pre-processing can reach it and the post-hoc stereo rebuild remains the
only lever. ⭐ A beautiful mechanism is not evidence; this one cost one CPU hour
to refute and would have cost days to "fix".

⭐ **Protenix accepts `FILE_` ligand input** (`mol`, `mol2`, `sdf`, `pdb`), so a
caller-supplied conformer *can* reach the featuriser. The interface exists — but
with the stereo mechanism refuted there is no longer a reason to use it.

## Why protonation would have hurt

332 of 400 compounds carry a neutral aliphatic amine and **none** are drawn as
ammonium, which at pH 7 is chemically wrong — a basic amine is >99 % protonated,
and this is a serine protease whose S1 pocket binds a basic group. `ref_charge`
**is** a real input feature in both engines (`GetFormalCharge`), so changing it
genuinely changes the tensors. The idea was sound.

⛔⛔ **But the training distribution is neutral.** Of the 190 real CCD ligands
from ZIKV crystal structures in our own library: **124 have a neutral amine, 0
have an ammonium**, and formal charge is 0 for 185 of 190. The PDB deposits these
ligands neutral, so that is what the engines learned on. **Our neutral input is
already in-distribution; protonating it would have been the anomaly.**

⭐⭐⭐ **The general rule: match the training distribution, not the chemistry.**
"More physically correct" and "better model input" are different objectives, and
when they conflict the model wins — it can only respond to what it was trained
on. Check the distribution before correcting the input toward reality.

## The tautomer landmine

Of 400 compounds, 351 have more than one tautomer and RDKit prefers a different
one for 45. ⛔⛤ But **33 of those 45 are RDKit *destroying a defined
stereocentre***, not expressing a tautomer preference (e.g. `019` 2 centres → 1;
`129`, `138` and 30 others 1 → 0). Only **12 of 400 (3 %)** are genuine tautomer
shifts with stereo intact.

So a one-line "standardise the tautomers" pre-processing step would have silently
stripped stereochemistry from **33 compounds** in a project where stereochemistry
is the single largest method win (+4.5 pp) and the engines are already at chance
on it. ⛔ **Never apply `TautomerEnumerator().Canonicalize()` without diffing
stereocentre counts before and after.**

## What this closes, and what it means for the remaining slots

⭐⭐⭐ **The data lever is closed.** The inputs we are given are already in the
form these models expect: correct stereo, in-distribution charges, a faithful
reference conformer, and no CCD shortcut available. There is no pre-processing
improvement left to find, which is the conclusion §6 pre-registered for a
step-3/4 null.

⛔ One live-looking mechanism deliberately **not** pursued: Boltz samples a
**random conformer** per sample when the molecule carries several
(`featurizerv2.py`: `conf_id = random.choice(conf_ids)`), so multiple input
conformers would inject pool variance — and variance is the binding constraint
([[max-over-samples-depends-on-variance]]). Rejected because (a) it is **Boltz**,
which scores 22.5 % and is not our engine, and (b) **Protenix has no such random
choice** — one conformer per ligand, so the lever does not exist on the engine we
ship. Supplying different conformers across runs would cost 10x GPU for the same
sample count with no mechanism behind it.

**So every remaining slot belongs to generation and selection.**
