# Pre-registration: `--use_potentials` on the 32 pb18-stuck compounds

Written **before the run was built or launched**, and before any potentials
output existed on disk. Timestamp is in git-less form: the run directory
`<WINHOME>/boltz_pot` did not exist when this file was written, which is
checkable from its creation time.

## What is being tested

32 of the 400 blinded compounds have **no** PoseBusters-18 passing pose
anywhere in their 5-sample template-free pool (Finding 32). Every one of their
160 samples fails **exactly one** check, `minimum_distance_to_protein`.
Intervention: re-run those 32 with Boltz-2's inference-time potentials
(`--use_potentials`), everything else identical -- same YAML inputs, same
cached MSA, same 5 diffusion samples, template-free.

## Why this is licensed at all

Non-negativity. A pose that fails a hard gate scores zero whatever its RMSD,
so replacing it cannot lose points. The other 368 compounds are **not**
touched. This is the same argument that licensed Rule A+.

## The measured gap (read before this file was written)

`stuck32_severity.csv`, 160/160 samples, no errors. The check is a ratio test:
it fails when the closest ligand-protein heavy-atom distance falls below
0.75 x the sum of the two vdW radii.

| | relative distance | closest approach |
|---|---|---|
| all 160 samples | min 0.484, median 0.687, max 0.748 | 1.573 - 2.498 A |
| per-compound best of 5 | min 0.635, median 0.718, max 0.748 | |

Best-of-5 banding: **24 of 32 marginal** (>= 0.70, i.e. within ~0.16 A of
passing at a typical sum-radii of 3.25 A), 8 moderate (0.60-0.70), **0 severe**
(< 0.60). Nothing here is interpenetrating; these are contact-distance
violations.

## The control arm already exists, so none needs to be run

A rescue could come from the potentials term **or** merely from drawing 5 more
samples. That confound is resolvable from data already on disk: across these
32 compounds, **0 of 160** template-free samples passed pb18. The one-sided 95
% upper bound on the per-sample pass probability is therefore p <= 0.01855, so
5 fresh template-free draws per compound would be expected to rescue

> 32 x (1 - (1 - 0.01855)^5) = **2.86 compounds at the 95 % bound, 0 at the
> point estimate.**

That is the null. A second no-potentials GPU arm would buy nothing this does
not already give, so it is not being run.

## Primary outcome and decision rule, fixed now

**n_rescued** = how many of the 32 gain at least one pb18-passing sample among
their 5 potentials samples.

| n_rescued | pre-declared reading |
|---|---|
| **>= 24** | potentials solve this failure class; a full-400 potentials rerun becomes worth pricing |
| **12 - 23** | partial. Bank the wins; the residual is a pose-*placement* problem, not a steric one |
| **4 - 11** | weak effect, above the sampling null but not a fix |
| **<= 3** | **null** -- indistinguishable from 5 extra draws. Potentials do not address this mode; the 32 need a different repair |

**Point prediction: n_rescued = 20** (62 %). Reasoning: 24 of 32 sit within
~0.16 A of the cutoff and the potentials term penalises exactly this quantity,
so most marginal cases should clear; the 8 moderate ones are a coin flip.

**Secondary (underpowered, declared as such):** does the severity band predict
rescue? Marginal (n = 24) rescue rate vs moderate (n = 8). Prediction:
marginal higher. **n = 8 cannot support a real test** -- with 8 compounds no
plausible effect reaches significance, so this is reported as a descriptive
split and will *not* be re-thresholded or promoted to a finding either way.
(Lesson from `sample-size-does-not-buy-resolution`.)

## Merge rule, fixed now

For each of the 32: among the 5 potentials samples, if any passes pb18, take
the highest-confidence pb18 passer, preferring one that also passes pb22
(identical to RULE A+). If none passes, **keep the currently shipped pose**.
The other 368 submission files are byte-untouched, asserted.

Confidence scores from the potentials run are compared only *within* a
compound's own 5 new samples, never against the template-free run's numbers.

## What this cannot establish

Nothing about accuracy. BiSyRMSD and lDDT-PLI stay unmeasurable on blinded
compounds, so a rescued pose may be sterically clean and still in the wrong
place. Potentials could also move a pose wholesale rather than nudging it,
which would make it clean and *worse*; that is undetectable here. The
non-negativity argument is what makes it acceptable anyway: the pose being
replaced scores zero.
