# Prediction: is the chirality error sampling noise or systematic?

**Written 2026-11-24, before reading `cofold_pool_posebusters.csv`.**

⚠️ Honesty caveat, stated because it weakens this: `pb_pool.py` was **already
running** when this was written, so the data may exist on disk. It had not been
read, and no number from it informed anything below. This is weaker than a true
pre-registration — where the data does not yet exist — and is recorded as such.

## The observation that prompts it

On the submitted pose (`model_0`), PoseBusters' `tetrahedral_chirality` check
fails for **42 of the 84** blinded compounds that have at least one
stereocentre. That is **50.0 %**. Of the 74 compounds with exactly one
stereocentre, 37 fail — again exactly 50 %.

All 400 blinded SMILES fully specify their stereochemistry (0 undefined
centres, checked), so this is not an artefact of an ambiguous input or of the
ETKDG reference conformer. Boltz-2 is given the chirality and discards it.

## The two hypotheses

**H-noise.** Each diffusion sample independently coin-flips each stereocentre.
Then for a one-centre compound the chance that *no* sample out of 5 is correct
is 0.5^5 = 3.1 %, so **~97 % of the 84 should have at least one sample with
correct chirality**, i.e. about **2-3 compounds with none correct**.

**H-systematic.** The misassignment is a property of the compound and the
network, not of the sample — every sample makes the same call. Then the
compounds that fail at rank 0 fail at every rank, and **~42 of the 84 will have
no correct sample**.

## Decision rule, fixed now

Count `n_none` = compounds with >= 1 stereocentre for which no sample out of 5
has correct tetrahedral chirality.

| `n_none` | reading |
|---|---|
| <= 10 | **H-noise.** Pool selection alone recovers most of the 10.5 pp. |
| >= 30 | **H-systematic.** Sampling cannot fix it; it needs a chirality-aware repair or rejection step. |
| 11-29 | mixed; report as mixed and do not force it into either box. |

The 10/30 boundaries are set from the two point predictions (2-3 and 42) with
wide margins, not tuned.

## What does NOT follow either way

Correct chirality is necessary, not sufficient — it is 1 of 22 checks, and
BiSyRMSD and lDDT-PLI remain unmeasurable on blinded compounds. Nothing here
estimates the submission's success rate.
