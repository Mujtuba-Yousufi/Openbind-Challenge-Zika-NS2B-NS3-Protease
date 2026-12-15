# PREREG — rebuilding `blind_challenge_186`, the last certain zero

Written 2026-12-04, **before** the full pass-3 result is known.

⚠️ **Not fully blind, and saying so.** A 38-conformer pilot of
`scripts/stereo_rebuild3.py` has already run: the `arm` anchor produced one
gate-passing pose (anchor RMSD 0.382 Å, all-heavy 3.516 Å, 0 clashes, k = 1.0),
while `core` and `all` produced none. The full run raises the conformer pool to
2500 and the candidate depth to 800. So this document fixes the **decision
rule**, not a prediction of whether a pose exists.

## What is being fixed, and why it is the last one

`blind_challenge_186` is the single PoseBusters failure in our 199/200 board
row, so it sits in the **scored 200**, and it is the one compound of 400 that
ships inadmissible. Its defect is `tetrahedral_chirality`: the shipped pose
reads **R**, the reference SMILES is **S**. Source clashes are **0** — the
pose is otherwise clean.

It is the one compound the 15/16 umbrella-flip rebuild could not touch. The
centre is **quaternary and in a ring** (idx 4, degree 4, no hydrogen), so there
is no hydrogen to send through the substituent plane. Inversion means genuinely
exchanging the two exocyclic arms:

| fragment | atoms | receptor contacts < 4 Å (source pose) |
|---|---|---|
| `core` chlorophenyl + cyclopentane | 10 | 26 |
| `arm` aminoisoindoline | 10 | **39** |
| amide `CNC=O` | 4 | 13 |

**14 of 24 heavy atoms must move**, so pass 2 failed for a structural reason:
it scored candidates on all-heavy RMSD and restrained every matched atom to the
source, which charges the candidate for 58 % of the molecule that cannot stay
and pulls the centre back through itself.

## The decision rule, fixed now

1. **Admissibility is the only criterion.** A candidate ships only if
   `d_cat <= 11.83 Å` **and** `pb22 == 1`, both measured by the project's own
   instruments on the written complex, with the CIP codes re-read off disk by
   `stereo_write_pdb.py`. No RMSD threshold: RMSD to the source is a
   least-commitment tie-break, never a quality measure.
2. **Anchor choice is decided by contacts, not by RMSD.** If both anchors
   produce admissible poses, ship the **`arm`** anchor: at equal atom count the
   aminoisoindoline makes 1.5× the receptor contacts of the core, so it is the
   fragment more likely to be genuinely anchored. ⛔ This is a heuristic, and if
   it is wrong the compound stays a zero.
3. **If only `core` gates, ship it anyway.** The current pose is a *certain*
   zero; any admissible replacement is weakly better.
4. **If nothing gates, ship nothing** and leave 186 as it stands. Do not loosen
   the gate to manufacture a pass.

## Why this cannot lose points, and what it is worth

⭐ **Strictly non-negative.** 186 currently scores 0 with certainty, so a
replacement can only score 0 or 1. The archive is otherwise byte-identical to
the scored 71.5 % entry. The score cannot fall.

Expected value, stated honestly:

* **PoseBusters column: 199 → 200**, essentially certain, cosmetic only.
* **Success: +1 compound with probability P**, worth +0.5 pp on the live 200
  and +0.25 pp on the final 400.
* ⛔ **P is NOT the 90 % measured for the other 15 rebuilds.** Those scored at
  90 % *because* the umbrella flip preserved the binding mode to 0.11–0.50 Å.
  This rebuild moves 58 % of the molecule and picks its anchor by a contact
  heuristic, so its binding mode is a genuine **prediction**. We decline to
  quote a number for P; the pre-registered expectation is simply **0 or +1**,
  with 0 the more likely single outcome.

## Cost, and the slot

One submission slot, and the entry re-enters at 71.5 % or 72.0 %. ~22 slots
remain against 2026-12-16, so slots are not the binding constraint. The
`Model Report Link` must be carried again on any re-upload or eligibility is
lost — it is already on the row and must stay there.

⛔ **Do not bundle any other change into this submission.** It is the only
remaining controlled read of a constructed pose at a quaternary centre, and a
second knob would waste it.

---

## Result, 2026-12-05: the pre-registered likelier branch, and the prereg held

Sent 2026-12-05 01:21 UTC as `openbind_bc1_186.zip`
(md5 `21776a4b87dcfc38925b7137b1579d6d`), 399 of 400 files byte-identical to the
previous entry. Scored the same day.

| | before (`stereo`) | after (`186`) |
|---|---|---|
| `PoseBusters Successes` | 199 | **200** |
| `Successes` | 143 | **143** |
| Success Rate | 71.5 % | 71.5 % |

⭐⭐ **Both pre-registered claims came true.** "This cannot lose points" held —
the score did not fall. And the expectation fixed above was **"0 or +1, with 0
the likelier single outcome"**: the outcome was **0**. The rebuilt pose is
`pb22`-clean and admissible but decodes to **`BiSyRMSD = 4.00 Å`**, so it sits
inside the gate and outside the 1.5 Å success threshold.

⭐⭐ **What it bought is the gate, not the compound.** `PB 199 → 200` means there
is no certain zero left anywhere in the archive, which retired the whole
PoseBusters/admissibility line of work ([[gate-pass-rate-sets-the-swap-bar]]):
from here `score = admissible × conditional` has nothing left on the
admissibility factor, so every later arm must move conditional accuracy.

⛔ **And it priced in-place rebuilding honestly.** The 15 umbrella flips scored
9/10 because they *preserved the binding mode* to 0.11–0.50 Å; this one
rearranged 58 % of the molecule around a heuristically chosen anchor, so its mode
was a prediction and the prediction missed. **Do not quote the 90 % for a rebuild
that relocates the molecule.**

⭐ The "do not bundle another change" instruction above was honoured — one knob,
so the 4.00 Å read is unambiguous and was free.

Full detail: PLAN.md §8z, Findings 168–170; `SUBMISSION_LOG.md` entries
`SENT 2026-12-05 01:21 UTC` and `SCORED 2026-12-05`.
