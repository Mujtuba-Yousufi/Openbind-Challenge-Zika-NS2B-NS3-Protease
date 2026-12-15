# PREREG — Core-pinned peripheral re-search of the clash-blocked crystal transplants

Filed **2026-12-06, before any rebuild was attempted**, while `corr9` is queued
for the 09:00 UTC slot. Nothing in this document can alter `corr9`.

## The opening, in one paragraph

§8ag built 14 crystal-corroborated binding-mode replacements and **7 of 7
failures were on one PoseBusters check, `minimum_distance_to_protein`**. The
record attributed that to our receptor having co-folded around the pose being
replaced, and recommended against reopening it. Three new measurements
(`scripts/induced_fit_probe.py`, `induced_fit_premise.py`,
`induced_fit_blame.py`, PLAN.md §8ao) say the attribution was only
**one-quarter right**:

* the clash criterion `d < 0.75·(vdw_i+vdw_j)` reproduces the `pb22` split
  exactly — **0 clashing pairs across all 7 admissible poses, 20 across all 7
  failures** — so the instrument is sound;
* **8 of 11 clashing ligand atoms are EMBEDDED periphery**, sitting 1.43–2.45 Å
  from the nearest donor-crystal heavy atom. They were placed by RDKit
  embedding, not by the crystal;
* only **3 are crystal-placed** (`091` N1/C2, `350` C3), i.e. genuine
  crystal-vs-fold disagreement;
* for `095` and `096` our ASN143 already matches the donor rotamer to
  **0.16–0.22 Å** — the sidechain was never wrong.

So the dominant blocker is **our own ligand conformer**, not our pocket. That is
fixable with the core pinned and the receptor untouched, which carries no
`lDDT-LP` risk and requires no rotamer guessing.

## The one knob

For each candidate: hold every **crystal-derived core atom** fixed (defined as
within 0.5 Å of a donor-crystal heavy atom after the identity-verified join) and
re-search only the remaining torsions, selecting against protein clash. The
receptor is **byte-identical** to the base archive. Nothing else changes.

## Candidates, fixed now

**Ligand-side (periphery embedded, no crystal-placed clash):** `095`, `096`,
`322`, `352`. ⚠️ `146` is excluded *because it is already corrected by the
series route inside `corr9`* — not because it fails here.

**Receptor-side, separate and secondary:** `350`, whose single clash IS
crystal-placed and which the donor's own ASP120 rotamer already clears
(sidechain moves 4.28 Å, clashes 2 → 0). Held back from this arm because it
changes the receptor and therefore has a different risk profile.

**Excluded:** `091` — 2 of its 4 clashing atoms are crystal-placed against
TYR152 at 0.03–0.10 Å from the donor ligand, so the crystal and our fold
genuinely disagree there.

## Stage 1 — feasibility gate (run FIRST, decides whether to build)

Embed conformers with the core pinned (`maxAttempts=40`, per
[[coordmap-embed-spins-unbounded]]) and measure, per candidate, the **achievable
displacement** of each clashing atom while the core stays within 0.25 Å.

* ⛔ **KILL, per compound:** if the clashing atom's achievable displacement is
  less than the required relief, the atom is on a rigid fragment and no torsion
  search can move it. Drop that compound.
* ⛔ **KILL, whole arm:** if fewer than **2** candidates survive Stage 1, stop.
  A one-compound archive is not worth a slot.

Required reliefs, measured and fixed here: `095` 0.37 Å, `096` 0.38 Å,
`322` 0.16 Å, `352` 0.74 Å.

## Stage 2 — build and gate (only if Stage 1 passes)

1. Keep only poses with **0 clashing pairs** under the same criterion.
2. Core must stay within **0.25 Å** of the crystal-fitted core (else the
   external evidence has been thrown away to dodge a clash).
3. Full `pb22` must pass, and `d_cat <= 11.83 Å`.
4. Stereochemistry re-read off disk and unchanged
   ([[rdkit-legacy-cipcode-misses-centres]]: `FindMolChiralCenters`
   `force=True, useLegacyImplementation=False`).
5. Whole archive re-gated `pb18`/`pb22` 400/400 before packaging.

## Stop rules

* ⛔ **The base archive is `submission_corr9`, and the change-set size is
  quoted against it** ([[comparison-needs-one-instrument]]: state instrument,
  denominator *and* baseline).
* ⛔ Nothing is submitted in the 09:00 UTC slot; `corr9` goes out unchanged.
* ⛔ Do not run `crystal_core_check.py` on the result as a direction test —
  these poses are built by fitting onto the crystal core, so `d_core` reads ~0
  by construction. Banned in advance, exactly as in §8ag.
* ⛔ `n_clash == 0` predicted the `pb22` verdict on 13 of 14 in §8ag, so run the
  free pre-filter before paying for PoseBusters.

## Honest prior

**+0 to +2 compounds**, with **+0 the single most likely outcome.** Reasoning,
priced for admissibility rather than direction (§8ag's lesson):

* 4 candidates; roughly half the 400 are in the scored 200, so **~2 land where
  they can score**;
* the core is crystal-corroborated, but BiSyRMSD is **all-atom** and the
  periphery we re-search is *not* crystal-informed — the same reason the 7
  shipped transplants carry only a +0 to +4 prior for 7 compounds;
* `352`'s required relief is 0.74 Å, large enough that a clash-free conformer
  may simply not exist.

⚠️ Strictly non-negative on the gate (`pb22` cannot regress: a pose is kept only
if it passes), but **not** non-negative on score: replacing a pose that happened
to be scoring at < 1.5 Å with a crystal-cored pose that is not would lose a
compound. The crystal says all four shipped poses are 5.2–7.9 Å from the
template core, so that risk is small but real.

---

## Outcome, 2026-12-06 07:31 UTC — ⛔ ARM CLOSED. One compound banked.

Filed in full as `PLAN.md` §8ao, Findings 212–216. Nothing was submitted;
`corr9` went to the 09:00 UTC slot unchanged, as this document required.

### Stage 1 — PASSED on its filed criterion

The filed rule was **achievable displacement ≥ required relief**. With the
crystal core pinned (`coordMap`, `maxAttempts=40`, 300 conformers):

| compound | relief required | achievable | verdict |
|---|---|---|---|
| `095` | 0.37 Å | **2.43 Å** | PASS |
| `096` | 0.38 Å | **2.45 Å** | PASS |
| `322` | 0.16 Å | **0.37 Å** | PASS |
| `352` | 0.74 Å | **0.85 Å** | PASS |

4 of 4 survived, so the whole-arm kill (fewer than 2) did not fire. No atom is
on a rigid fragment.

⚠️ **Erratum against the script, not the plan.** `induced_fit_rebuild.py`
initially reported Stage 1 as failed because it gated on "a clash-free
conformer exists" — the Stage 2 acceptance test — instead of the filed
displacement rule. Corrected before Stage 2 was read. Applying a stricter rule
than the filed one is the same error as applying a looser one, and it would have
skipped the authoritative gate.

### Stage 2 — FAILED: 0 of 4 admissible

`pb22` via the production check logic (`score_submission.py`), receptor
byte-identical to the base pose:

| compound | `pb18` | `pb22` | failing check |
|---|---|---|---|
| `095` | 0 | 0 | `minimum_distance_to_protein` |
| `096` | 0 | 0 | `minimum_distance_to_protein` |
| `322` | 0 | 0 | `minimum_distance_to_protein` |
| `352` | 0 | 0 | `minimum_distance_to_protein` |

The vdW proxy agreed with PoseBusters exactly, a fifth time. ⛔ Prereg STOP
(fewer than 2 admissible) fired.

⭐⭐⭐ **Mobile atoms that clash everywhere they can reach.** Every clashing atom
had 0.37–2.45 Å of freedom and not one of 300 conformers per compound was
clash-free. The obstruction is not a rotamer, not a torsion, not a rigid
fragment.

### Beyond the filed arm: the whole-pocket test

Not in this document's Stage 2, run after it closed to establish the mechanism
rather than to rescue the arm. Substituting **every** pocket residue's distal
sidechain from the donor crystal (17–23 residues, 48–75 atoms, backbone and CB
untouched, zero residues skipped, all identities confirmed) gives **`pb22` 0 of
5**. The residual overlaps decompose:

* **BACKBONE-blocked:** `322` (TYR121 O, relief 0.16 Å), `352` (GLY142 O,
  0.74 Å).
* **DONOR-CONTRADICTED:** `091` (TYR152, 1.21 Å), `095`/`096` (ASN143,
  0.32–0.41 Å) — the blocking atom is a sidechain **the donor crystal itself
  places there**, so the transplanted pose puts a ligand atom where that
  structure says protein sits.

⭐⭐⭐ A pose built from a crystal core is corroborated only where the crystal is
load-bearing. Here the core superposes at 0.29–0.33 Å and the molecule still
does not fit the donor's own pocket.

### The receptor-side route: `350` admissible, banked

Held back from this arm by design because it changes the receptor. Substituting
the donor's own ASP120 sidechain beyond CB (3 atoms; CG 2.07, OD1 2.14, OD2
4.28 Å) takes proxy clashes 2 → 0 and gives **`pb18` 1, `pb22` 1**.

⚠️ **+0 to +1, banked not spent.** One compound, ~50 % chance of being in the
scored 200. It carries `lDDT-LP` risk the ligand-side arm does not (3 atoms of
1,641, on a receptor at 0.9786). Candidate kept at
`data/cofold_prod/induced_fit/blind_challenge_350_receptor.pdb` to stack onto a
future archive.

### Prior vs outcome

Predicted **+0 to +2 with +0 most likely**, and explicitly warned that `352`'s
0.74 Å relief might admit no clash-free conformer. Outcome: **+0 from the filed
arm**, +0/+1 banked from the separate receptor route. The prior was right,
including its reason.
