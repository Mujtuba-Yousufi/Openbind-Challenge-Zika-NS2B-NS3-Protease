# PREREG — crystal-gated 2-engine arbitration (`submission_arb`)

**Findings 244–245. PLAN.md §8bc filed the arm; §8bd files what the build found.**

⚠️ **Read the two halves of this document separately.** Part A was fixed
**before** `scripts/build_arbitration.py` existed, in PLAN.md §8bc on
2026-12-09. Part B is what the build's own assertions **discovered**, and it is
an erratum on Part A, not a prediction. Keeping them apart is the whole point of
a prereg — a document that quietly absorbs its own surprises records nothing.

---

## Part A — fixed in advance (PLAN.md §8bc, before any build)

### The rule

Quoted from `CLAUDE.md` Idea 3 Action 1, unexecuted since 2026-12-04:

> where one engine's MCS core sits `< 1.5 Å` from its aligned crystal template
> and the shipped pose's sits `> 3.0 Å`, at `frac_measured ≥ 0.6` and
> measurable in both archives, route to the template-consistent engine.

Thresholds, fixed: `SHIPPED_BAD = 3.0`, `DONOR_GOOD = 1.5`, `MIN_FRAC = 0.6`.

### The instrument

`scripts/crystal_core_check.py --coverage data/template_coverage_protease.csv`
— the **site-gated** coverage table (Finding 241). One instrument for every
archive compared; a row read off the old `data/template_coverage.csv` is not
comparable with one read off this.

| archive | CSV | `d_core < 2 Å` at `frac ≥ 0.5` |
|---|---|---|
| `submission_corr9` (live) | `crystal_core_submission_corr9_site0.csv` | 312 / 370 (**84.3 %**) |
| `submission_px` | `crystal_core_submission_px_site0.csv` | 305 / 370 (82.4 %) |
| `submission_of3` | `crystal_core_submission_of3_site0.csv` | 280 / 370 (75.7 %) |

### Stop rules, fixed in advance

1. the swap set is **derived at run time** from the instrument, never
   hard-coded, and the build aborts if it is not the filed set
2. the differing set vs `submission_corr9` is exactly that swap set, by
   per-file md5
3. every swapped pose reads `d_cat ≤ 11.83 Å` off the **assembled** archive,
   with `d_cat` **imported** from `build_corroborated9`, never re-derived
4. full-400 `pb18` **and** `pb22` both 400/400
5. nothing is packaged or sent by the build script

### Prior, fixed in advance

**+0 to +2 on the full 400, bounded below by ~0.** Both shipped poses read
`d_core ≥ 3 Å`, which Finding 240 calls a near-certain condemnation, so the arm
cannot cost a hit it does not already lack.

### Delivery, fixed in advance

⛔⛔ **This must NOT be sent as an experiment.** Finding 238 — bought with a
slot — is that `S` is a gated integer over ~200 compounds and **cannot resolve a
2-compound swap**; only ~1 of 2 lands in the scored subset. Sending it as an
experiment would repeat the donor-independence probe's error exactly. The
**final** board scores all 400, where both compounds count. **Decision, not
measurement:** fold into the final archive and expect the live row to read
`ΔS = 0`.

---

## Part B — what the build discovered (erratum on Part A)

### B1. The rule fires on THREE compounds, not two

⛔⛔ §8bc filed "exactly 2" because the arm search applied the rule with `of3`
as the **only** donor, while the rule as quoted routes to *the*
template-consistent engine — which includes `px`. Evaluating both donors, as
`build_arbitration.py` does, adds a third candidate:

| compound | donor | shipped `d_core` | donor `d_core` | `frac` | template | Tanimoto |
|---|---|---|---|---|---|---|
| `blind_challenge_318` | `of3` | 3.869 Å | **0.524 Å** | 0.750 | `7VXX_PBZ` | 0.265 |
| `blind_challenge_350` | `of3` | 6.020 Å | **0.530 Å** | 0.867 | `7H1J_JOV` | 0.465 |
| `blind_challenge_373` | `px` | 3.595 Å | **0.614 Å** | 0.897 | `7I9U_A1B9E` | **0.712** |

⭐ **Why the asymmetry was invisible to a one-donor sweep.** The md5s say it:
`corr9`'s pose for `318` and `350` **is** `px`'s byte-for-byte, and its pose for
`373` **is** `of3`'s. The shipped archive is already a mix of engines, so in
each case the rule routes to the *other* engine — and a sweep that fixes one
donor can only ever see the part of its own rule that points away from that
donor.

⭐ Incidental third confirmation of instrument determinism: identical bytes gave
identical readings to the last digit across three separately-run archives
(`318`/`350` read 3.869 / 6.02 under both `corr9` and `px`; `373` reads 3.595
under both `corr9` and `of3`).

### B2. `373` is inadmissible — `pb22`, not the rule, removes it

`373`'s `px` pose fails the production gate on **`tetrahedral_chirality`**
(`pb18` 1/1, `pb22` 0/1). The backend gates on `pb22`
(`openbind-chirality-line-closed`), so a `pb22` failure scores 0 for that
compound **and** puts the archive's 200/200 `PB` reading at risk — however well
its core agrees with the crystal. It has the strongest core evidence of the
three and is still out.

⭐ **So §8bc's "exactly 2" is the right answer for the wrong reason.** The rule
fires on 3; the gate removes 1. That distinction matters because it relocates
where the arm is bounded: not in the rule's selectivity but in the donors'
stereochemistry.

⭐ A **per-candidate** `pb22` gate was therefore added to the build, ahead of
assembly. Without it a single inadmissible candidate aborts the whole archive —
the difference between "this arm is blocked" and "this arm is 2 compounds".

### B3. ✅ ATTEMPTED AND IT WORKED — see Part C

`373`'s defect is stereochemical, and this project's stereochemistry is
**deterministic and rebuildable** (`openbind-stereochemistry-is-deterministic`).
Rebuilt on request 2026-12-09; it passes. Part C.

---

## Build result — every stop rule passed

```
derived set == the rule    : True   (3 candidates)
pb22-admitted == filed set : True   (2 of 3; 373 rejected on tetrahedral_chirality)
change set == admitted set : True   (2 files vs submission_corr9, by per-file md5)
swapped poses inside d_cat : True   (318 5.152 A, 350 6.563 A, cut 11.83)
full-400 pb18 == 400/400   : True
full-400 pb22 == 400/400   : True
-> CLEARED for the FINAL archive (nothing packaged, nothing sent, by the script)
```

Instrument re-read off the **assembled** archive
(`crystal_core_submission_arb_site0.csv`): **84.3 % → 84.9 %** at `frac ≥ 0.5`
(312 → 314 of 370), `≥ 3 Å` band **41 → 39**, and **398 of 400 rows
byte-identical** to the `corr9` reading — so the `+2` is the swap and nothing
else.

`shape ok 400/400`, `validator ok 400/400` via `verify_submission.py --sub
submission_arb`. ⚠️ Its `provenance ok` column reads **0/400**, as it does for
the **live entry** `submission_corr9` on the same check — it traces poses to the
original `submission` selection and does not apply to any derived archive. Not
a defect of this build; the control was run.

Archive `data/cofold_prod/submission_arb`, zip `openbind_bc1_arb.zip`, md5
`5aa9207bf87adfabe6d510cbdc0684e8`, 13,085,320 bytes, 400 flat `.pdb` members.

⛔ **Nothing has been sent. No slot was spent.**


---

## Part C — the `373` rebuild (filed after the fact, on request)

⚠️ **Nothing in Part A predicted this.** The rebuild was asked for after
Part B closed `373` as inadmissible. It is recorded here as a result, not a
prediction, and it keeps its own gate.

### The diagnosis, off the coordinates

`373` has **one** stereocentre: atom 8, reference **`S`** from the blinded
SMILES `COCCCNC(=O)[C@@H](Nc1ccc2c(c1)CNC2)c1cc(Cl)cc(C2CC2)c1`. No double-bond
stereo. The archives split on it exactly oppositely:

| pose | hand | `d_cat` | `d_core` | `pb18`/`pb22` |
|---|---|---|---|---|
| shipped (`corr9`) | `S` ✅ | 4.990 Å | **3.595 Å** ⛔ | 1/1 |
| `px` donor | **`R`** ⛔ | 5.578 Å | **0.614 Å** ✅ | 1/**0** |
| **rebuilt** | **`S`** ✅ | 5.578 Å | **0.709 Å** ✅ | **1/1** |

### Method, and its gate

`scripts/stereo_rebuild.py` **pass 1, unmodified** — conformer enumeration,
**0.434 Å** from the `px` pose, inside the 0.11–0.50 Å band its other 15
rebuilds achieved. The centre is **tertiary**, so the umbrella flip is
available; §8aj's 0/1 rebuild was **quaternary** and had to rearrange 14 of 24
heavy atoms, so it is a prior over quaternary rebuilds only.

The rebuilt pose faces the **same gate as a donor pose, plus `d_cat`, plus
`d_core`**, in `build_arbitration.py --rebuilt`. It is admitted only on passing
all of them. ⭐ `d_core` is **gated, not assumed**: a rebuild that fixed the
hand and lost the placement would have bought nothing, because the placement is
the entire reason for the swap. It cost **+0.095 Å**.

### Outcome of the 3-swap build

`submission_arb3`, zip `openbind_bc1_arb3.zip`, md5
`e354e7a6b3305170a42b65a9f52ca918`. Every stop rule passed, full-400 `pb18`
**400/400** and `pb22` **400/400**, change set exactly 3 files vs `corr9` by
per-file md5, instrument **84.3 % → 85.1 %** at `frac >= 0.5` (312 → 315 of
370), `>= 3 Å` band **41 → 38**, **397 of 400 rows identical**.
`shape`/`validator` 400/400. The hand was re-read as `S` **from inside the
packaged zip**. The 2-swap build reproduces exactly without `--rebuilt`,
run as a control.

Prior rises to **+0 to +3 on the full 400**, still bounded below by ~0.
⚠️ `373` is the best-evidenced of the three and the only one carrying
**rebuilt** geometry rather than raw engine output, so it is the one most
exposed to a modelling error the gate cannot see. `submission_arb` is kept as
the no-rebuilt-geometry variant.

⛔ Delivery unchanged: F238 governs, `S` over ~200 cannot resolve a 3-compound
swap either. **Decision, not measurement.** Nothing sent; no slot spent.
