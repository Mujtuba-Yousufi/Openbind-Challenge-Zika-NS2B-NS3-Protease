# PREREG — crystal-gated transplant for the gross outliers

Written 2026-12-05, **before any reconstruction in this arm has been built or
measured.**

## Why this is not the closed §8w transplant arm

§8w closed transplant because, of 113 compounds routed on `n_mcs >= 20,
cov >= 0.75`, **88.4 % already agreed within 1.5 Å** of the shipped pose,
leaving a ~4-compound ceiling. That routing rule asked *"is there a big shared
core?"* It never asked *"does our pose disagree with the crystal?"* — there was
no instrument for that until `crystal_core_check.py` (Finding 187).

⭐ This arm routes on **disagreement measured against an experimental
structure**: 38 compounds where our shipped pose's shared core sits ≥ 3.0 Å from
the aligned crystal ligand's at ≥ 0.6 core coverage. That is the complement of
§8w's 88.4 %, not a re-run of it. ⚠️ Also note §8w's agreement figure was
computed under the broken MCS mapping (Finding 176, fixed in §8ad), so it is
itself due a re-read before being quoted again.

## Why the series arm cannot reach these compounds

Of the 38, **only 9 have a series reconstruction at all** and **5 of those are
already in the 39 shipped at 20:57 UTC** — so the crystal-gated *series* variant
caps at 4 new compounds, below the k >= 10 bar. The other **29 have no series
donor**: they lack two cross-engine-supported congeneric partners inside the
400. The crystal is the only donor available for them.

## The rule, fixed now

**TRIGGER (external, already measured):** `d_core >= 3.0 Å` **and**
`frac_measured >= 0.6` in `crystal_core_submission_186.csv`. 38 compounds, 23
distinct templates, `d_core` 3.33–24.16 Å, median coverage 0.86.

**BUILD:** graft the compound's core onto its aligned crystal template ligand,
in our own frame, keeping **our** receptor. Frames are joined by
`crystal_core_check.join_frames`, whose pairing is identity-verified and whose
fit is gated at 2.5 Å.

**⛔ `d_core` MUST NOT be the acceptance test here.** The pose is built by
fitting onto the crystal core, so measuring agreement with that same core is
circular and would pass by construction. The independent check is **series
consistency** — the exact role reversal of the series arm, where the crystal was
the independent judge. Each signal is non-circular for the other's donor source.

**Acceptance, pre-registered as three strata:**

| stratum | rule | ship? |
|---|---|---|
| **A** | trigger + admissible + series consistency does not worsen by > 0.5 Å | **yes** |
| **B** | trigger + admissible + **no** series partner to check + `frac_measured >= 0.8` | **yes** |
| **C** | trigger + admissible but series consistency worsens by > 0.5 Å | **no** |

Admissible means all three of: `pb22 == 1` by the project's own column logic
(never PoseBusters' `full_report`), `d_cat <= 11.83 Å`, and stereochemistry
re-read off disk by `stereo_write_pdb.py`.

Series consistency uses **any** partner at core coverage >= 0.5 — looser than
the series arm's donor rule, because here it is a check and not a donor choice.

**Base archive: `submission_186`,** the scored 71.5 % entry — *not* the
unscored 39-compound entry in flight. One knob against a known score. This arm
therefore **supersedes** the series entry rather than stacking on it, and it
re-fixes `146`/`248` by the better route.

## Stop rules

* ⛔ **STOP if fewer than 10 compounds reach A ∪ B.**
* ⛔ **STOP if local `pb22` over the full 400 is not 400/400,** or any accepted
  pose exceeds `d_cat` 11.83 Å.
* ⛔ **STOP on the two extreme compounds unless their fit is sound.** `111`
  (24.16 Å at frac 0.61) and `020` (22.95 Å at frac 0.60) are far beyond the
  rest of the distribution. Our poses are all inside the `d_cat` bound, so they
  ARE in the site; a 24 Å core distance at 0.6 coverage more likely means the
  template ligand binds elsewhere or the MCS is a misleading fragment than that
  our pose is 24 Å wrong. **Inspect both individually; do not transplant them on
  the strength of the trigger alone.**
* ⛔ No experimental submission within 48 h of the 2026-12-16 close.

## Honest prior

**+2 to +8 compounds.** Higher than the series arm's prior, for one reason that
is not sentiment: the routing signal is **external**. The series arm's own
direction test came out 19/30 at p = 0.10 — a coin flip — precisely because its
signal was self-consistency; but within that same test, the two compounds the
crystal had flagged as gross outliers (`146`, `248`) went from ~7 Å to under
0.7 Å. This arm ships *only* that kind of case.

⛔ Reasons it could still fail:

* The crystal is a **different molecule**. A large `d_core` can mean the
  template is the wrong guide for this chemotype — induced fit, a different
  binding mode — rather than that our pose is wrong. High coverage (median 0.86)
  limits this but does not remove it.
* Transplanting replaces a self-consistent co-folded pose with one built in a
  **different receptor's** ligand frame; §8t found cofolded pockets relax around
  their placed ligand, so the grafted pose may clash or strain.
* Every selector this project has tried has been null or negative. The one
  exception so far is stereochemistry, which was deterministic and externally
  checkable — and the reason to expect more here is that `d_core` is the same
  kind of signal.

---

# RESULT (2026-12-05, same day, zero GPU, no slot spent)

**Outcome: 7 admissible compounds. Every stop rule above passes. NOT submitted.**

Candidate archive `data/cofold_prod/submission_crystal` — 400 complexes, **7
swapped, 393 byte-identical to `submission_186`**, differing set == accepted set
(md5-verified), whole archive **`pb18` 400/400, `pb22` 400/400**.

| stage | n |
|---|---|
| triggered | 38 |
| built | 33 (5 `graft_embed_failed`) |
| A / B / C / none | 7 / 7 / 13 / 6 |
| **A ∪ B** | **14** |
| admissible (`pb22` + `d_cat` + stereo) | **7** |

Shipped: `039, 248, 336, 345, 349, 353, 360`. Displacement median 4.62 Å, max
7.58 Å; `d_cat` 3.73–6.38 Å. **3 of 7 carry a passing series check as well**
(`248` 7.08→0.76, `349` 5.24→1.26, `345` 4.32→2.31); 4 rest on the crystal alone.

## Stop rules, checked as written

* A ∪ B >= 10 → **14, passes.**
* full-400 `pb22` == 400/400 → **passes.**
* nothing outside `d_cat` → **0, passes.**
* `111` and `020` not transplanted on the trigger alone → **both excluded by the
  rules themselves**, no judgment call: `111` → stratum `none` (0 series
  partners, `frac 0.609 < 0.8`); `020` → `graft_embed_failed`.

⚠️ `crystal_gate.py` also prints `k >= 10` on the **final change set** and that
line reads STOP at k = 7. **That threshold was not pre-registered here** — the
filed rule is on A ∪ B, which is 14. Noted so the stricter line is not mistaken
for this document's verdict.

## What the arm actually taught (Findings 189–191, PLAN.md §8ag)

⭐⭐ **The prior was right about direction and wrong about yield.** The trigger
worked: 38 compounds where an experimental structure says our core is misplaced,
and the build put them there. What halved the yield was **admissibility**, which
the prior did not price: 7 of the 14 in A ∪ B fail `pb22`, and **all 7 fail the
same check**, `minimum_distance_to_protein`.

⭐⭐ **That is reason #2 in "Reasons it could still fail", confirmed.** Our
receptor was co-folded around the pose being replaced, so a core taken from a
different receptor's crystal ligand lands where our pocket has protein.
`graft()`'s own `n_clash` predicts the `pb22` verdict on **13 of 14** — a free
pre-filter for any future transplant batch.

⚠️ **`146` is the casualty that names the rule.** The crystal says its shipped
pose is 6.93 Å wrong; the *series* route fixed it to 0.57 Å and admissibly, while
the crystal route fixed it and clashed. A series donor already lives in a
co-folded pocket like ours; a crystal donor does not. **Prefer a series donor
where one exists.**

⛔⛔ **Reason #1 — "the crystal is a different molecule" — fired too, and the
check that was supposed to catch it is contaminated.** Stratum C is dominated by
congeneric families that all triggered together (`7H1H_NZ1`: `043, 029, 328,
358, 028`, mutually consistent at **0.45–0.85 Å**, **100 %** of their evaluators
themselves triggered). Consistency is measured against partners at their
*un-transplanted* positions, so a family that moves together cannot pass.
**Stratum C there means "no information", not "refuted."** The strata stand as
filed — reclassifying after seeing the numbers would void the pre-registration —
but the next arm must draw evaluators from **outside the change set**, not
merely outside the donor role.

## Decision, not taken here

The series entry (39 compounds, sent 20:57 UTC) is **unscored**, and this arm's
7 overlap it in only `248` — so **6 are new** and the two could combine to 45.
Shipping now would put two knobs in flight against one known score.

**Wait for the 20:57 UTC row.** Then one knob either way: if it holds or rises,
stack these 7 on the series archive; if it falls, ship these on `submission_186`
and revert the series entry in the same move. Expected effect of this arm alone:
**+0 to +4 compounds** (~3–4 of the 7 fall in the scored 200).
