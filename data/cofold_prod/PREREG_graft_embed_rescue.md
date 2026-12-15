# PREREG — Rescuing the 5 `graft_embed_failed` crystal transplants

Filed **2026-12-06, before any pose for these five compounds has been built or
offered to PoseBusters.** `openbind_bc1_stratumc.zip` is queued for the
21:03 UTC slot and **nothing here can change it**; the earliest slot this arm
could use is ~2026-12-07 09:03 UTC.

## Why these five are UNMEASURED, not rejected

§8ag's crystal-gated transplant triggered **38** compounds and built **33**.
The other 5 are recorded as `graft_embed_failed` in
`data/cofold_prod/crystal_transplant.csv` — the conformer embedding never
produced a single conformer, so **no pose was ever scored and no judgement was
ever made about these compounds.** They were lost to a software failure.

⛔⛔ This is the identical situation to §8ap's stratum C, which was re-judged on
2026-12-06 and returned **`pb22` 8 of 8**. The project rule is already on paper:
*a compound rejected by a broken test is unmeasured, not a negative result;
retiring a criterion does not retire its rejections.*

The crystal fired on all five, and four of them at high MCS coverage:

| compound | `mcs_frac` | `d_core` of the shipped pose | donor template |
|---|---|---|---|
| `330` | **0.938** | **9.927 Å** | `7H1P_US7` |
| `359` | 0.923 | 4.531 Å | `7H1V_A1AJS` |
| `373` | 0.897 | 3.595 Å | `7I9U_A1B9E` |
| `369` | 0.720 | 5.613 Å | `7I9R_A1B9M` |
| `020` | 0.600 | 22.948 Å | `9RGA_A1JFZ` |

⭐ A **9.93 Å** error at **94 %** core coverage is the magnitude of `146`
(6.93 Å) and `248` (6.97 Å) — the only two poses in this project that an
experimental structure has independently confirmed were wrong and that a rebuild
then fixed.

⚠️ `020` is the weakest by a wide margin: `frac` sits exactly on the 0.6 floor
and 22.9 Å exceeds the pocket's own dimensions, which is the same signature as
`111` (24.31 Å), excluded by the §8ag prereg's own rules. It is **included**
here because the trigger fired, but the acceptance rule below (`d_cat <= 11.83 Å`)
will reject it automatically if its mapped core lands outside the active site,
so no special case is needed and none is granted.

## The mechanism, diagnosed BEFORE the fix is written

`scripts/transplant.py::_pose_one` embeds like this:

```python
coord_map = {qi: tconf.GetAtomPosition(ti) for qi, ti in pairs}
for k in range(n_conf):
    AllChem.EmbedMolecule(qh, coordMap=coord_map, randomSeed=RANDOM_SEED + k,
                          useRandomCoords=True, clearConfs=(k == 0))
if not qh.GetNumConformers():
    return None          # -> "embed_failed"
```

Two defects, both already solved elsewhere in this project:

1. ⛔⛔ **Every mapped core atom is hard-pinned.** At `frac = 0.938` that pins
   ~94 % of the heavy atoms, so distance geometry must satisfy the entire
   molecule's bounds matrix *and* a near-complete coordinate map at once. This
   is exactly the failure **§8z** diagnosed for `blind_challenge_186`, where
   restraining all 24 atoms produced **0** candidates *as a control* and an
   **anchor subset** produced 5. The §8z rule: *choose an anchor and use it for
   all three jobs — the atoms you align on, the RMSD you rank by, and the only
   atoms you restrain; everything else relaxes.*
2. ⛔ **`maxAttempts` is never passed.** The standing RDKit rule in CLAUDE.md §6
   is *always pass `maxAttempts=40` to `EmbedMultipleConfs(..., coordMap=...)`*.
   Here each of the ~6 seeds per pairing is a **single** attempt, so the real
   budget is ~6, not 40.

## The relaxation cascade — FIXED NOW, in this order, stop at the first success

Each stage is strictly more relaxed than the last. The **first** stage that
yields any conformer wins; later stages are not tried. Recording the stage that
succeeded is part of the result, because a later stage means a looser graft.

| stage | what it relaxes |
|---|---|
| **1** | full core pinned, but `EmbedMultipleConfs(..., maxAttempts=40)` — fixes defect 2 only |
| **2** | **anchor subset** pinned (largest ring system / rigid core), rest of the core restrained during minimisation only — the §8z fix |
| **3** | no `coordMap` at all: free ETKDGv3 embed, then rigid-body Kabsch of the conformer's core onto the donor core, then restrained minimisation |

Stage 3 always produces something, so **core fidelity becomes a measured
quantity rather than an assumption** — which is why it is gated below.

After embedding, every stage runs the **unchanged** downstream of `_pose_one`:
restrained MMFF with the full core position-constrained, then selection on
`(n_clash, core_rmsd)` against **our** receptor, exactly as the 33 built
compounds were selected. No change to the scoring or selection code.

## Acceptance rule, fixed before a single pose is built

Accept a compound iff **all three** hold:

1. **`pb22 == 1`** — the authoritative gate, PoseBusters `redock` config.
2. **`d_cat <= 11.83 Å`** — ligand **centroid** to the catalytic Ser OG, triad
   located **by motif** via `site_audit_all400.catalytic_atoms`. ⛔ Import the
   instrument; do not re-derive it (§8ap erratum 1 fed `nan` into a gate twice).
3. **`core_rmsd <= 0.50 Å`** — the graft must still be a crystal graft. ⚠️ All
   **33** compounds built in §8ag came in at **0.008–0.055 Å**, so anything
   above ~0.1 Å is a materially looser graft than anything this project has
   shipped and must be reported as such even if it passes.

Nothing else. No series-consistency criterion — that is the test §8ap set aside,
and these five have no stratum assigned at all.

## Stop rules

* ⛔⛤ **Gate the accepted pose in the DONOR's pocket as well as ours.** New
  requirement from §8ao Finding 215: a pose that clashes with a sidechain **the
  donor crystal itself places** is evidence against the pose, not against our
  receptor. This is the free check that would have caught `091`/`095`/`096` a
  day earlier. Report donor-pocket clash pairs per accepted compound; a
  compound that clashes in the donor's own pocket is **reported and flagged**,
  not silently shipped.
* ⛔ **Do not run `crystal_core_check.py` on the result as a direction test.**
  These poses are built by fitting onto the crystal core, so `d_core` reads ~0
  by construction. Banned in advance, as in §8ag, §8ai and §8ap.
* ⭐ **Donor concentration must be reported with the change-set size.** Noted
  **before** the result: all five compounds have **five distinct donors**
  (`9RGA`, `7H1P`, `7I9R`, `7H1V`, `7I9U`). Unlike §8ap — where 5 of 8 shared
  `7H1H_NZ1` and the change set overstated the evidence by >2× — this arm is
  **up to 5 genuinely independent bets**. That is the strongest structural
  feature of this candidate set and it is on paper before any pose exists.
* ⛔ **Base archive is `submission_stratumc`**, so the change-set size is quoted
  against it and the delta stays attributable to these compounds alone
  (`comparison-needs-one-instrument`). **Branch:** if `stratumc`'s own row comes
  back at `S <= 144`, rebase these onto `submission_corr9` instead and say so.
* ⛔ **Sequencing: this does NOT go in the 21:03 UTC slot.** `stratumc` goes
  there alone, so its 8 compounds keep a clean read against a known base. This
  arm waits for the slot after `stratumc`'s row is read. Two transplant arms in
  one entry would be attributable only in aggregate, and there is no slot
  pressure (~20 remain, close is 2026-12-16).
* ⛔ Whole archive must re-gate `pb18`/`pb22` **400/400** before packaging.
* ⛔ If **0** are accepted, do not spend a slot and close the arm.
* ⚠️ Report `n_clash` from `graft()` for all five, but **do not use it as a
  gate** — `pb22` is the authority. §8ag measured it as 13-of-14 predictive, not
  14-of-14 as CLAUDE.md states: `336` is shipped in `corr9` at `n_clash = 1`.
  A rule stricter than the filed one is the same error as a looser one (§8ao).

## Honest prior

**+0 to +2 compounds, with +0 or +1 modal.** Reasoning, in order of how much
each step costs:

* **Embedding should succeed for most of them.** Stage 3 cannot fail to produce
  a conformer, so expect **4–5 of 5 built**. This is the cheap part and it is
  not where the arm dies.
* **The clash ceiling is where it dies.** §8ag put 7 of 14 strata-A∪B
  compounds out on `minimum_distance_to_protein` alone, and §8ao then showed
  that ceiling is **not** liftable from either side (ligand-side re-search 0/4,
  whole donor pocket 0/5). These five were *not* selected for low clash — they
  were never scored at all — so expect roughly **2–3 of 5 to pass `pb22`**.
* **Only ~half the 400 are in the scored 200**, so ~1–1.5 of those land where
  they can score.
* **`BiSyRMSD` is all-atom** while the crystal informs only the mapped core —
  the same discount that gave `corr9` and `stratumc` their +0-to-+4 priors.
* ⭐ **The one measured calibration available:** `corr9` converted **1 compound
  per ~9 shipped transplants**. At 2–3 shipped that predicts **+0**, with +1 as
  the optimistic end. The five-distinct-donor structure is what makes +1
  plausible rather than the ~3-independent-bet structure of `stratumc`.

⚠️ **Not non-negative on score.** Any of these five could currently be scoring
under 1.5 Å and be replaced by a crystal-cored pose that is not. The `d_core`
evidence (3.6–22.9 Å) argues against it for four of them, but `d_core` is a
proxy over the mapped core only, and `020`'s 22.9 Å is more likely a mapping
artefact than a real 23 Å error.

---

## AMENDMENT 1, filed 2026-12-06 — the cascade's ordering premise was WRONG

⚠️ **Filed with ZERO knowledge of any acceptance outcome.** The first run's gate
raised `gate error` on all five compounds (two unpacking bugs, below), so no
`pb22`, no `d_cat` and no accepted/rejected verdict has been seen for any
compound. The only numbers in hand are **build diagnostics**: the stage that
fired and `core_rmsd`. This amendment is motivated by those and nothing else.

### What the first run measured

| compound | stage fired | `core_rmsd` | `n_clash` |
|---|---|---|---|
| `359` | 2 | **0.236 Å** | 0 |
| `020` | 2 | 0.957 Å | 0 |
| `330` | 2 | 1.302 Å | 3 |
| `369` | 2 | 3.399 Å | 17 |
| `373` | 2 | 4.057 Å | 2 |

⭐ **Stage 1 failed for all five, which CONFIRMS the diagnosed mechanism.**
`maxAttempts=40` with the full core pinned still produces zero conformers, so
the failure really is over-constraint and not merely a thin attempt budget —
defect 1 of the two named above is the operative one.

⛔⛔ **But the filed cascade then picks the worst option available.** Four of
five builds breach the filed `core_rmsd <= 0.50 Å` ceiling, two of them by
7–8×. The stop-at-first-success rule assumed each later stage is *looser* in
core fidelity. **That assumption is false.** Stage 3 (free embed, then
rigid-body Kabsch of the whole core onto the donor) is not looser than stage 2
(anchor-subset pin) — it is potentially **tighter**, because the donor core's
internal geometry is a real conformation that the query's core can adopt, so
selecting a conformer whose core natively matches and then placing it by exact
superposition leaves only the *irreducible internal* mismatch. Stage 2 instead
pins a ring system and lets the rest of the core drift, then asks an 800-step
restrained minimisation to drag it back against the molecule's own geometry —
and the restraint loses, by up to 4.06 Å.

So the ordering was a guess about which relaxation costs least fidelity, and
the fidelity numbers refute it. The cascade stages are a **set of methods**, not
a priority list.

### The amended rule

1. **Evaluate every stage that yields conformers**, rather than stopping at the
   first. Stage order no longer carries meaning; the stage that won is still
   reported, because it says which mechanism worked.
2. **Select on the filed fidelity gate itself:** lowest `core_rmsd`, tie-broken
   on `n_clash`. ⭐ This introduces **no new criterion** — `core_rmsd <= 0.50 Å`
   was already the filed acceptance condition, so the build is now being
   selected by the standard it must anyway meet.
3. **Raise the conformer budget for the unpinned stages to 300** (stage 1 keeps
   24; a pinned embed is the expensive one and either works or does not). Stage
   3 needs enough draws to find a conformer whose core geometry matches, which
   is the same budget `induced_fit_rebuild.py` uses.

⛔ **The acceptance rule is UNCHANGED**: `pb22 == 1` AND `d_cat <= 11.83 Å` AND
`core_rmsd <= 0.50 Å`. The prior is unchanged. Every stop rule is unchanged. If
the amended build still cannot hold a core inside 0.50 Å, the compound fails on
the filed ceiling and the arm closes on that.

### Two unpacking bugs, for the record

⛔⛔ `split_complex` returns **`(protein, ligand)`** and I unpacked it as
`lig_p, prot_p`; `ligand_mol` returns **`(mol, err)`** and I bound the tuple to
`mol`. Both reproduced the project's own standing lesson — **the resulting
"0 of 5 accepted" was a broken test, not a result**, and had the run printed a
plausible-looking zero instead of an exception, this arm would have been closed
on an artefact. `stratum_c_gate.py` three sections above calls both functions
correctly; I retyped them from memory instead of copying the working call.
⭐ Same class as §8ap erratum 1 (`d_cat` re-derived from memory, caught only by
a NaN) and the reason the project rule says **import the instrument**.

---

## Outcome, 2026-12-06 — ✅ 5 of 5 BUILT, 2 of 5 `pb22`, **1 ACCEPTED**. Packaged, NOT sent.

Filed in full as `PLAN.md` §8ar. Scripts `graft_embed_rescue.py`,
`build_graft_rescue.py`; data `graft_rescue_gate.csv`,
`graft_rescue_pb_authoritative.csv`, `rescue_pb_full400.csv`.

### The embed defect was REAL and is fixed

| compound | stage that won | `core_rmsd` | `pb22` | `d_cat` | accepted |
|---|---|---|---|---|---|
| `330` | 3 | **0.157 Å** | **1** | 6.016 Å | ✅ |
| `020` | 3 | 0.500 Å | 1 | **20.402 Å** | ⛔ off-site |
| `359` | 3 | **0.105 Å** | 0 | 5.976 Å | ⛔ clash |
| `373` | 3 | 0.968 Å | 0 | 5.832 Å | ⛔ clash + fidelity |
| `369` | 3 | 1.239 Å | 0 | 4.431 Å | ⛔ clash + fidelity |

⭐⭐ **All 5 built, where the production path built 0.** The diagnosis holds
exactly: **stage 1 (full core pinned, `maxAttempts=40`) still failed for all
five**, so the obstacle is genuinely over-constraint and not a thin attempt
budget. **Stage 3 won for all five** — free ETKDGv3 embed at 300 draws, then
rigid-body Kabsch of the whole core onto the donor — and two compounds reach
core fidelity of **0.105** and **0.157 Å**, within 2–3× of the hard-pinned
builds' 0.008–0.055 Å. ⭐ The mechanism named in the prereg is confirmed: the
donor core's internal geometry is a conformation the query's core can adopt, so
selecting for it beats forcing it.

### `020` was rejected by the filed rule with no judgement call

The prereg said: *"`020` is included because the trigger fired, but the
acceptance rule will reject it automatically if its mapped core lands outside
the active site, so no special case is needed and none is granted."* It passed
`pb22` and landed at **`d_cat` 20.402 Å** — far outside the 11.83 Å gate. ⭐ The
suspicion that its 22.9 Å `d_core` was a mapping artefact rather than a real
error is now measured: the core maps outside the pocket entirely.

### ⛔⛔ The clash ceiling bit exactly as priced

**3 of 5 die on `minimum_distance_to_protein`** (`369` also on
`volume_overlap_with_protein`) — §8ag's signature failure (7 of 7 there) and
§8ao's (0 of 4 and 0 of 5). The filed prior said *"expect roughly 2–3 of 5 to
pass `pb22`"* and the measured answer is **2 of 5**. ⭐ Note `359`: core fidelity
**0.105 Å**, the best in the set, and it still clashes. **A perfect graft does
not buy admissibility** — the obstruction is where the crystal core puts the
molecule inside a pocket folded around a different pose, which §8ao already
proved is not liftable from either side.

### Donor-pocket stop rule: fires against NOTHING, because the baseline fails it harder

The filed rule required gating each accepted pose in the **donor's** pocket.
`330` returns **15 clashing pairs** (`TYR161` 11, `GLY153` 4) and on its face
that looked like §8ao's donor-contradiction signature. ⛔⛔ **Running the
baseline against itself reversed the reading:**

| compound | REBUILT pairs | SHIPPED pose, same donor pocket | reading |
|---|---|---|---|
| `020` | 0 | 29 | rebuild better |
| `330` | **15** | **22** | rebuild better |
| `359` | 0 | 0 | tie |
| `369` | 80 | 84 | rebuild better |
| `373` | 0 | 0 | tie |

**In no case is the rebuild worse than the pose we currently ship.** For `330`
the donor pocket cannot host our shipped pose either, so the check does not
discriminate and the flag carries **no evidence against the rebuild**. ⭐ `369`
at 80/84 says that donor simply cannot host that compound at all. And the 11
`TYR161` pairs are a known-mobile sidechain (Idea 3 names its rotamer
explicitly), while `GLY153`'s 4 backbone pairs violate their limits by only
~18 % (2.00 Å against 2.44 Å).

⭐⭐⭐ This is §6's rule paying for itself a second time in two days: *when a
gate fires, run the baseline against ITSELF through the identical code path
before concluding anything.* Without the control I would have held the one
compound this arm produced.

### ⛔⛔⛔ Erratum: the arm's first gate passed everything, and it was my filter

The first gate reported **`pb18`/`pb22` 1 for all five**, which contradicted the
filed prior and was caught only when the full-400 re-gate failed `359`. Cause:
`PB_EXCLUDE_SUBSTR` is the **string** `'rmsd'`, and I wrote
`any(s in c for s in PB_EXCLUDE_SUBSTR)` — iterating a string yields its
characters, so `r`/`m`/`s`/`d` matched nearly every column name, the exclusion
emptied the check list, and `bad` was always empty.

**Three retyped-signature errors in one script**: this, `split_complex`
returning `(protein, ligand)`, and `ligand_mol` returning `(mol, err)`. All
three were available correct, 50 lines away, in `stratum_c_gate.py`. The gate
now **invokes `stereo_gate.py`** rather than reimplementing its filter, so there
is one instrument for this verdict.

### Prior vs outcome

Predicted **4–5 of 5 built** (got **5**), **2–3 of 5 `pb22`** (got **2**), and
**+0 to +2 on score with +0/+1 modal**. The build step beat the prior and the
clash ceiling matched it. ⚠️ The score prediction is untested. With **1**
compound shipped against a measured ~1-per-9 conversion rate, the honest
expectation is **+0**.

### Sequencing — packaged, NOT sent

`data/cofold_prod/submission_rescue` on base `submission_stratumc`: **1 swapped,
399 byte-identical**, `d_cat` 6.016 Å re-read off the assembled archive,
full-400 **`pb18` 400/400 and `pb22` 400/400**.
`openbind_bc1_rescue.zip`, md5 **`036e519fd9a1ef8eec0e5f9bc648a61d`**,
13,080,073 bytes, 400 flat members. Against the **live** entry
(`submission_corr9`) it differs in **9** files: `stratumc`'s 8 plus `330`.

⛔ **A 1-compound entry does not justify its own slot** (~50 % chance of even
landing in the scored 200, so ~0.5 expected compounds for one of ~20 remaining
slots). This archive exists so `330` rides along with `stratumc` rather than
alone. ⚠️ Branch if `stratumc` scores `S <= 144`: rebase onto
`submission_corr9` with `--base`.
