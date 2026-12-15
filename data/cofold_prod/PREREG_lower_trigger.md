# PREREG — Lower `d_core` trigger + the never-gated transplants (§8at)

Filed **2026-12-06**, before any pose is built, written or gated for this arm.
Nothing in this file was written after seeing a `pb22` verdict or a `d_cat`.

Live entry: `submission_corr9`, `S = 144`, `PB 200/200`, rank 16.
In flight: `openbind_bc1_rescue.zip` (21:03 UTC). Built, unsent:
`openbind_bc1_relief.zip` (base `submission_rescue`).

Instrument: `scripts/crystal_core_check.py --sub submission_relief`, written to
`data/cofold_prod/crystal_core_submission_relief.csv` (400 compounds, 338
measured, receptor fit median 0.31 Å / max 0.44 Å against a 2.5 Å gate).

---

## 0. ⛔⛔⛔ The arm splits in two, and they are reported SEPARATELY

Pooling them would let Group A's conversions launder Group B's risk, and the
two rest on **opposite** kinds of evidence. Any report of this arm that quotes
one combined count is wrong by construction.

| | Group A | Group B |
|---|---|---|
| what it is | compounds **no rule ever gated** | a **new, lower trigger** |
| n | 11 | 13 |
| `d_core` | 3.49 – 24.16 Å | 2.00 – 3.00 Å |
| poses | **already built** (`crystal_transplant.json`) | must be built |
| precedent | §8ap (+8 cand.), §8ar (+1) — a retired criterion's rejections | **none** |
| my prior | +0 to +2, **+0 modal** | **expected to fail its own resolution gate** |

---

## 1. Candidate sets, fixed by rule and asserted in code

Both sets are derived by the builder and **asserted** against the counts below;
a drift aborts rather than proceeding on a changed set.

### Group A — 11 compounds, `pb22` never read for any of them

Every one was dropped by a criterion that **could not carry information about
it**, which is the §8ap pattern ([[retire-a-criterion-rerun-its-rejections]]):

* **stratum C, outside §8ap's `n_clash == 0 AND frac >= 0.70` rule** (5):
  `247` (8.385 Å, frac 0.909, `n_clash` 2), `239` (8.308, 0.905, 2),
  `089` (4.285, 0.708, 11), `090` (4.279, 0.680, 10), `100` (4.212, 0.680, 17)
* **stratum `none` — 0 series partners, so the consistency check never RAN** (6):
  `111` (24.164, 0.609, 18), `346` (8.682, 0.600, 0), `333` (4.957, 0.667, 0),
  `026` (4.853, 0.778, 0), `112` (3.855, 0.619, 7), `319` (3.489, 0.600, 1)

⭐ `n_clash == 0` has been **14 of 14 predictive** of the `pb22` verdict across
§8ag and §8ap, so `346`, `333` and `026` are the predicted passers and
`319` (1), `247` (2), `239` (2) are the relief candidates.

⚠️ **`111` is filed as a candidate but expected to be excluded by the rules**,
exactly as §8ag's own prereg excluded it: `d_core` 24.164 Å at frac 0.609 is the
`020` regime, where §8ar measured the large `d_core` to be a **mapping
artefact** and `d_cat` landed at 20.402 Å. If `111` is rejected on `d_cat`, that
is the prereg working, not a surprise.

### Group B — 13 compounds, `2.0 <= d_core < 3.0` at `mcs_frac >= 0.6`, untreated

`354` (2.996 Å, frac 0.833), `362` (2.727, 0.909), `027` (2.606, 0.833),
`030` (2.525, 1.000), `357` (2.525, 0.727), `331` (2.493, 0.733),
`335` (2.410, 0.846), `045` (2.398, 1.000), `244` (2.244, 0.844),
`087` (2.159, 0.682), `025` (2.096, 0.733), `137` (2.062, 0.733),
`147` (2.052, 0.600)

"Untreated" = byte-identical to `submission_186`, so none has been replaced by
any arm. ⛔ `d_core` for an already-transplanted compound reads ~0 **by
construction** and must never be counted as a repair; the 20 treated compounds
are excluded by that test, in code.

---

## 2. ⛔⛔⛔ Group B must clear a RESOLUTION GATE before it is built or shipped

### The arithmetic that forces this, computed before the gate was designed

* Board: `S = 144` of 200 scored ⇒ **56 misses** in the scored 200.
* `frac >= 0.6`: 300 compounds; only **32** have `d_core >= 2.0 Å`; 100 get no
  crystal read at all.
* So ~**16** `d_core >= 2` compounds land in the scored 200. **Even if every one
  were a miss, that is 16 of 56 = 29 %.** ⇒ **At least 40 misses (71 %) have
  `d_core < 2 Å` or no crystal read.**

⭐⭐⭐ **`d_core` is therefore a WEAK positive predictor of missing, and the
2.0–3.0 Å band is its weakest end.** Of the 13, ~6.5 land in the scored 200; at
the archive's own 72 % base rate ~**4.7 of those are already hits**. Replacing
all 13 blind risks **−4.7** to gain at most **+1.8**. The band only breaks even
if it is roughly **twice as miss-prone** as the archive as a whole, which
nothing measured here establishes.

### The gate: the correction must exceed the method's own positional spread

⭐⭐ This is §8as's lesson run forwards instead of backwards — *match the
method's step size to the margin you are trying to close* — and §8ar's result is
the reason it bites: a transplant pins the **core** to 0.008–0.055 Å but its
**periphery is an unconstrained embed**, and `359` showed a 0.105 Å graft can
still be wrong where it matters.

**Test.** For each Group B candidate, build the transplant **`N = 8` times with
different embedding seeds** and measure, over the heavy atoms **outside** the
mapped core, the median pairwise RMSD between builds — the method's own
peripheral spread, `s_periph`. No threshold is crossed, no hit rate is read; it
is a continuous displacement, which is the instrument §8am/§8an established as
the sensitive one.

**KILL RULE, fixed now.** Let `s_med` be the median of `s_periph` over the 13.

* ⛔ **`s_med >= 2.0 Å` ⇒ GROUP B IS DEAD.** The spread then equals or exceeds
  the entire correction the band applies (2.00–3.00 Å), so a replacement is
  inside the method's own noise and cannot be distinguished from a coin flip
  against poses that are already 72 % likely to be hits. Do not build them for
  shipping, do not gate them, do not ship them. File the null and stop.
* ⚠️ **`1.0 <= s_med < 2.0 Å` ⇒ PARTIAL.** Admit only candidates whose own
  `d_core >= s_periph + 1.0 Å`, i.e. where the correction clears that
  compound's spread by a full Ångström. Report how many survive **before**
  reading any `pb22`.
* ✅ **`s_med < 1.0 Å` ⇒ Group B proceeds in full** to the same acceptance rule
  as Group A.

**My filed expectation: `s_med` lands at 1.0–2.5 Å and Group B FAILS or goes
partial.** The periphery is unconstrained, 4 of the 13 sit at `frac <= 0.73`
(so a third or more of the molecule is free), and the project has never
measured a peripheral spread below ~0.4 Å for anything. I am filing a numeric
prior so a 1.8 Å reading cannot be re-read as encouraging
([[convergence-gate-must-be-scaleful]]).

---

## 3. Build method (both groups)

Group A needs **no build**: the 11 poses exist in `crystal_transplant.json` and
are written with the **validated writer** `stereo_write_pdb.py`, the same path
§8ap used — never a fresh writer, and never trusting the stored sdf's
stereochemistry.

Group B, if it clears §2, is built with the **§8ar amended cascade**: free
ETKDGv3 at 300 draws then rigid-body Kabsch of the whole mapped core onto the
donor, evaluating **every** stage and selecting on the filed fidelity gate — not
stop-at-first-success, which §8ar measured to be ordered wrongly.

⭐⭐⭐ **`clash_relief.py` runs on BOTH groups BEFORE `pb22` is read.** This is
the standing instruction §8as produced and the single change that makes this arm
worth running: every transplant arm has lost ~half its builds to
`minimum_distance_to_protein` (§8ag 7 of 14, §8ar 3 of 5) and relief recovers
half of those. Relief keeps its **own** pre-registered ceilings, unchanged:
`MAX_ATOM_DISPL = 0.60 Å`, `MAX_RMSD = 0.25 Å`, `TARGET_REL = 0.80`. ⛔ A pose
that needs more displacement than that is a **new prediction**, not a relief,
and is rejected — `096` was refused over 0.004 Å and that ceiling is not moving
for this arm either.

---

## 4. Acceptance rule (filed before any gate runs)

A compound is accepted iff **all** hold:

1. `pb22 == 1` — read by **invoking `scripts/stereo_gate.py`**, never by a
   reimplemented filter ([[never-retype-a-call-you-can-copy]]: §8ar's
   `PB_EXCLUDE_SUBSTR` iterated the characters of the string `'rmsd'` and
   passed all five compounds).
2. `d_cat <= 11.83 Å`, computed by importing `stratum_c_gate.d_cat` — ligand
   **centroid** to the catalytic Ser OG, triad located **by motif**. Never
   re-derived.
3. `core_rmsd <= 0.50 Å` against the donor's mapped core.
4. Group B only: the §2 admission test for its tier.

`d_cat` is re-read **off the assembled archive**, not off the work directory.

---

## 5. Stop rules (fixed now; each aborts the arm or the group)

1. **Candidate drift** — either group's count differs from 11 / 13 ⇒ abort.
2. **Group B resolution kill** — `s_med >= 2.0 Å` ⇒ Group B dead (§2).
3. **Writer shortfall** — the validated writer produces fewer poses than
   candidates ⇒ report the exit text, do not substitute a writer.
4. **Full-400 re-gate** — the assembled archive must read `pb18 400/400` **and**
   `pb22 400/400`. ⛔ Never skip this because the per-compound gate said yes:
   that redundant check is the only reason §8ar's broken filter was caught.
5. **Change set == intended set**, by md5 against the base actually used, and
   the base is **named** in every count quoted ([[comparison-needs-one-instrument]]).
6. **Donor-pocket check is DIAGNOSTIC ONLY, with its null run first.** §8ar's
   version flagged `330` on 15 clashing pairs until the **shipped** pose
   returned 22 in the same pocket. It may not reject a compound unless the
   shipped pose is measurably better in the donor's own pocket.
7. **CIP codes unchanged** on every accepted pose, re-read off disk.

---

## 6. Priors, filed before any result

* **Group A: +0 to +2 compounds, +0 modal.** 11 candidates, ~3–6 expected
  admissible after relief, ~half land in the scored 200, and the measured
  conversion rate for this route is ~**1 per 9 shipped** (§8aq). ⚠️ Weaker than
  §8ap's 8: the `none` stratum means **zero** independent corroboration, and
  `089/090/100` sit at `frac 0.68–0.71` where the core is a weak positional
  judge.
* **Group B: most likely 0 compounds, because the resolution gate kills it.**
  If it goes partial, +0 to +1.
* ⚠️ **Neither group is non-negative on score.** Any replaced compound may
  currently be scoring under 1.5 Å, and for Group B that risk is the dominant
  term (~4.7 of 13 expected already hits).

## 7. Sequencing — this arm ships NOTHING ahead of what is queued

⛔ `openbind_bc1_rescue.zip` (21:03 UTC today) and then
`openbind_bc1_relief.zip` (2026-12-07 ~09:03 UTC) come first. Any archive from
this arm is built on **whatever is live when its slot comes**, with `--base`
named explicitly, and the change-set count re-quoted against that base. A
`--base` that no longer matches the live entry invalidates every count in the
outcome section.

---

## Outcome, 2026-12-06

Scripts `trigger_resolution.py`, `lower_trigger_gate.py`, `build_lower_trigger.py`;
data `trigger_resolution.csv`, `lower_trigger_gate.csv`, `lta_pb_full400.csv`,
`ltab_pb_full400.csv`; logs `lower_trigger_run.log`, `lower_trigger_relief.log`.

### §2's resolution gate: PASSED, and my filed prior was WRONG

| reading | median `s_periph` | tier |
|---|---|---|
| **as filed** (all measured) | **0.000 Å** | FULL |
| informative subset (≥5 peripheral heavy atoms, n=4) | **0.489 Å** | FULL |

✅ **Mechanism check first, as §6 requires:** the core pin holds at **0.000–0.003
Å**, so the peripheral number is interpretable rather than a botched apparatus.
And the seed knob demonstrably **binds** — 4 of 10 compounds show non-zero
spread (`354` 2.950, `244` 1.042, `137` 0.732, `147` 0.247 Å), so a 0.000
reading is convergence, not a patch that failed to take.

⛔ **I filed "`s_med` lands at 1.0–2.5 Å and Group B FAILS or goes partial." It
did not — both readings cleared the 1.0 Å line.** The transplant is far more
reproducible than I predicted. Filing the numeric prior is what makes this
legible as a wrong prediction instead of a success.

⚠️ **Disclosed limitation, not a changed rule:** `s_periph ≈ 0` over a 1–4 atom
periphery is near-automatic — the §8as lesson that *a null which cannot fail is
not a control*. 6 of 10 compounds are in that regime. The filed median is
reported as filed; the ≥5-atom subset is what carries information. Both agree,
so the ambiguity changes no action. ⭐ The **per-compound** rule
(`d_core >= s_periph + 1.0`) was applied regardless, which is stricter than the
FULL verdict requires and can only shrink the shipped set.

### Two pre-registered rules fired on their own, before any `pb22`

* ⛔ **`354` REJECTED by the resolution rule**: `s_periph` **2.950 Å** against a
  2.996 Å correction — margin **+0.046 Å**. The method's own noise eats the
  entire repair. This is the single compound §2 was written to catch.
* ⛔ **`045` REJECTED on core fidelity**: `core_rmsd` **0.845 Å** against the
  filed 0.50 Å ceiling. At `frac 1.000` the whole molecule is core and the
  cascade cannot seat it — which also explains why the *old* cascade failed it
  outright (0 of 8 builds).

### Result — the groups are NOT pooled

| | candidates | gated | `pb22` pre-relief | relieved | **accepted** |
|---|---|---|---|---|---|
| **Group A** | 11 | 11 | 3 | 1 | **4** — `026`, `319`, `333`, `346` |
| **Group B** | 13 | 11 | 5 | 3 | **8** — `025 030 137 244 331 335 357 362` |

⭐⭐ **`n_clash == 0` is now 17 of 17 predictive.** It named `026`, `333`, `346`
as Group A's passers *before* PoseBusters ran. All three passed.

⭐⭐ **Relief took the arm from 8 to 12** (`319` in A; `331`, `335`, `357` in B)
— the standing §8as instruction paying off on its first real application. ⛔ But
see the erratum below: it nearly did not run at all.

⚠️ **All 14 failures are `minimum_distance_to_protein`, nothing else.** That is
the **seventh** independent dataset for this check (§8ag 7/7, §8ao 0/4 and 0/5,
§8ar 3/5, §8as, now 14/14). ✅ CIP codes re-read off disk: **12 of 12 unchanged**
(stop rule 7).

### ⭐⭐⭐ The arm's most reusable product: relief's success is PREDICTABLE, free

The worst clash deficit, computable from pose + receptor in milliseconds,
separates relief's outcome **perfectly** on these 14:

| worst deficit | n | relief vs the 0.60 Å ceiling |
|---|---|---|
| 0.072 – **0.426 Å** | 5 | **all 5 fit** |
| **0.621** – 1.925 Å | 9 | **all 9 exceed** |

⭐ And it agrees with §8as's independent 10: lifted-and-within were 0.136 /
0.239 / 0.286 Å, while `096` at **0.506 Å** missed the ceiling by 0.004 Å.
**Across 24 compounds the threshold is ~0.45–0.50 Å worst deficit.** Compute it
*before* spending relief, and before counting a compound as a candidate at all.

### ⛔⛔⛔ ERRATUM — relief silently did not run on the first pass

The first run reported **"relief contributed: nothing"** with *"pose unreadable
for relief"* on all 14 clash failures. Four retyped signatures in one block,
each with a correct call site inside `clash_relief.py`:

1. `read_lig(pdb, template)` takes a **mol template**; I passed a SMILES string.
2. `protein_atoms` returns `(P, ELEMENTS)`; I bound it to `(P, rp)` and fed
   element strings in as van der Waals radii.
3. `relieve` returns **four** values `(out, hist, dmax, drms)`; I unpacked three.
4. `Chem.MolFromMolFile` on a `.pdb` returns `None` — the dead first line that
   made every compound look unreadable.

⛔ **This is §8ar's lesson repeating in the same project, by me, three weeks of
findings later** — and it would have been invisible as a *null* ("relief adds
nothing here") rather than as an error. It surfaced only because the arm's
entire premise was that relief converts, so "contributed nothing" was
implausible on its face. ⭐ **When a step you predicted would help reports
exactly zero effect, suspect the wiring before the hypothesis.**

### Archives — BOTH built, NEITHER sent

Base **`submission_relief`** for both. ⚠️ `submission_relief` is itself stacked
on `submission_rescue`, and **neither has been sent yet**.

| archive | swap | vs base | vs `rescue` | vs `corr9` | `pb18`/`pb22` | md5 |
|---|---|---|---|---|---|---|
| `submission_lta` | 4 | 4 | 6 | 15 | **400/400** | `cc1951732aa1f89698826bdc9fd8c3ca` |
| `submission_ltab` | 12 | 12 | 14 | 23 | **400/400** | `ba5718d017d878ab373dd7085c0d3383` |

`openbind_bc1_lta.zip` (13,079,134 B) and `openbind_bc1_ltab.zip`
(13,078,047 B), 400 flat members each, `d_cat` worst 9.857 Å.

### Decode rule, fixed before any row exists

Earliest slot is **2026-12-07 ~21:03 UTC**, after both queued entries are read.
⚠️ At 15 (A) or 23 (AB) files against `corr9` these entries mix three or four
arms; **per-arm attribution is already gone** — size any delta by total shipped
÷ ~9, never by arm.

* **Group A only (4 files):** `S` +1 or more ⇒ the retired-criterion route
  converts a **third** time (§8ap, §8ar, here) and is the project's one
  reproducible lever. `S` unchanged ⇒ consistent with the ~1-per-9 rate at n=4;
  not evidence against.
* **A+B (12 files):** ⛔ `S` **falling** is the outcome to watch for and the
  first real evidence that a trigger below 3.0 Å is **net negative**. Revert to
  the base and close the lower-trigger family. `S` +1 to +2 ⇒ the band is at
  worst neutral; `S` +3 or more ⇒ the lower trigger converts and the remaining
  untreated band is worth building.
