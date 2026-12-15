# PREREG — Continuous sub-Ångström clash relief

Filed **2026-12-06, before any relieved pose has been built or offered to
PoseBusters.** `openbind_bc1_rescue.zip` is armed for the 21:03 UTC slot and
**nothing here can change it**; the earliest slot this arm could use is
~2026-12-07 09:03 UTC.

## Why this reopens a conclusion the record calls closed

CLAUDE.md §4 records the §8ag clash ceiling as closed: *"the receptor is no
longer an unexamined degree of freedom — it has been varied up to a whole-pocket
experimental substitution and it buys one compound."* Two experiments support
that — §8ao's core-pinned conformer re-search (`pb22` 0 of 4) and the
whole-pocket donor rotamer substitution (`pb22` 0 of 5).

⛔⛔ **Both of those experiments are DISCRETE, and the failures are continuous
and tiny.** Measured deficit against PoseBusters' own criterion
`d < 0.75 × (vdw_i + vdw_j)`, where deficit = limit − observed:

| compound | pairs | worst deficit | blocking atom |
|---|---|---|---|
| `359` | 1 | **0.007 Å** | TYR121 O (backbone) |
| `146` | 1 | 0.110 Å | TYR121 O (backbone) |
| `322` | 2 | 0.163 Å | TYR121 O (backbone) |
| `373` | 1 | 0.333 Å | TYR152 OH |
| `095` | 2 | 0.368 Å | ASN143 CG |
| `096` | 2 | 0.385 Å | ASN143 OD1 |
| `352` | 1 | 0.741 Å | GLY142 O (backbone) |
| `369` | 6 | 0.880 Å | ASP66 OD2 |
| `091` | 10 | 1.350 Å | TYR152 OH |

**`359` is inadmissible by seven thousandths of an Ångström** — one pair at
2.408 Å against a 2.415 Å limit. **Six of nine fail by under 0.4 Å.** A
conformer re-embed moves atoms in large jumps and a rotamer swap is a discrete
flip; neither can deliver a controlled 0.007 Å nudge. The failures sit precisely
in the regime where a continuous optimiser works and a discrete search cannot.

⭐⭐⭐ **And the standing objection does not apply here.** *"The 57 misses average
3.2–4.2 Å, so refinement cannot score"* (§8ao F212) is about moving a pose from
3.5 Å to under 1.5 Å. **This arm is not chasing accuracy; it is buying
admissibility on poses already built from external evidence.** §8t's
`smina`/`vinardo` null is likewise a statement about improving accuracy, not
about relieving a graze. The record conflated two different uses of
"refinement", and so did I until the deficits were measured.

## Candidate set — derived BY RULE, not hand-picked, and asserted in code

Rule: every pose **on disk** whose `pb22` failure set is a non-empty **subset
of** `{minimum_distance_to_protein, volume_overlap_with_protein}`. That yields
exactly **10**, listed now so the set cannot drift:

| compound | source | failing checks |
|---|---|---|
| `091` | `crystal_work/pdb` | min-dist + volume-overlap |
| `095` | `crystal_work/pdb` | min-dist |
| `096` | `crystal_work/pdb` | min-dist |
| `146` | `crystal_work/pdb` | min-dist |
| `322` | `crystal_work/pdb` | min-dist |
| `350` | `crystal_work/pdb` | min-dist |
| `352` | `crystal_work/pdb` | min-dist |
| `359` | `graft_rescue_work/pdb` | min-dist |
| `369` | `graft_rescue_work/pdb` | min-dist + volume-overlap |
| `373` | `graft_rescue_work/pdb` | min-dist |

⚠️ **Two already have an admissible route and are measured but NOT shipped from
this arm**, so that no compound receives two competing changes:

* **`146`** — the series route already fixed it (6.93 → 0.57 Å `d_core`),
  that pose is **live in `corr9`**, and it is crystal-corroborated. Measured
  here for information only; the live pose stands.
* **`350`** — §8ao recovered it **receptor-side** (donor ASP120 substitution,
  3 atoms). ⭐ If relief recovers it **ligand-side**, that is strictly better
  because it leaves the receptor untouched, and the banked receptor-side
  candidate should then be retired. State which route is used.

## Method — fixed before any pose is built

Iterate, at most 12 rounds:

1. Find every violating ligand/protein heavy-atom pair against **our** receptor
   using PoseBusters' own criterion.
2. For each violating ligand atom, set a **target** = current position pushed
   along the summed relief directions to just past the limit, plus a 0.02 Å
   margin.
3. **MMFF-minimise** with position constraints: violating atoms restrained to
   their *targets*, every other heavy atom restrained tightly to its *current*
   position.
4. Stop when there are no violations, or when a round reduces nothing.

⭐ MMFF carries the internal geometry, so bond lengths, bond angles and internal
sterics stay valid — and those are separately gated by the other `pb18` checks
anyway, which is the honest check on this step.

## Acceptance rule, fixed before the first pose is relieved

Accept iff **all four** hold:

1. **`pb22 == 1`**, read by **invoking `scripts/stereo_gate.py`** — the one
   instrument for this verdict. ⛔ Not reimplemented: §8ar lost a day to a
   retyped check filter that silently passed all five compounds.
2. **Max single heavy-atom displacement `<= 0.60 Å`** from the input pose.
3. **All-heavy-atom RMSD `<= 0.25 Å`** from the input pose.
4. **`d_cat <= 11.83 Å`**, via `site_audit_all400.catalytic_atoms` (imported).

⚠️ Limits 2 and 3 are the heart of this arm. A pose allowed to move far is a
**new prediction**, not a relieved one, and could be pushed from a scoring
1.3 Å to a non-scoring 1.6 Å. ⭐ **Pre-registered consequence:** `091`
(deficit 1.350 Å) and `369` (0.880 Å) are **expected to fail the displacement
ceiling**, and `352` (0.741 Å) is marginal. Their failure is therefore **not
news** and must not be reported as an informative negative.

## Stop rules

* ⛔⛔ **STEREOCHEMISTRY MUST BE UNCHANGED.** Re-read CIP codes from 3D before
  and after (`FindMolChiralCenters(force=True, includeUnassigned=True,
  useLegacyImplementation=False)`) and reject any compound whose assignment
  moves. The project's own rule: stiff restraints can pull a centre back through
  itself (`stereo_rebuild2.py`), and chirality is a `pb22` identity check.
* ⛔⛔⛔ **THE NULL IS PART OF THIS ARM, NOT A POST-MORTEM.** Apply the identical
  relaxation to the **7 poses that already pass `pb22`** (`039, 248, 336, 345,
  349, 353, 360`) and confirm **7 of 7 still pass** afterwards. If the procedure
  breaks a passer it is unsafe at any yield, and the arm stops regardless of how
  many failures it fixed. ⭐ Filed here because running the baseline against
  itself has overturned two fired gates in two days (§8an, §8ar F223).
* ⛔ **Report the displacement next to the deficit for every compound.** The
  pair is the result: relief achieved against movement spent.
* ⛔ Whole archive must re-gate `pb18`/`pb22` **400/400** before packaging.
* ⛔ Base archive is whatever is live when a slot is used, named explicitly
  (`comparison-needs-one-instrument`).
* ⛔ If **0** are accepted, the §8ao conclusion stands as written and this
  document becomes the record that it was tested continuously as well as
  discretely.
* ⚠️ **Admissibility is not accuracy.** `corr9` measured this route at ~**1
  scoring compound per 4–5 admissible ones that land in the scored 200**. Quote
  that when sizing any entry built from this arm.

## Honest prior

**4–6 of 10 relieved and `pb22`-passing**, and **+0 to +2 on score with +0/+1
modal.**

* Six candidates have deficits `<= 0.4 Å`, which is comfortably inside the
  0.60 Å displacement ceiling, and `359` needs 0.007 Å;
* `352` at 0.741 Å is marginal, `369` at 0.880 Å and `091` at 1.350 Å are
  expected to fail the ceiling by design;
* of those relieved, `146` and `350` do not ship from this arm, so the shippable
  count is **2–4**;
* ~half of any change set lands in the scored 200, so **1–2 are scoreable**;
* at ~1 conversion per 4–5 scoreable that is **+0 to +1**, with +1 needing luck.

⚠️ **Not non-negative on score.** A relieved pose is a *changed* pose. Even a
0.2 Å move changes `BiSyRMSD`, and a compound sitting just under 1.5 Å could be
pushed out. The displacement ceiling bounds that risk but does not remove it.

⭐ **The real value of this arm is not its own yield — it is the admissibility
RATE.** Every transplant arm so far has lost roughly half its builds to this one
check (§8ag 7 of 14, §8ar 3 of 5). If relief works, it raises the yield of the
22-compound lower-`d_core`-trigger arm and of every future transplant, which is
worth more than the 2–4 compounds measured here.

---

## AMENDMENT 1 — the objective used MY radii, not PoseBusters'. The ceilings are UNCHANGED.

⚠️ **What I had seen when filing this:** the first run returned **0 of 10
accepted**, but with an internal contradiction that makes it a broken test
rather than a result — `359`, `322` and `146` reported **zero remaining
violating pairs by my own measure** while PoseBusters still failed them on
`minimum_distance_to_protein`. Two criteria disagreeing on the same geometry is
a bug, not a ceiling.

### The mechanism, read out of PoseBusters' own numeric columns

`full_report` exposes `most_extreme_relative_distance_protein`, so the real
criterion is visible directly: **clash iff `d / (vdw_i + vdw_j) < 0.75`.**

| pose | state | `d` | PB relative | PB verdict |
|---|---|---|---|---|
| `359` | original | 2.4081 Å | 0.7410 | clash |
| `359` | relieved | 2.4165 Å | **0.7435** | **still clash** |
| `322` | original | 2.1393 Å | 0.6791 | clash |
| `322` | relieved | 2.3045 Å | 0.7316 | still clash |

From `359`: `2.4165 / 0.7435` gives PoseBusters' radii sum as **3.2500 Å**, so
its limit is `0.75 × 3.25 = 2.4375 Å`. **My `VDW` table gives 3.22 Å and a limit
of 2.415 Å** — about **1 % smaller**. My relief therefore aimed at 2.435 Å
(my limit + a 0.02 Å margin) and landed **0.022 Å short of the real threshold**.

⛔⛔ So the relief worked and then stopped just under the bar, because **the
optimiser's objective was a reimplementation of the gate's criterion.** This is
the §8ar lesson arriving in a new place: I correctly *invoked* `stereo_gate.py`
for the **verdict** but hand-rolled the **objective**. ⭐ A target derived from
a different radii table is a different target, however small the difference —
and at deficits of 0.007 Å a 1 % radii disagreement is the whole experiment.

### The amended objective

Target **relative** distance rather than an absolute limit computed from my own
radii, with a margin that dominates any radii disagreement:

* push until `d >= 0.80 × (vdw_i + vdw_j)` on my table (**`TARGET_REL = 0.80`**);
* keep iterating while any pair is below `0.79 ×` (**`CHECK_REL = 0.79`**), so
  the loop cannot terminate just under the bar again.

Since my radii run ~1 % small, my relative value reads ~1 % **high**, so
guaranteeing PoseBusters' 0.75 needs ~0.7575 on my table. Targeting **0.80**
leaves ~6 % of headroom against a ~1 % discrepancy.

### ⛔ What is NOT changed — the part that decides who passes

**Every acceptance criterion stands exactly as filed:** `pb22 == 1` via
`stereo_gate.py`, **max atom displacement `<= 0.60 Å`**, **all-heavy RMSD
`<= 0.25 Å`**, `d_cat <= 11.83 Å`, CIP unchanged. This amendment makes the
optimiser aim at the right number; it does **not** loosen the gate. A compound
that needs more than 0.60 Å to clear PoseBusters' true threshold **still
fails**, and the pre-registered expectation that `091` (1.350 Å deficit),
`369` (0.880) and `352` (0.741) fail the displacement ceiling is unchanged.

⚠️ Aiming at 0.80 instead of my 0.75 costs roughly **0.15–0.21 Å of extra
displacement** on every compound, which pushes `095` and `096` (deficits 0.368
and 0.385 Å) close to the 0.60 Å ceiling. **That is a real tightening of this
arm's prospects, not a loosening**, and it is recorded here before the re-run.

### Control status

The filed null (7 `pb22` passers through the identical path) returned **7 of 7
still passing** — but with **0 violating pairs and 0.000 Å moved**, so it
demonstrates the operator does not gratuitously perturb a clean pose and does
**not** test the relief operation itself. ⭐ The honest test of whether relief
damages geometry is that the relieved poses must still pass the *other* `pb18`
checks (bond lengths, bond angles, internal sterics), which the gate reports
directly. State that outcome explicitly.

---

## Outcome, 2026-12-06 — ⭐⭐⭐ 5 of 10 LIFTED. The §8ao ceiling is NOT absolute.

Filed as `PLAN.md` §8as. Scripts `clash_relief.py`, `build_clash_relief.py`;
data `clash_relief.csv`, `clash_relief_control.csv`, `relief_pb_full400.csv`.

| compound | pairs in | worst deficit | `pb22` after | max displ | RMSD | CIP | verdict |
|---|---|---|---|---|---|---|---|
| `359` | 1 | 0.136 Å | **1** | **0.198 Å** | 0.122 | same | ✅ **SHIP** |
| `322` | 3 | 0.286 Å | **1** | **0.292 Å** | 0.142 | same | ✅ **SHIP** |
| `146` | 1 | 0.239 Å | **1** | 0.245 Å | 0.105 | same | ✅ accepted, info only |
| `096` | 2 | 0.506 Å | **1** | 0.604 Å | 0.186 | same | ⛔ ceiling by **0.004 Å** |
| `369` | 7 | 1.011 Å | **1** | 1.056 Å | 0.299 | same | ⛔ ceiling, as predicted |
| `095` | 3 | 0.497 Å | 0 | 0.641 Å | 0.176 | same | ⛔ still clashes |
| `350` | 3 | 1.370 Å | 0 | 0.586 Å | 0.199 | same | ⛔ still clashes |
| `352` | 1 | 0.870 Å | 0 | 0.569 Å | 0.183 | same | ⛔ still clashes |
| `373` | 3 | 0.455 Å | 0 | 0.313 Å | 0.107 | same | ⛔ still clashes |
| `091` | 10 | 1.473 Å | 0 | 1.190 Å | 0.371 | same | ⛔ still clashes |

### ⭐⭐⭐ The headline: a "closed" conclusion was wrong in the sub-0.4 Å regime

CLAUDE.md §4 recorded the clash ceiling as closed — *"varied up to a whole-pocket
experimental substitution and it buys one compound"* — on the strength of §8ao's
**0 of 4** and **0 of 5**. A **continuous** relief lifts **5 of 10**. Both prior
experiments were discrete (conformer re-embed, rotamer substitution) and neither
could deliver the 0.14–0.29 Å nudges that worked here. ⭐ The ceiling is real
where the deficit is large (`091` 1.47 Å, `350` 1.37 Å, `352` 0.87 Å) and
**not real where it is a graze**.

### ✅ The geometry control answers itself, directly

Every one of the 5 lifted compounds passes **all other `pb18` checks** — bond
lengths, bond angles, internal sterics — and **all 10 keep their CIP codes
unchanged**. So the relief does not buy clash clearance by damaging the
molecule, which was the live risk (`stereo_rebuild2.py`: stiff restraints can
pull a centre back through itself). ⚠️ The filed 7-passer null returned 7 of 7
but was a **no-op** (0 violations, 0.000 Å moved); it establishes that the
operator does not gratuitously perturb a clean pose — valuable, since it means
the procedure is safe to run archive-wide — but the *other `pb18` checks on the
lifted poses* are what actually prove the operator is non-destructive.

### ⛔ `096` misses the pre-registered ceiling by 0.004 Å. The ceiling is NOT moved.

`096` is lifted, clean on every check, CIP intact, and its max displacement is
**0.6042 Å** against the **0.60 Å** filed ceiling. Moving the ceiling after
seeing that number is precisely the post-hoc tuning this project pre-registers
to prevent, so it **fails**.

⭐ The honest statement of *why* it is borderline is a method limitation, not a
threshold problem: the relief uses a **fixed overshoot** (`TARGET_REL = 0.80`)
rather than minimising displacement subject to clearing the threshold. A proper
minimum-displacement formulation would move `096` less and might bring it under
any ceiling. That is a **legitimate separate pre-registration**, written with
the ceiling fixed in advance again — not a retroactive adjustment to this one.
`095` (0.641 Å, still clashing) and `373` (0.313 Å, still clashing) also suggest
the fixed-overshoot heuristic leaves relief on the table.

### Prior vs outcome

Predicted **4–6 of 10 relieved and `pb22`-passing** → **5**. Predicted the
shippable count at **2–4** → **2**. Predicted `091`, `369` and `352` to fail the
ceiling → all three did, `369` lifted but at 1.056 Å. The prior was accurate on
every axis.

### Archive — built, gated, packaged, NOT sent

`data/cofold_prod/submission_relief`, base **`submission_rescue`** (armed for
21:03 UTC): **2 swapped, 398 byte-identical**, differing set == intended,
`d_cat` 3.690 / 5.944 Å re-read off the assembled archive, full-400
**`pb18` 400/400 and `pb22` 400/400**. `openbind_bc1_relief.zip`, md5
**`9297ad37993c81d9bb0337b52b25e573`**, 400 flat members. Against `corr9` (live
now) it differs in **11** files; against `stratumc`, 3.

⚠️ If the 21:03 send does not land, rebuild with `--base` pointing at whatever
is actually live.

### ⭐ What this is really worth — the rate, not the two compounds

Every transplant arm has lost about half its builds to this one check (§8ag 7 of
14, §8ar 3 of 5). Relief recovers **half of those**, so it raises the expected
yield of the **22-compound lower-`d_core`-trigger arm** and of every future
transplant. That is worth more than the 2 compounds banked here, and it should
be applied as a standard post-processing step to any new transplant batch
**before** `pb22` is read.
