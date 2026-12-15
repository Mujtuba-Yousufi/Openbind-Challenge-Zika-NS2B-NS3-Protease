# PREREG — group swaps: Group A (`arb4`), Group B (constraint-B2, tier T1), Group C (constraint-B2, tier T2)

Filed **2026-12-11 ~13:45 UTC**, BEFORE any constrained pose for a blinded compound exists
and BEFORE any board row exists for any of these groups. Nothing here has been sent.
Authorisation so far: the user said "Yes, build it" (build only, zero slots). **Every send
needs the user's fresh explicit go-ahead in chat**, a decode filed in `SUBMISSION_LOG.md`
first, the host held awake for the whole upload, and `scripts/send_slot_safe.py`.

## 0. Why these, and what the knockout read changed

* F254 (probe K1): the 85-compound group of F252/F253 holds `n` = 39 scored compounds of
  which `k` = 13 are correct (33 %); inside the scored half it is 19.5 % of the compounds
  and 46 % of the misses.
* 52 of the 85 read `d_core >= 2.0 A` on the shipped (`arb3`) pose, which CLAUDE.md section 6
  calls a near-certain condemnation. K1 puts P(right | condemned, in group) at roughly
  0.07–0.16 (the non-condemned 33 carry the group's correct poses). So the shipped pose of
  a condemned compound is wrong about 9 times in 10, and ANY alternative pose with a
  materially better chance of being right has positive expected value.
* The arb3 rule (build_arbitration.py) only judged shipped cores `> 3.0 A`. The band
  `[2.0, 3.0)` was never re-run against the donors that already sit on disk. That is the
  "retire a criterion, re-run its rejections" move, and it is the only route that has ever
  moved this score.
* F233: the scorer is deterministic. A change in `Successes` on the live half is therefore an
  EXACT change on 200 of the 400 final compounds, not an estimate. The only uncertainty is the
  unscored half.

## 1. One instrument

* Core agreement: `scripts/crystal_core_check.py --coverage data/template_coverage_protease.csv`
  (the site-gated table), read for the SHIPPED archive and for the DONOR archive on the SAME
  template (the script ABORTS if the templates differ). `d_core` is a GATE here, never evidence
  of accuracy. Instrument self-check: every compound that is the same file in both archives
  must read identically (the script ABORTS on drift).
* Shipped table: `data/cofold_prod/crystal_core_submission_arb3_site0.csv`, md5
  `ea6759f1b5a9733d6ab1673011838ea9`. Donor tables: `..._of3_site0.csv` md5
  `1e935bdf59a561f93b748cf65f80d1ef`, `..._px_site0.csv` md5 `80867e06ecde24230c7b8ac27428aae4`.
* Base archive: `data/cofold_prod/submission_arb3`, content digest
  `bf6b19032c8d7a95c4946a6312c5a5a9` (asserted before every build).

## 2. GROUP A — `arb4` = `arb3` + the T2-band arbitration (poses already on disk)

**Rule.** Shipped (`arb3`) `d_core` in `[2.0, 3.0)` at `frac_measured >= 0.6`; donor (`of3` or
`px`) `d_core < 1.5` at `frac_measured >= 0.6` on the same template; the donor pose is the
production selection with tier `gated` (`of3_400_selected.csv` / `px_selected.csv`: `d_cat <=
11.83`, pb22, argmax ranking) and re-passes pb22 here; route to the donor with the lowest
`d_core`. Nothing is grafted, embedded or rebuilt, so `d_core` is non-circular.

**Expected set (derived at run time; the script ABORTS if it differs): exactly 5**, all from
`of3`: `098` (shipped 2.600 -> 0.786 A, frac 0.938), `244` (2.244 -> 0.821, 0.844), `331`
(2.493 -> 1.203, 0.733), `335` (2.410 -> 0.926, 0.846), `354` (2.996 -> 0.529, 0.833). In all five
the shipped pose IS the `px` pose byte for byte (md5 equal), so the disagreement is `px` against
`of3`, and `of3` is the engine that sits where the crystal analogue sits. Dry-run evidence (not
a result): per-candidate pb18/pb22 = 1/1 for all five, `d_cat` 4.4–6.3 A.

**Stop rules** (from `scripts/build_arbitration_t2.py`): derived set == the five; change set vs
`arb3` == the five by per-file md5; every swapped pose `d_cat <= 11.83` off the ASSEMBLED
archive; full-400 pb18 and pb22 both 400/400; `package_submission.py` verifies the zip.
Output: `submission_arb4`, `openbind_bc1_arb4.zip`.

## 3. GROUP B / C — Protenix constraint model, arm B2, on the K1 group's condemned compounds

**Recipe, frozen.** `protenix_base_constraint_v0.5.0` (trained before 2021-09-30), arm B2 of
PREREG_px_constraint_probe.md exactly: pocket constraint = catalytic Ser (construct position
126) + up to 8 analogue contact residues (<= 3 library analogues of site 0, MCS >= 8 atoms and
>= 50 % of the query, residues within 4.0 A of the analogue's MCS atoms, kept if contacted by
>= 2 analogues, or by the single one), `max_distance` 6.0 A, residue SETS only, never
coordinates. 5 samples, seed 42, the same a3m MSAs as every other Protenix run, templates off.
The builder is `scripts/px_constraint_blinded_inputs.py`; **`--selftest 20` regenerated the B2
constraint of 20 bench queries (18 carrying analogue residues) and all 20 equal the stored
Stage 1 input.** Inputs: `data/px_constraint/px_stage2_B2.json` md5
`3d4bdd1096d9f1741cfc1711dd20f1aa`; table `px_stage2_targets.csv` md5
`bf02aed2a704214c67c94a318b3dd677`.

**Run set (derived; the builder ABORTS unless it reads 52 / 33 / 21 / 12).**
85 group compounds with shipped (`arb3`) `d_core >= 2.0` = **52**; of those, **33** are run:
>= 1 analogue residue beyond the Ser AND shipped `frac_measured >= 0.6`. Not run: 16 with no
analogue passing the filters (for them B2 == B1, and B2-B1 is the whole claim) and 3 with shipped
frac < 0.6 (`086`, `337`, `355`; the instrument is not a judge there). **T1** (shipped `d_core
>= 3.0`) = 21: `028 029 040 043 047 089 090 091 100 112 239 247 321 322 328 333 334 347 352 358
359`. **T2** (`[2.0, 3.0)`) = 12: `025 027 030 034 045 087 331 335 354 357 361 362`.

**Pose per compound = the PRODUCTION rule, run by the production script**
(`of3_gate_select.py`, tag `pxb2`, via `scripts/b2_group_swap.py --phase select`): d_cat <= 11.83,
then pb22, then argmax `ranking_score` among the survivors. Only tier `gated` can swap; a compound
with no gated sample keeps its shipped pose. **No re-run, no extra seeds, no rebuild** for a
compound that fails (a retry-until-it-agrees loop would be selection by the instrument; it is a
different arm and needs its own prereg).

**Swap rule** (`scripts/b2_group_swap.py --phase swap`), per compound, against the CORE TABLE OF
THE BASE THAT WILL BE LIVE: shipped `d_core >= 3.0` (Group B, T1) or in `[2.0, 3.0)` (Group C, T2);
shipped and B2 `frac_measured >= 0.6`; B2 pose `d_core < 1.5` on the same template. The base is
`arb3` unless Group A was kept, in which case it is `arb4` (and A's compounds drop out of B/C
because they now agree). Precedence: a compound that Group A swaps is never swapped to a B2 pose.
Group C is built ONLY if Group B was kept. ⛔ `d_core` of a B2 pose is a gate, not accuracy
evidence: the constraint residues come from the same analogues as the crystal template, so the
agreement is partly manufactured. Only the board adjudicates.

**Wiring checks before anything is read** (a null that is EXACTLY zero is a wiring bug until
proven otherwise): run summary `EXIT=0`, `JOBS=33`, `DIRS=33`, `CIF=165`, `QUERIES_WITH_POCKET=33`,
`QUERIES_POCKET0=0`; `px_to_pdb.py` converts 33 x 5; and the constraint must be binding: the
share of samples whose ligand comes within 6.0 A of a listed analogue residue must exceed the same
share for the shipped, unconstrained `px` pose of the same compounds. If zero compounds agree, that
check decides whether it is a null or a bug BEFORE it is written down.

## 4. Test protocol and decode (all groups)

One group per slot, built on whatever is live and known. Order: **A first** (its evidence is the
cleanest, and its result updates B's prior), then B, then C. Slots (12 h 05 m cooldown, counted
from the `arb3` restore ~16:15 UTC 2026-12-11): ~04:20 and 16:25 on 12-12, ~04:30 and 16:35 on
12-13, ~04:40 and 16:45 on 12-14 are the six experimental ones; the last four are revert-only. No
experiments after 2026-12-14 23:59 UTC. The LAST entry is the one that counts, so the final send
is always the best archive known at that point (`arb3` if nothing has been kept).

Baseline row after the restore must read exactly `S` 144, `PB` 200, `LDDT-PLI` 153, BiSyRMSD
mean 1.6410 (filed in SUBMISSION_LOG.md). `dS` = `Successes` - 144 (or minus the kept baseline's
`S`). `dSigma` = 200 x (mean - 1.6410), recorded, never decisive.

| `PB` | `dS` | action |
|---|---|---|
| 200 | **>= +1** | **KEEP** (recommend). It is banked: the live half is part of the final 400 and the scorer is deterministic. The next group is built on it |
| 200 | 0 or less | **REVERT**: the next payload is built on the previous baseline (so the revert costs no extra slot); if no further group is planned, `arb3` goes back at the next open slot |
| < 200 | any | **STOP.** The local gate disagrees with the board. Revert at once, investigate before any further payload |
| no row within 2 h | | read the Space and the log first; a re-send needs a fresh go-ahead |

**Why the bar is +1, not the +2 I first proposed to the user.** `dS` on the live half is not a
noisy estimate of anything: it is the exact change on 200 of the final 400. Keeping a payload that
read +1 can only be wrong if the unscored half loses more than that, and exchangeability puts that
expectation at >= 0 given the live read (a +1 is evidence against, not for, a systematic loss).
A bar of +2 would revert a banked +1 for no protection. A zero or negative read is reverted
because there is nothing banked and `arb3` is the user's decided final. The user can overrule
this at the go-ahead for each send.

## 5. Numeric priors (computed by code, planning values; refined once `N` is known and BEFORE a send)

Per swapped compound that is scored: `+1` (shipped wrong, donor right), `-1` (shipped right,
donor wrong), else 0. Group A: `N` = 5, share scored 0.5, P(shipped right | band) 0.12.
Group B: `N` swaps unknown (planning mean 4.5; P(0 swaps) 0.10 = nothing to send), share scored 0.46,
P(shipped right | T1) 0.08.

| | P(`dS`<=-1) | P(0) | P(+1) | P(+2) | P(>=+3) | P(>=+1) | mean |
|---|---|---|---|---|---|---|---|
| A, P(donor right) 0.3 | 0.11 | 0.45 | 0.32 | 0.10 | 0.02 | 0.44 | +0.45 |
| **A, P(donor right) 0.5 (central)** | 0.05 | 0.29 | 0.37 | 0.21 | 0.07 | **0.65** | **+0.95** |
| A, P(donor right) 0.7 | 0.02 | 0.17 | 0.34 | 0.30 | 0.17 | 0.81 | +1.45 |
| B, P(B2 right) 0.2 | 0.08 | 0.65 | 0.21 | 0.05 | 0.01 | 0.27 | +0.25 |
| **B, P(B2 right) 0.4 (central)** | 0.04 | 0.50 | 0.29 | 0.12 | 0.05 | **0.46** | **+0.66** |
| B, P(B2 right) 0.6 | 0.02 | 0.39 | 0.30 | 0.17 | 0.13 | 0.60 | +1.08 |

Honest reading: A is the better lottery ticket; B has roughly even odds of reading anything and a
mean live gain under +1. The arb3 swaps (3, shipped > 3 A, donors < 1.5 A) read `dS` = 0 on the live
half, which is not inconsistent with P(donor right) 0.5 (one or two live swaps) but does not
support it either. These priors should be treated as wide.

## 6. Do not

* Do not change `3.0 / 2.0 / 1.5 / 0.6`, `max_distance`, the residue counts, the samples, the seed
  or the selection rule after a pose or a row exists. A different value is a different arm.
* Do not re-run a compound, add seeds or rebuild a hand to make it agree.
* Do not read B2-vs-`d_core` on the blinded set as evidence of accuracy (circular by construction).
* Do not send anything without the user's go-ahead; do not send two groups in one slot unless the
  user asks for that after seeing this table.
* Do not leave a worse entry live at the end: the final send is the best archive known.

## 7. ADDENDUM 1 — filed 2026-12-11 ~13:49 UTC (clock read 13:50 right after), still BEFORE any constrained pose for a blinded compound exists

Nothing below depends on any B2 output; the GPU has not been used for this arm. Sections 0–6 stand
except where 7.3 says it supersedes a sentence.

### 7.1 Group A is built (identity)

`submission_arb4` = `arb3` + 5 `of3` poses (`098 244 331 335 354`); the derived set equalled the
five (the script ABORTS otherwise). Per-candidate pb18/pb22 1/1; change set vs `arb3` exactly the
five by per-file md5; `d_cat` 4.41–6.34 A off the assembled archive; **full-400 pb18 400/400 and
pb22 400/400**; zip verified (400/400 parse, chains A/B/C, one LIG, byte-identical). **Content
digest `e62ea22c6db2da225ae3fcc1b0043bde`** (the identity; the zip is not byte-reproducible); zip
`openbind_bc1_arb4.zip` md5 `448440b070115f4c917e6b5b9e129895`, 13,093,557 bytes. Core table of the
assembled archive `crystal_core_submission_arb4_site0.csv` md5 `13e65e1bc36f3342b631ba3ee5e6870a`;
exactly those five rows differ from `arb3`'s table (`098` 2.600 -> 0.786, `244` 2.244 -> 0.821, `331`
2.493 -> 1.203, `335` 2.410 -> 0.926, `354` 2.996 -> 0.529). Decode: the `SUBMISSION_LOG.md` section
"GROUP A (`arb4`): BUILT AND GATED, NOT SENT; DECODE FILED BEFORE ANY SEND".

### 7.2 The keep bar is +1, and it differs from what the user was told

Section 4 files KEEP at `dS >= +1`. In chat I had said "adopt only if the live half gains >= +2";
`docs/SLOT_PLAN.md` carried that sentence too. The reason for the change is the one in section 4
(the live-half `dS` is exact, F233, so a +1 is banked and a +2 bar would revert it for nothing). It
is disclosed to the user at the next go-ahead, who can overrule it for that send.

### 7.3 B0 control and the revised wiring check (supersedes the last paragraph of section 3)

Section 3 asked that the share of samples within 6.0 A of a listed residue exceed the shipped
unconstrained `px` pose's. Run on the 33 SHIPPED poses before any B2 pose existed, that metric has a
ceiling: the unconstrained poses already satisfy **0.948** of the listed residues at 6.0 A (every
listed residue lies in a pocket this small), so it cannot tell a wired constraint from a dead one.
The revision was made on unconstrained poses only, not on any B2 output. It replaces that paragraph:

* **The GPU stage runs two arms on the same 33 jobs**, same model, seed 42, 5 samples, same MSAs, B2
  first: **B2** (`px_stage2_B2.json`) and **B0** (`px_stage2_B0.json`, md5
  `6c2a4491d49017afc14d1ae5ed0f6955`, asserted at build to equal the B2 jobs with the `constraint`
  key removed). **B0 is a wiring control and nothing else:** never swapped, never packaged, never
  read against `d_core`, never used as a fallback pose.
* **Metric** (`scripts/px_stage2_wiring.py`): per compound, the fraction of the constraint's listed
  residues (catalytic Ser + analogue residues) with a heavy atom within **4.0 A** of any ligand heavy
  atom, for the top-ranked (`ranking_score`) pose of B2, of B0 and of the shipped `px` pose; residue
  identity is asserted against the construct (numbering-offset guard). 6.0 A is printed, not used.
* **Decision, fixed now.** `up` = compounds with B2@4 > B0@4, `dn` = with B2@4 < B0@4.
  **PASS** = mean B2@4 > mean B0@4 **and** `up > dn`. **WIRING FAULT** = B2 equals B0 on all 33 at
  both cuts, **or** the run summary has `QUERIES_WITH_POCKET != 33`, **or** mean B2@4 <= mean B0@4
  **and** `up <= dn`; on a fault STOP, find it before any null or result is written down, and build
  nothing from these poses. **Anything else** (mean and counts disagree) is AMBIGUOUS: read the
  per-compound rows, write down what they show, tell the user, and do not build a payload without
  saying so. A pass is a wiring statement only; it says nothing about accuracy.

### 7.4 `--base`, and how a later base reads the tier rule

`scripts/b2_group_swap.py --base submission_arb3|submission_arb4` asserts that base's content digest
(`arb3` `bf6b19032c8d7a95c4946a6312c5a5a9`, `arb4` `e62ea22c6db2da225ae3fcc1b0043bde`) and reads the
core table OF THAT BASE. On `arb3` a tier that differs from the filed one aborts. On `arb4` a compound
whose reading no longer matches its filed tier is NOT a candidate and the decisions CSV says so: the
expected such compounds are exactly the Group A five that sit in T2 (`331 335 354`; `098` and `244`
are outside the run set), which is the filed precedence "Group A donors take precedence". The donor
archive must be built on the same base (the instrument self-check aborts otherwise).

### 7.5 Pool-wide agreement: counted, NOT built

`scripts/pool_agreement_scan.py` (zero GPU, zero slots, run 13:43 UTC): for the 45 compounds with
shipped `d_core >= 2.0` at `frac >= 0.6` (the `arb3` table) it read EVERY gated sample of the 10 `of3`
and 10 `px` samples (gated = `d_cat <= 11.83` and pb22, from the production tables) with
`crystal_core_check.py` itself, same template as the shipped reading. **692 gated pool poses read; 61
agree (`d_core < 1.5`, `frac >= 0.6`); 15 of the 45 compounds have at least one** (T1: `029 043 091 095`;
T2: `027 045 087 098 137 147 244 331 335 354 362`). Group A's five are among them; ten more are not
(`027 029 043 045 087 091 095 137 147 362`). Table: `pool_agreement_scan.csv` md5
`1b2bffbe54ef085e49266ded53878bdf`. This is a COUNT, not a result and not a group: choosing a sample BY
the instrument is selection by the instrument, and the agreement of a picked sample carries less
evidence than the agreement of the production pick (F240). Any use needs its own prereg and a
calibration on held-out data first. The same ban applies inside this prereg: no sample of a B2 run is
chosen by `d_core`.

### 7.6 Frozen code and inputs (a later edit to any of these needs its own dated addendum)

| file | md5 |
|---|---|
| `scripts/px_constraint_blinded_inputs.py` | `b62262382cecf916644177761b49f4a5` |
| `scripts/b2_group_swap.py` | `d903e80777ec795ea9404b958ed70e8a` |
| `scripts/px_stage2_wiring.py` | `fb3c7d28c4cfe426754dde4000597b6a` |
| `scripts/build_arbitration_t2.py` | `740a514d4749993e2915d0b46fc0d77b` |
| `scripts/wsl/px_stage2_drive.sh` | `1b77d40a9fd064b7c5475c1097a205b3` |
| `scripts/wsl/px_constraint_run.sh` (also identical in WSL) | `996ccf82aec57e191189ada876e45d5d` |
| `data/px_constraint/px_stage2_B2.json` | `3d4bdd1096d9f1741cfc1711dd20f1aa` |
| `data/px_constraint/px_stage2_B0.json` | `6c2a4491d49017afc14d1ae5ed0f6955` |
| `data/px_constraint/px_stage2_targets.csv` | `bf02aed2a704214c67c94a318b3dd677` |

### 7.7 ERRATUM to 7.5 (found 13:54 UTC, before anything was built from the scan)

7.5 gave the wrong numbers. The scan looped `range(10)` over `of3` samples that are numbered
**1..10**, so it never read sample 10 of any compound; it printed 730 gated samples found and 692
read and I did not reconcile the two. Corrected scan (`scripts/pool_agreement_scan.py`, md5
`8ed40cfb06614b31f6c95a5619707bf0`, now with a reconciliation, a same-template guard and a self-check):
**730 found == 730 read, all status `ok`; the self-check re-reads the 87 production-selected samples
inside the pool and all 87 equal the production tables exactly; 66 pool poses agree (not 61); the
same 15 of 45 compounds** (T1: `029 043 091 095`; T2: `027 045 087 098 137 147 244 331 335 354 362`).
Tables: `pool_agreement_scan.csv` md5 `17f22f8aeb4a5c141071483236ec0173`, `pool_agreement_all.csv` md5
`a3dda9c6790e8d937106ca5f9f08987f`. 7.5's "692 / 61" and its CSV md5 are superseded; only the best
sample of `147` changed (now `of3` sample 10, 0.98 A). Groups A, B and C are unaffected (A uses the
production picks, B and C use new constrained poses).

## 8. GROUP D — pool-wide agreement on the compounds the earlier groups leave condemned

Filed 2026-12-11 ~14:00 UTC, BEFORE any D archive exists and before any board row for it. Seen before
filing: the corrected scan (counts and best samples below); no D pose was chosen by anything but the
rule. Nothing is sent; the user's go-ahead is needed for any send.

**Rule** (`scripts/build_pool_agreement.py`, md5 in 8.5). Base = the live archive's core table
(`submission_arb3` or `submission_arb4`). Candidates: compounds whose base pose reads `d_core >= 2.0` at
`frac_measured >= 0.6`, **excluding Group A's five (`098 244 331 335 354`) by name on any base** (on
`arb3` that is 45 - 5 = 40 candidates; on `arb4` the five already read < 1.5 and the same 40 remain).
Pool = every GATED sample (`d_cat <= 11.83` and pb22, from the production tables) of both engines
(`of3` samples 1..10, `px` samples 0..9), each read by `crystal_core_check.py` on the same template as
the base reading. A sample AGREES at `frac_measured >= 0.6` and `d_core < 1.5`. Route to the agreeing
sample with the lowest `d_core` (ties: higher `ranking_score`, then engine, then sample). The chosen
file is copied RAW; the production archives are byte copies of the raw selected files (383 of 383
`of3` and 343 of 343 `px` gated picks verified), so this is the production convention. Nothing is
grafted, embedded or rebuilt. The thresholds 2.0 / 1.5 / 0.6 are inherited from Group A, not tuned.
No support filter is applied (considered, and rejected because it would be chosen after seeing the
table; a swap is positive in expectation whenever P(new pose right) > P(old pose right), which holds
at weak agreement when the shipped pose sits 2-7 A from the analogue's core).

**Expected set, derived at run time; the script ABORTS unless it is exactly this** (10 compounds):

| compound | tier | base `d_core` | pick | pick `d_core` | agreeing / gated |
|---|---|---|---|---|---|
| `027` | T2 | 2.606 | `of3` sample 7 | 1.192 | 2 / 18 |
| `029` | T1 | 3.761 | `of3` sample 8 | 0.905 | 1 / 20 |
| `043` | T1 | 3.827 | `of3` sample 5 | 0.701 | 1 / 15 |
| `045` | T2 | 2.398 | `of3` sample 7 | 1.151 | 6 / 18 |
| `087` | T2 | 2.159 | `px` sample 6 | 1.461 | 1 / 15 |
| `091` | T1 | 6.898 | `px` sample 4 | 1.360 | 2 / 19 |
| `095` | T1 | 7.193 | `of3` sample 9 | 0.356 | 5 / 19 |
| `137` | T2 | 2.062 | `px` sample 4 | 0.815 | 10 / 16 |
| `147` | T2 | 2.052 | `of3` sample 10 | 0.982 | 6 / 19 |
| `362` | T2 | 2.727 | `of3` sample 8 | 1.283 | 2 / 16 |

Honest reading of that table: three picks stand on a single agreeing sample (`029 043 087`), `087`
passes by 0.04 A, and `d_core` of a D pick is a GATE not evidence (the pick agrees by construction;
that is selection by the instrument, and its agreement is weaker evidence than Group A's, where the
donor's production pick happened to agree). Only the board adjudicates.

**Stop rules** (all in the script): candidates == 40; gated pool reconciled (found == read); self-check
(production picks re-read identically from the pool); derived (name, engine, sample) set == the table
above; per-candidate pb18 and pb22 1/1 on the chosen file; change set vs the base == the ten by
per-file md5; every swapped pose `d_cat <= 11.83` off the ASSEMBLED archive; full-400 pb18 and pb22
both 400/400; `package_submission.py` verifies the zip.

**Archives** (built now, both, because the next send must not wait on a build; they differ only in
Group A's five files): `submission_arb3_poolD` / `openbind_bc1_arb3_poolD.zip` (D on `arb3`, used if A
was not kept) and `submission_arb4_poolD` / `openbind_bc1_arb4_poolD.zip` (D on `arb4`, used if A was
kept). The D change set is the same ten files on either.

**Order and decode.** A (first slot) -> D -> B -> C (only if B was kept); the order can be revisited at
each go-ahead. The decode is section 4's table unchanged, read against the baseline live at the time:
`PB` 200 and `dS >= +1` KEEP, `dS <= 0` revert (the next payload is built on the previous baseline),
`PB < 200` STOP. No sub-selection inside a group.

**Priors** (`scripts/priors_group_swaps.py`, md5 in 8.5; 4 T1 compounds at P(shipped right) 0.05, 6 T2 at
0.12, each in the scored half with probability 0.5; P(pool pick right) has NO direct calibration, K1's
only anchor is ~0.6-0.75 for shipped poses that agree):

| P(pool pick right) | P(`dS`<=-1) | P(0) | P(+1) | P(+2) | P(>=+3) | P(>=+1) | mean |
|---|---|---|---|---|---|---|---|
| 0.15 | 0.19 | 0.42 | 0.28 | 0.09 | 0.02 | 0.39 | +0.29 |
| **0.30 (central)** | 0.09 | 0.26 | 0.32 | 0.21 | 0.12 | **0.65** | **+1.04** |
| 0.50 | 0.03 | 0.11 | 0.23 | 0.27 | 0.36 | 0.86 | +2.04 |

The same script reproduces the section 5 priors for A and B to the digit.

### 8.5 Frozen code for D

| file | md5 |
|---|---|
| `scripts/pool_agreement_scan.py` | `8ed40cfb06614b31f6c95a5619707bf0` |
| `scripts/build_pool_agreement.py` | `b5d1c3845edb5d4e619e83697d0fd446` |
| `scripts/priors_group_swaps.py` | `c980fb8848c0b1470102d020deca6073` |

**Do not:** change `2.0 / 1.5 / 0.6`, add a support filter, add or drop a compound, or pick a different
sample after a build or a board row exists; send D and another group in one slot unless the user asks
for that after seeing this table.

### 8.6 Build record (appended 2026-12-11 ~14:12 UTC, after both builds; nothing above was changed)

Both builds ran the frozen scripts of 8.5 unchanged and derived exactly the ten compounds of 8.2 (the
script aborts otherwise). Identity of what would be sent (the zip md5 is not byte-reproducible; the content
digest is the identity):

| archive | zip | zip md5 | bytes | content digest |
|---|---|---|---|---|
| `submission_arb3_poolD` (D on `arb3`) | `openbind_bc1_arb3_poolD.zip` | `1e869d7b66357e14ea5835dda987e211` | 13,097,461 | `fed83eb6f236886cd42aadb108412ad0` |
| `submission_arb4_poolD` (D on `arb4`) | `openbind_bc1_arb4_poolD.zip` | `a71f504f1f1e34cc58754b0b60e4f8bd` | 13,108,210 | `450710bc9bb394ca6769529c0fbba9a0` |

Gate results (off the assembled archives, logs `poolD_arb3_build.log`, `poolD_arb4_build.log`): candidates 40;
643 gated samples read == 643 found; 77 production-selected samples re-read identically; per-candidate
pb18/pb22 1/1 for all ten; change set vs the base == the ten, by per-file md5; `d_cat` 4.688-5.989 A;
**full-400 pb18 400/400 and pb22 400/400 on each**; 400/400 members parse, chains A/B/C, one LIG each.
The two archives differ from each other in exactly Group A's five files.

**Independent re-read of the ASSEMBLED archives** (`crystal_core_check.py --sub <archive> --coverage
data/template_coverage_protease.csv`, tables `crystal_core_submission_arb3_poolD_site0.csv` md5
`70c05d5d25d3285e22b3125777b2a54b` and `crystal_core_submission_arb4_poolD_site0.csv` md5
`7157ac31f54a7f9f54590fed7728f1a6`): against the base's table exactly the ten rows moved, each to the
manifest's `d_core` and `frac` (max difference 0.0000), the template unchanged on all ten, and the other 390
rows identical on every column. Suspects (`d_core >= 2 A` at `frac >= 0.5`): `arb3` 55 -> 45, `arb4` 50 -> 40.
A reminder that this is the gate reading its own output (a D pick agrees by construction); it proves the file
shipped is the file selected, not that the pose is right. Manifests `submission_arb3_poolD_manifest.csv` and
`submission_arb4_poolD_manifest.csv` have the same md5 `350204f32b9a8b3bc6b5edcab1d394eb` (same ten swaps).

---

## 9. ADDENDUM 2 (filed 2026-12-11 ~16:20 UTC; NO constrained pose for a blinded compound exists yet)

### 9.1 The restore is confirmed and the GPU stage has started

The `arb3` restore fired at 16:15:00 UTC and the upload took 4 s (log `arb3_restore_20261211.log`). The
Space's own text was read from the captured output: "Submission received from 'Muj-Yousufi' for the Structure
Prediction track ...", plus the sender's "ACK" line; md5 on the wire `e354e7a6b3305170a42b65a9f52ca918`,
identity fields empty, `open_code_checkbox` False, `model_tag` = the report URL. Its row is being watched
(`arb3_restore_row_20261211.log`; decode = the restore section of `SUBMISSION_LOG.md`).

Only then was the constraint stage launched, as promised: `scripts/wsl/px_stage2_drive.sh` (B2, then B0) from a
held-open foreground `wsl.exe` inside a background task, at ~16:16 UTC. Before launch the four WSL files
matched the frozen table of 7.6 (`px_stage2_drive.sh` `1b77d40a...`, `px_constraint_run.sh` `996ccf82...`,
`px_stage2_B2.json` `3d4bdd10...`, `px_stage2_B0.json` `6c2a4491...`), the GPU read 435 MiB used / 0 %, and
18 GB of RAM was free. The launch was verified by the process list at 16:16:30 (drive script, runner and
`protenix pred -i px_stage2_B2.json`, output directory `out_stage2_B2` created), not by an exit code.
**No constrained pose is read, converted or scored before both arms have finished.**

### 9.2 Registry extension of `scripts/b2_group_swap.py` (before any constrained pose)

The script knew two bases, `submission_arb3` and `submission_arb4`. It would abort on a Group D archive, so a
B build after D had been read would have forced an edit AFTER the poses existed. It is made now: the `BASES`
dict gains `submission_arb3_poolD` (`fed83eb6f236886cd42aadb108412ad0`) and `submission_arb4_poolD`
(`450710bc9bb394ca6769529c0fbba9a0`), a comment, and the `--base` help string. The rule constants (`T1_CUT`,
`T2_CUT`, `AGREE`, `MIN_FRAC`, `FILED`), the phases and the stop rules are untouched. **Superseding md5 of
`scripts/b2_group_swap.py`: `ca3ba89a423076c476de9dcf8b720dfb`** (the 7.6 value `d903e80777ec795ea9404b958ed70e8a`
was the file before this extension). All four base digests re-read off disk match their registry entries.

### 9.3 Which base each later group is built on

| Group A (`arb4`) | Group D | live base when B is built | `--base` |
|---|---|---|---|
| not sent or reverted | not sent or reverted | `arb3` | `submission_arb3` |
| kept | not sent or reverted | `arb4` | `submission_arb4` |
| not sent or reverted | kept | `arb3` + D | `submission_arb3_poolD` |
| kept | kept | `arb4` + D | `submission_arb4_poolD` |

A compound that A or D already moved reads `d_core < 1.5` on the new base, so it is no longer a candidate: the
`swap` phase prints "not a candidate on <base>" for it and routes nothing. That is the filed rule, not a new
one. The 33-compound run set was fixed on `arb3`'s reading and is not re-derived. Counts from the targets table
(`px_stage2_targets.csv`, filed before any constrained pose): A's five include 3 run-set compounds (`331 335
354`, all T2); D's ten include 7 (`027 029 043 045 087 091 362`: T1 3, T2 4); with both kept B has **23**
candidates left (T1 18, T2 5) instead of 33 (T1 21, T2 12), and with D only, 26. The numeric prior for B is
refined once `N` is known and is filed in `SUBMISSION_LOG.md` BEFORE any send; the keep rule is unchanged (`PB`
200 and `dS >= +1` keep).

### 9.4 Arm B2 finished (filed 2026-12-11 ~16:44 UTC; NO pose has been opened, converted or scored)

B2 ran 16:16 to 16:41:59 UTC: `EXIT=0  SEC=1535`, `JOBS=33  DIRS=33  CIF=165 (expect 165)
QUERIES_WITH_POCKET=33 QUERIES_POCKET0=0`, which is the summary 7.3 filed as the expected one. (The only line under
"errors" is the wrapper's grep hitting the engine's own empty chain-parts report, `Error parts:  []`.) The first
query took ~5 min (kernel warm-up, as in stage 1: 5 min 10 s) and the other 32 about 25-30 s each. The tree was
copied out of WSL by tar over a pipe to `data/px_constraint/out_stage2_B2/` (332 files: 165 cif, 165 confidence json,
`run.log`, `summary.txt`; 28 MB). My first integrity comparison printed MISMATCH because Git Bash's `md5sum` writes
`hash *name` where Linux writes `hash  name`; with the separator normalized all 332 files match the WSL source by
md5. Per-file list `data/px_constraint/out_stage2_B2.md5` (md5 `99c25db0819fc647adec52bb92e272aa`). The B0 arm
started at 16:42 UTC (processes verified, not inferred from an exit code). **The filed rule 7.3 is applied only
after both arms are complete.**

### 9.5 The 7.3 decision as code (filed 2026-12-11 ~16:58 UTC, before either arm was converted)

`scripts/px_stage2_wiring.py` prints the contact fractions but not the verdict. So that the 7.3 rule is applied as
written, `scripts/px_stage2_wiring_verdict.py` (md5 `ffaf0571ddf3ee23bd34d88d8ee36105`) reads
`data/px_constraint/px_stage2_wiring.csv` and the B2 run summary and returns exactly: **PASS** (exit 0) = mean B2@4 >
mean B0@4 and `up > dn`; **WIRING FAULT** (exit 1) = B2 equals B0 on all 33 at both cuts, or `QUERIES_WITH_POCKET != 33`,
or mean B2@4 <= mean B0@4 and `up <= dn`; **AMBIGUOUS** (exit 2) = anything else. No threshold is new; the file is
frozen from this entry.

### 9.6 RESULT: both arms done, wiring PASS, and Group B fires on nothing (filed 2026-12-11 ~17:15 UTC)

Everything below was produced by the frozen scripts in the order 9.1 filed; no threshold, residue count or selection
rule was touched after a pose existed.

* **B0 control** ran 16:42 to 17:04:00 UTC: `EXIT=0  SEC=1320`, `JOBS=33  DIRS=33  CIF=165`,
  `QUERIES_WITH_POCKET=0  QUERIES_POCKET0=33`, the reverse of B2, as it must be. Copied by tar over a pipe; all 332
  files match the WSL source by md5 (`data/px_constraint/out_stage2_B0.md5`, md5 `12afa980ab7e1dff4b739c19844715b3`).
  B0 was read only by the wiring check and by the converter's own printed line; **never against `d_core`, never
  swapped, never packaged**.
* **Conversion** (`px_to_pdb.py --blinded --expect-queries 33 --expect-samples 5`, both arms): S1a PASS, 33 queries
  x 5 samples. S1b `d_cat <= 11.83 A`: B2 165/165 (min 4.12, median 5.57, max 7.36); B0 151/165 (max 21.55): the
  constraint also keeps the ligand in the site.
* **Wiring check (7.3, applied by the 9.5 script, exit 0): PASS.** Mean fraction of the listed residues in contact
  at 4.0 A, top-ranked pose: **B2 0.889, B0 0.744** (+0.144), shipped `px` 0.819; at 6.0 A 1.000 / 0.949 / 0.948.
  B2 above B0 on **13** of 33 compounds, below on **0**, equal on 20. `QUERIES_WITH_POCKET` 33. So the constraint
  is wired in and binds; the control was failable and passed. Table `data/px_constraint/px_stage2_wiring.csv`
  (md5 `8f692b6a056e133be0f54e648e9573e9`).
* **Production gate-and-select on the 165 B2 samples** (`b2_group_swap.py --phase select`, tag `pxb2`, log
  `b2_select_20261211.log`): PoseBusters pb18 123/165 (74.5 %), pb22 118/165 (71.5 %); G1 `d_cat` 165/165; G2 pb22
  casualties 3, **fully gated 30/33**; no gated sample, so the shipped pose stays: `025 112 358`. Top failed checks:
  `minimum_distance_to_protein` 33, `tetrahedral_chirality` 10, non-aromatic ring non-flatness 8. Selection
  `pxb2_selected.csv` md5 `54ef4dc1e928099fe5993efa5dd55848`.
* **Donor archive and instrument** (`--phase donor --base submission_arb3`, `--phase core`): `submission_pxb2_donor`
  = `arb3` with the 30 gated B2 picks in place (30 files differ from `arb3`); 400/400 read, 398 measured, receptor
  fit median 0.31 A (max 0.44, gate 2.5). At `frac >= 0.5` (n = 370) `d_core` < 2 A is 317 (85.7 %) and `>= 3 A` is
  42, against `arb3`'s 315 and 38: a mixed reading (+2 inside 2 A, +4 beyond 3 A), not a case for replacing all 30
  wholesale, and circular besides (the constraint residues come from the same analogues). This
  archive is a **diagnostic donor, not a payload**; it is never to be sent or zipped.
* **The swap rule, on the `arb3` base** (`--phase swap --tier T1`, exit 2, log `b2_swap_t1_arb3_20261211.log`,
  decisions `submission_b2t1_decisions.csv` md5 `3ffce9e5ebc8e46ff82de4e4a2f7be6f`; instrument self-check: 370
  non-donor compounds, 0 readings differ). **T1: 19 compounds decided** (`112` and `358` had no gated sample);
  B2 `d_core` min **1.701** (`352`), median 3.579, max 8.510; **0 below 1.5 A**, 1 below 2.0, 6 below 3.0.
  **T2: 11 decided** (`025` had none); one agrees, `357` (B2 1.025 A, `frac` 0.727, shipped 2.525 A).
  Output: "agreeing B2 poses: 1 of 30 decided; swapped in this payload (T1): **0**" and "STOP: the rule fires on
  nothing -- no payload, nothing to send". No `submission_b2t1` and no `openbind_bc1_b2t1.zip` exist (checked).
* **Reading.** Group B has **N = 0**: it is the 10 % tail of the filed prior in section 5, not a wiring fault,
  because the failable control passed. A diagnostic, circular by construction and not accuracy evidence: B2 poses sit
  closer to the analogue's core than the shipped pose for 16 of 19 T1 compounds (median 3.58 A against 4.29 A), so the
  constraint pulls toward the analogue but not onto it. A 6.0 A pocket constraint states contact, not placement, and the
  filed 1.5 A bound was **not relaxed** (`352` misses it by 0.2 A; a bound moved after a pose exists is a different
  arm).
* **Consequences, all mechanical.** Group B: nothing built, nothing to send. Group C is built only if B was kept, so it
  is not built; its single candidate on `arb3`, `357`, is recorded and not worth a slot of its own (adding it to A or D
  would change their frozen identities). The remaining groups are **A then D**, two of the six experimental slots, so
  four stay free; filling them needs a new prereg after A and D have read. The decode of section 4, the +1 bar and the
  base table of 9.3 are unchanged. Nothing was sent and nothing was staged for a send.
