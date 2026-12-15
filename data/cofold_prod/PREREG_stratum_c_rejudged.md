# PREREG — Re-judging stratum C on the crystal alone

Filed **2026-12-06 07:36 UTC, before any of these poses was offered to
PoseBusters.** `corr9` is queued for the 09:00 UTC slot and **nothing here can
change it**; the earliest slot this arm could use is ~21:00 UTC.

## Why stratum C was never judged

§8ag's crystal-gated transplant triggered 38 compounds, built 33, and sorted
them: A 7, B 7, **C 13**, none 6. Stratum C means "the transplant was built but
the series-consistency criterion rejected it". Those 13 **were never offered to
PoseBusters at all** — `crystal_work/pb.csv` holds 14 rows, A ∪ B only.

⛔⛔ And this project's own hard-won rule says that rejection carries no
information for most of them. From CLAUDE.md §6, written after §8ag:

> whole congeneric families triggered together (`7H1H_NZ1`: `043, 029, 328,
> 358, 028`, mutually consistent at 0.45–0.85 Å, **100 %** of their evaluators
> themselves triggered), and consistency is scored against partners at their
> *un-transplanted* positions — so a family that moves together **cannot
> pass**, and its stratum-C rejection carries **no information** rather than
> evidence against.

So for at least that family the consistency test was structurally incapable of
accepting them. Four more candidates (`321, 347, 328, 040`) had `n_eval = 1`, a
single evaluator, so consistency was barely measured either way. **Re-judging
them on the external evidence alone is the filed follow-up, not a new idea.**

## Candidate set — fixed by two PRE-EXISTING project rules, not by outcome

1. `n_clash == 0` from `graft()`. §8ag measured that this free pre-filter
   predicts the `pb22` verdict on **13 of 14**, and **6 of 6** for
   `n_clash == 0`. CLAUDE.md: "run it before paying for PoseBusters."
2. `mcs_frac >= 0.70`. The standing rule is to gate on `mcs_frac`, never
   `n_mcs` (`114` reads 7.08 Å at frac 0.43).

That yields exactly **8** candidates, listed now so the set cannot drift:

| compound | `d_core` before | `mcs_frac` | moved | donor |
|---|---|---|---|---|
| `321` | 8.021 Å | 0.909 | 7.718 Å | `7HP6_A1BG5` |
| `347` | 7.160 Å | 0.909 | 7.108 Å | `7HP6_A1BG5` |
| `043` | 3.827 Å | 0.909 | 4.194 Å | `7H1H_NZ1` |
| `029` | 3.761 Å | 1.000 | 3.761 Å | `7H1H_NZ1` |
| `328` | 3.760 Å | 0.909 | 3.647 Å | `7H1H_NZ1` |
| `358` | 3.736 Å | 0.909 | 4.074 Å | `7H1H_NZ1` |
| `028` | 3.717 Å | 0.909 | 4.088 Å | `7H1H_NZ1` |
| `040` | 3.331 Å | 0.917 | 3.315 Å | `7IAM_A1B8Z` |

Excluded by rule 1: `247, 239` (n_clash 2), `089, 090, 100` (10–17).

## Acceptance rule, fixed before the gate is run

Accept a compound iff **`pb22 == 1` AND `d_cat <= 11.83 Å`**. Nothing else —
no consistency criterion, since that is the test being set aside, and no
`d_core` re-read, which is banned below.

## Stop rules

* ⛔ **Donor concentration must be reported with the change-set size.** Five of
  eight candidates share `7H1H_NZ1`. That is **one bet on one template, not
  five independent bets** — if that template's mode is wrong for the series, all
  five fail together. If the accepted set is majority-one-donor, say so in the
  same sentence as the count ([[series-consensus-is-an-outlier-detector]]: 22
  donors covering 39 compounds was already flagged once).
* ⛔ **Do not run `crystal_core_check.py` on the result as a direction test.**
  These poses are built by fitting onto the crystal core, so `d_core` reads ~0
  by construction. Banned in advance, as in §8ag and §8ai.
* ⛔ **Base archive is `submission_corr9`** and the change-set size is quoted
  against it ([[comparison-needs-one-instrument]]).
* ⛔ Whole archive must re-gate `pb18`/`pb22` 400/400 before packaging.
* ⛔ If fewer than **3** are accepted, do not spend a slot on this alone —
  stack it with the banked `350` (§8ao Finding 216) or hold.
* ⚠️ `321` and `347` share donor `7HP6_A1BG5` with `353`, which is **already
  shipped and admissible** in `corr9`. That is mild corroboration that the donor
  can host a pose in our fold, and it is *not* evidence that these two poses are
  right.

## Honest prior

**+0 to +4 compounds, with +1 modal.** Reasoning:

* admissibility is the part I can predict: `n_clash == 0` was 6 for 6, so
  expect **7–8 of 8 to pass `pb22`**;
* but only ~half the 400 are in the scored 200, so **~4 land where they can
  score**;
* and `BiSyRMSD` is **all-atom** while the crystal informs only the mapped core
  — the same reason `corr9`'s 7 transplants carry a +0 to +4 prior;
* the five `7H1H_NZ1` compounds move only 3.6–4.2 Å from poses whose `d_core` is
  3.7–3.8 Å. That is the *marginal* end of the trigger: closer to the 3.0 Å
  threshold than `321`/`347`'s 7–8 Å, so the evidence that the shipped pose is
  wrong is correspondingly weaker.

⚠️ **Not non-negative on score.** Any of these eight could currently be scoring
under 1.5 Å and be replaced by a crystal-cored pose that is not. The `d_core`
evidence (3.3–8.0 Å) argues against that, but `d_core` is a proxy on the core
only, and five of the eight are at the weak end of it.

---

## Outcome, 2026-12-06 07:44 UTC — ✅ 8 of 8 ACCEPTED. Built, gated, packaged, NOT sent.

Filed in full as `PLAN.md` §8ap, Findings 217–219. `corr9` went to the 09:00 UTC
slot unchanged, as this document required.

### Candidate set — reproduced from the filed rules, then asserted

`stratum_c_gate.py` rebuilds the set from `stratum == C`, `status == built`,
`n_clash == 0`, `mcs_frac >= 0.70` and **asserts `len == 8`**, so the set cannot
drift between the filing and the run. It matched the 8 listed above exactly.

### Result — the filed acceptance rule (`pb22 == 1` and `d_cat <= 11.83 Å`)

| compound | donor | `d_core` before | `mcs_frac` | `pb22` | `d_cat` | accepted |
|---|---|---|---|---|---|---|
| `321` | `7HP6_A1BG5` | 8.021 Å | 0.909 | 1 | 5.469 Å | ✅ |
| `347` | `7HP6_A1BG5` | 7.160 Å | 0.909 | 1 | 5.479 Å | ✅ |
| `043` | `7H1H_NZ1` | 3.827 Å | 0.909 | 1 | 5.897 Å | ✅ |
| `029` | `7H1H_NZ1` | 3.761 Å | 1.000 | 1 | 5.699 Å | ✅ |
| `328` | `7H1H_NZ1` | 3.760 Å | 0.909 | 1 | 5.619 Å | ✅ |
| `358` | `7H1H_NZ1` | 3.736 Å | 0.909 | 1 | 5.871 Å | ✅ |
| `028` | `7H1H_NZ1` | 3.717 Å | 0.909 | 1 | 5.899 Å | ✅ |
| `040` | `7IAM_A1B8Z` | 3.331 Å | 0.917 | 1 | 5.596 Å | ✅ |

**ACCEPTED 8 of 8.** Poses written by the validated writer
(`stereo_write_pdb.py`, 8 of 8, exit 0), which enforces stereochemistry rather
than trusting the stored SDF. ⭐ The `n_clash == 0` pre-filter is now **14 of 14**
predictive of the `pb22` verdict across §8ag and §8ap.

### Donor-concentration stop rule — FIRED, as designed

| donor | compounds |
|---|---|
| `7H1H_NZ1` | **5** |
| `7HP6_A1BG5` | 2 |
| `7IAM_A1B8Z` | 1 |

⛔⛔ **5 of 8 from one donor: ~3 independent bets, not 8.** One wrong donor
moves five compounds together. ⚠️ And those five are the **weak end of the
trigger** (`d_core` 3.72–3.83 Å against a 3.0 Å threshold) while `321`/`347` sit
at 7.2–8.0 Å.

### Archive stop rules — all passed

400/400 assembled; differing set == the intended 8; `d_cat` re-read off the
**assembled** archive (worst 5.899 Å); full-400 **`pb18` 400/400 and `pb22`
400/400**, re-derived independently from the CSV rather than trusted from a
background exit code. `openbind_bc1_stratumc.zip`, md5
`cb72460214e0d0aa59d56f9cdd480c9f`, 13,080,226 bytes, 400 flat members.

### Two errata

1. ⛔⛔ **`d_cat` was re-derived from memory and was wrong twice** — hard-coded
   `("B", 135, "OG")` and a *minimum* distance, where the production rule is
   ligand **centroid** to the catalytic Ser OG with the triad located **by
   motif**. It surfaced only because the lookup failed and printed `nan` for all
   8; a residue that happened to exist would have fed eight confident wrong
   numbers into a gate. Replaced with `site_audit_all400.catalytic_atoms`.
2. ⚠️ `shutil.rmtree` on the work directory died with `WinError 5` — OneDrive
   holds a lock on a freshly written directory. Clear the files and reuse the
   directory, then assert the count.

### Sequencing — NOT sent, and why

⛔ `corr9` (43 files against the live entry) went out at 09:00. This archive is
8 more on top of it. Sending both before reading the `corr9` row would put two
knobs in flight against one known score. **Read the board first.**

### Prior vs outcome

Predicted **7–8 of 8 would pass `pb22`** on the strength of the `n_clash == 0`
pre-filter, and **+0 to +4 on score with +1 modal**. Admissibility came in at
the top of the range (8 of 8); the score prediction is untested and will stay
untested until a slot is spent.
