# PREREG — Donor-independence probe (2 compounds), and an AMENDMENT to the §8au stop rule

Filed **2026-12-07 08:06 UTC**, before the revert row exists and before anything
is armed. Author: Claude. Authorised by the user ("Run the probe"), after I
stated in writing that it overrides a stop rule I had filed myself.

Archive: `openbind_bc1_c9relief.zip` / `data/cofold_prod/submission_c9relief`.
Slot: **2026-12-07 21:06 UTC** (12 h after the 09:06 revert).

---

## 1. The amendment, stated plainly

⛔ **The rule being overridden**, filed in `SUBMISSION_LOG.md` before the rescue
row existed and fired on its first test:

> *"`S < 144` ⇒ revert to `submission_corr9` and stop shipping transplants."*

It fired correctly. `rescue` scored `S` 143 and nothing was sent. **This
pre-registration does not dispute that**, and it does not re-open the arms the
rule closed (§8at Group A, Group B, `lta`, `ltab` all stay unsent).

⭐ **Why an amendment is defensible rather than motivated reasoning.** The rule
was written at the level of *the route*. The evidence it fired on was not:

* `rescue` shipped 9 transplants, **5 of which shared one donor,
  `7H1H_NZ1`** — §8ap's own filed warning said this is *"~3 independent bets,
  not 8; one wrong donor moves five compounds together."*
* §8au measured **+1.2–1.5 Å of degradation per shipped compound** at `PB` 200.
  One bad donor driving 5 of 9 compounds produces exactly that signature.
* So the −1 confounds two hypotheses that were never separated:
  **(a)** crystal-gated transplant is a dead route, and
  **(b)** `7H1H_NZ1` is a bad donor.

The route-level stop treats (a) as established when the design could not
distinguish it from (b). This is the same defect [[a-single-entry-is-not-a-rate]]
and §8au's own retraction were about, pointed the other way: an under-powered
design was allowed to settle a question it could not address.

⭐ Precedent: **retiring a criterion and re-running its rejections is the only
route that has ever moved this score** ([[retire-a-criterion-rerun-its-rejections]]
— §8ap +8 candidates, §8ar +1, §8at +12 built). This is the fourth run of that
pattern, applied to the stop rule itself rather than to a filter.

## 2. What is being tested, and what makes it a clean test

Exactly **2 compounds**, both already built, gated and packaged:

| compound | donor | is it the suspect? | distance from the live `corr9` pose |
|---|---|---|---|
| `322` | `7HPA_A1BGQ` | **no** | 5.408 Å |
| `359` | `7H1V_A1AJS` | **no** | 4.929 Å |

**Neither donor is `7H1H_NZ1`, and the two do not share a donor with each
other.** So this is 2 independent bets on 2 independent donors — the first
transplant payload on this project that is not donor-confounded.

⚠️ Recorded for honesty: these two reached this archive as §8as *clash-relief*
candidates, and I mis-described them as "sub-0.3 Å nudges of live poses" (§8au
erratum, [[displacement-needs-its-reference]]). They are transplants. The
archive is unchanged; only my description of it was wrong, and it is corrected
everywhere before this probe is armed.

Base is `submission_corr9`, which the 09:06 revert makes live again ⇒ **2 files
against the live entry, no revert component.** Single knob, smallest possible
change set.

## 3. Prior, filed before the row

**ΔS ∈ [−2, +2], with 0 modal.** `P(ΔS >= +1) ≈ 0.25`,
`P(ΔS <= −1) ≈ 0.25`, `P(ΔS = 0) ≈ 0.5`. Reasoning: ~50 % of any compound lands
in the scored 200, so ~1 of these 2 is expected to score at all, and that one is
near a coin flip given §8au.

⛔⛔ **THE MODAL OUTCOME IS UNINFORMATIVE, AND THAT IS KNOWN IN ADVANCE.** A
2-compound probe most likely returns `S = 144` unchanged, which distinguishes
nothing. This is filed here so that a null cannot later be reported as "the
route is confirmed dead" or "the donors look fine" — it will mean neither.
The probe is worth one slot because ~19 remain and no other arm has positive
expected value, **not** because it is well powered. It is not.
[[sample-size-does-not-buy-resolution]]: the power was computed before the
slot was spent, and it is low.

## 4. Pre-conditions — ALL must hold or nothing is sent

1. **The revert row must read `S == 144` EXACTLY and `PB == 200`.**
   ⭐⭐ Note the **equality**, not `>=`. The revert re-scores bytes identical to
   `corr9`, so `S = 145` is just as much a determinism failure as `S = 143`
   (§8av, Finding 233). If the scorer is stochastic, a ±1 probe cannot be read
   at all and this arm is void — **stop, send nothing, raise it with the user.**
2. The archive's md5 must still be `17579eb79bc73fea71c2dcaa4606e285`, 400 flat
   members, `pb18`/`pb22` 400/400, re-verified at arming time rather than
   recited from the ledger.
3. If no revert row appears, or its stamp never changes, that is **dedup, not a
   score** — send nothing ([[bug-masquerading-as-a-null]]).

## 5. Decode rule, fixed now

| revert row | probe row | reading and the next action |
|---|---|---|
| `S` ≠ 144 | *(not sent)* | ⛔⛔⛔ stochastic scorer. This arm is void; every ±1 on the project needs re-reading first. |
| `S` = 144 | `S` ≥ 145 | ⭐⭐⭐ **the route is DONOR-DEPENDENT, not dead.** Re-open it with a donor filter excluding `7H1H_NZ1`: re-gate the `lta`/`ltab` subsets whose donors are independent, and ship those next. |
| `S` = 144 | `S` = 144 | ⚠️ uninformative, as predicted in §3. **Stop the route for good** — a second 2-compound probe has the same modal null, so it buys nothing. Revert to `corr9` and hold. |
| `S` = 144 | `S` ≤ 143 | ⛔⛔ the route fails with **independent** donors too, which is the donor-confound removed. **CLOSED definitively.** Revert to `corr9` at the following slot and ship nothing further from the transplant family. |
| any | `PB` ≠ 200 | not a route result — diagnose the gate before interpreting anything. |

⛔ No branch of this table permits a third transplant entry. Win, lose or draw,
this is the **last** probe of this route unless new *external* evidence arrives.

## 6. Stop rules

1. Any pre-condition in §4 unmet ⇒ send nothing, and say which.
2. The change set against the live entry must be **exactly** `{322, 359}`,
   verified by md5 per file, or do not package or send.
3. `d_cat` re-read off the assembled archive must stay inside 11.83 Å.
4. The send must be confirmed by the Space's own "submission received" text,
   never an exit code ([[background-launch-false-success]]).
5. The gate is encoded in the sender, not left to anyone to remember at
   21:06 UTC. On a failed gate the script **sends nothing and does not
   automate any fallback** — a revert is a different archive and a different
   decision.


---

## OUTCOME — 2026-12-08 00:56 UTC (row landed 13 min after the send)

| metric | live `corr9` baseline | probe row | Δ |
|---|---|---|---|
| `Successes` | 144 | **144** | **0** |
| `PoseBusters Successes` | 200 | 200 | 0 |
| `LDDT-PLI Successes` | 154 | 154 | 0 |
| `BiSyRMSD Successes` | 144 | 144 | 0 |
| `BiSyRMSD` (mean) | 1.6332 | **1.6452** | **+0.0120** |
| Rank | 17 | 17 | 0 |

**§5 branch 3 fired: `S` = 144 → `S` = 144.** Its filed instruction, verbatim:

> ⚠️ uninformative, as predicted in §3. **Stop the route for good** — a second
> 2-compound probe has the same modal null, so it buys nothing. Revert to
> `corr9` and hold.

⚠️ **THE TRANSPLANT ROUTE IS CLOSED.** Both of the table's closing branches
(`ΔS = 0` and `ΔS ≤ −1`) end the route, so the action was never in doubt — only
the strength of the inference. Nothing further ships from the transplant family.

⭐ **§3's advance warning did its job.** It was filed precisely so this null
could not be dressed up afterwards, and it holds: this result does **not**
establish "the donors were fine", and it does **not** establish "the route is
dead for the reason §8au gave". The primary is a null.

### ⚠️ POST-HOC, NOT PRE-REGISTERED: the mean did move

This prereg never names `BiSyRMSD (mean)` — no secondary was filed — so what
follows is observation outside the protocol and carries none of its authority.

`+0.0120 Å × 200 scored = +2.40 Å` of total degradation. Across the two
swapped compounds that is **~+1.20 Å each** if both sit in the hidden scored
200, or `+2.40 Å` if only one does. For comparison, `rescue` moved the mean
`+0.0307 Å` = `+6.14 Å` over **9** swaps = `+0.68 Å` each.

So the donor-independent transplants degraded poses **in the same direction as
`rescue`'s and at a larger per-compound magnitude**, with donors
(`7HPA_A1BGQ`, `7H1V_A1AJS`) sharing nothing with the suspect `7H1H_NZ1`.
⚠️ `n = 2`, the scored subset is hidden, and this was not pre-registered —
it is *consistent with* the route being donor-independent, not a demonstration
of it. It corroborates the original §8au stop rule that this probe amended.

⭐ One thing it does pin down: since `S` held at 144 while the pose(s) moved
~1.2 Å the wrong way, whichever swapped compound is in the scored 200 **did
not cross the 1.5 Å gate in either direction** — most likely it was already a
failure and became a worse one. The swap moved wrong poses further wrong.

### Cost

One slot, **zero score**. `S`, `PB`, `PLI` and rank are all unchanged; only the
non-scored mean is 0.0120 Å worse.
