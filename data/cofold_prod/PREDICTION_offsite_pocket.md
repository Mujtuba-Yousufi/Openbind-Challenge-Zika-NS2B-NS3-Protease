# Pre-registration — repairing the 10 off-site poses with pocket conditioning

Written **2026-11-29**, after measuring the reference `d_cat` distribution and
the pool inventory, and **before building a single pocket-conditioned input**.

## Why this repair needs no significance test

Every other claim in this project has been an estimate. This one is close to a
proof, and the proof is what licenses acting without a p-value.

`scripts/ref_dcat.py` measured the distance from the **true** ligand centroid
to the catalytic Ser136 OG over all **150** bench references:

| statistic | value |
|---|---|
| min | 3.97 Å |
| median | 5.33 Å |
| p95 | 7.09 Å |
| **max (R_max)** | **9.69 Å** |
| closest ligand *atom* to Ser136 OG, max over 150 | 5.58 Å |

Centroid displacement is bounded by RMSD (Jensen), and the difference of two
distances to a common point is bounded by the displacement, so

```
BiSyRMSD < 1.5 Å   =>   |d_cat_pred − d_cat_ref| < 1.5 Å
```

up to the binding-site superposition error `s` on the Ser OG itself, since the
two distances are measured to two different copies of that atom.

**`s` is measured, not asserted** (`scripts/dcat_bound_slack.py`, added before
any pocket output existed). Superposing each prediction's binding site on its
reference over the chain-B CA atoms within 12 Å of the reference ligand, paired
by motif-anchored offset: binding-site fit RMSD median 0.24 Å / max 0.52 Å over
149 entries, and the Ser OG displacement after it is median **0.27 Å**, p95
0.48 Å, **max 0.64 Å**. The protein is the same closed conformation every time,
which is why it is this small.

So with R_max = 9.69 Å and worst-case `s` = 0.64 Å, **any pose with
d_cat > 11.83 Å cannot reach BiSyRMSD < 1.5 Å**, whatever its confidence or
PoseBusters row. No success rate enters that. The symmetry correction in
BiSyRMSD only permutes identical atoms, which cannot move a centroid, so the
bound holds whichever permutation it picks.

The 10 shipped off-site poses sit at 18.84–23.04 Å — **7.0 to 11.2 Å beyond
even the max-slack cutoff.** The proof has an order of magnitude of margin, so
it does not turn on the choice of `s`, of R_max, or of the 12 Å `d_cat`
convention.

The 10 off-site poses in the shipped submission sit at **18.84–23.04 Å**. All
ten are certain failures. The held-out pool agrees independently — **0/50**
off-site samples succeed, 0/25 among those that pass pb18 — but the pool is
confirmation here, not the argument.

⛔ **This is also why this is not PLAN.md §8a's rejected `d_cat` ranking.** That
rule was fitted to success rates on the same pool (+3.4 pp, p = 0.2266) and
stays rejected. Nothing below uses a success rate to decide anything; the
threshold comes from reference geometry alone.

## Why the pb18 filter produced these 10

16 of 16 in-site samples among these queries fail pb18, and the single failing
check is **`minimum_distance_to_protein`** in every case, while 10 of 10
shipped off-site poses pass pb18 cleanly. A pose 22 Å from the protein has no
contacts, so it cannot clash. **PoseBusters' clash check is satisfied trivially
by being nowhere near the receptor**, so a rule that filters on pb18 before
anything else will prefer an off-site pose to a soft-clashing in-site one. That
is the whole mechanism, and it is a defect in the rule, not in Boltz.

Conditional on being in-site, pb18 is genuinely informative (held-out: 55 % vs
11 % in the 0–5 Å band). The fix is ordering: **site first, then pb18.**

## The intervention

Boltz-2 supports a trained pocket constraint. Contacts:

```yaml
constraints:
  - pocket:
      binder: C
      contacts: [[B, 136]]
      max_distance: 6.0
```

**Constraint design validated against the references before use**, so this is
a true statement about the target rather than a guess: the closest reference
ligand atom to Ser136 OG is at most **5.58 Å** over **150/150** references, so
`max_distance: 6.0` on that one residue is satisfied by every reference. His52
(65/150 beyond 6 Å) and Asp76 (96/150) are **excluded** for exactly that
reason. Ser136 is located by the **GTSGSP motif**, not by residue number
(`residue-number-pairing-blind-to-offset`); the triad was confirmed
geometrically at Ser OG–His NE2 3.12 Å, His ND1–Asp OD2 2.60 Å.

`force` is **not** set: the non-forced constraint is a trained Boltz-2 input and
therefore in-distribution, whereas the steering potential relocated 3 ligands by
26 Å in §7 (`openbind-potentials-clamp-the-gate`). Run config otherwise
identical to production: 5 diffusion samples, cached MSAs, `--no_kernels`, pdb
output, no templates, no potentials.

Scope: **these 10 queries only.** The other 390 are not touched. For them the
baseline is not a proven zero, so the same free-bet argument does not hold and
a blind change could make the submission worse with no instrument to detect it.

## The selection rule, declared now

For each of the 10, gather every candidate pose: the shipped pose, all
template-free samples, all potentials samples, all new pocket samples. Score
each candidate by a **reference-derived weight**

```
w(pose) = |{ references r : |ref_d_cat(r) − d_cat(pose)| < 1.5 Å }| / 150
```

— the fraction of known references whose true centroid distance is close enough
to this pose's for a sub-1.5 Å RMSD to be possible at all. Take the candidate
with the largest `w`, breaking ties on confidence. `w` uses **only reference
geometry**, never a success rate.

* `w = 0` ⇒ the pose is proven dead. All 10 shipped poses have `w = 0`.
* If no candidate has `w > 0`, **keep the shipped pose.** Swapping one proven
  failure for another is noise, and it costs a pb18 pass for nothing.

## Point predictions

| quantity | prediction | band |
|---|---|---|
| of the 10, how many get a pocket pose with `w > 0` | **8** | 5 to 10 |
| median `d_cat` of the accepted pocket poses | **5.5 Å** | 4 to 8 Å |
| pb18 pass rate among accepted pocket poses | **60 %** | 20 to 90 % |
| of the 10, how many end up repaired (any source) | **9** | 6 to 10 |
| expected successes gained, from held-out band rates | **1.0** | 0 to 3 |
| pb18 count of the final submission (now 398/400) | **392** | 388 to 398 |

The expected gain is about **one pose, 0.25 pp of 400** — small, and stated in
advance so it is not oversold afterwards. It is taken because it is bounded
below by zero, which nothing else in this project has been.

## Decision bands

| outcome | decision |
|---|---|
| ≥ 1 query gets a candidate with `w > 0` | swap those queries; keep the rest |
| no query gets `w > 0` | **no action**, and record that the 10 are unrepairable |
| a pocket pose has `w > 0` but a broken receptor | **reject that pose**; see the instrument checks |

⛔ **pb18 losses are accepted up to 10.** PoseBusters is reported and does not
discriminate (interim leaderboard: 98–100 % for every entrant) while BiSyRMSD
ranks and AF3 leads it at 81.2 %. Trading a *certain* BiSyRMSD failure that
passes PB for a *possible* BiSyRMSD success that fails PB on a soft clash is
the right side of that trade. If PB turns out to gate, this is the one decision
in the submission that would have to be reverted, and it is reverted by
re-running `apply_offsite_swaps.py` in reverse.

⛔ No other cut is admissible: not confidence rankings among `w = 0` poses, not
`ligand_iptm`, not extending the pocket run to further queries because the 10
looked good.

## What would make me distrust the instrument

* the triad geometry in a pocket-conditioned model drifting outside
  Ser OG–His NE2 ∈ [2.5, 4.0] Å — the constraint must move the ligand, not
  rebuild the protein
* any pocket pose whose `d_cat` is *below* 3.97 Å, the reference minimum: that
  is the ligand jammed onto the serine, which the constraint could cause and
  which no reference does
* `d_cat` disagreeing with `d_cat_min` in the audit (centroid in, atoms out)
* boltz printing "Number of failed examples: 0" while writing fewer than 10
  prediction directories — **count the output directories**
  (`hand-built-yaml-needs-roundtrip`, `background-launch-false-success`)
