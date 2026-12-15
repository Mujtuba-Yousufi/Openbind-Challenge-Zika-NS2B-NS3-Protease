# Pre-registration: a ligand-specific confidence selector for OpenBind-0

Written 2026-12-01 **before extracting any confidence field**. Zero GPU: the
poses and their scores are already on disk.

## The mechanism, which picks the primary before the data does

On this target the **protein is always right and the ligand is always what
fails**: lDDT-LP sits at 0.97–0.98 across every arm while conditional BiSyRMSD
is 4 Å. `sample_ranking_score` is a global aggregate (1.043 on a sample whose
constituents are `iptm` 0.902, `ptm` 0.917, `avg_plddt` 90.9) and is therefore
dominated by the part that never varies. That is a sufficient explanation for
of3-ob's 25 pp argmax-to-oracle gap on the pilot 40 (17/40 = 42.5 % against an
oracle 27/40 = 67.5 %).

OpenFold3 also writes per-chain and per-chain-pair confidences, which the
current scorer ignores. With chain C the ligand and chain B NS3 (the chain
carrying the catalytic triad and the pocket):

⭐ **PRIMARY, chosen on mechanism: `chain_pair_iptm[(B, C)]`** — the NS3–ligand
interface confidence. One rule, declared before looking.

## Comparators and ceiling, all fixed in advance

| | pilot 40 |
|---|---|
| current rule, `sample_ranking_score` | **17/40 = 42.5 %** |
| random sample (expectation) | ~27 % |
| **oracle best-of-5** | **27/40 = 67.5 %** |

Headroom is 10 compounds. Test: McNemar on discordant pairs against the current
rule.

## ⚠️ What this cannot show

- **The pilot 40 sits inside of3-ob's 2025-06-30 training window.** This is a
  *within-engine* comparison over *identical* poses — contamination shifts both
  rules equally, so the comparison is fair in a way the cross-engine accuracy
  comparison was not ([[heldout-is-relative-to-a-model]]). But it **cannot**
  establish that a rule tuned here transfers to the blinded 400.
- n = 40 with 10 compounds of headroom. A 2–3 compound move is noise.
- The clean held-out 15 has one success total and so has **no** power to
  arbitrate selection. It will not be used to choose.

## Secondaries, declared now so the multiplicity is on the record

`chain_ptm["C"]`, `chain_pair_iptm[(A,C)]`, `bespoke_iptm[(B,C)]`,
`bespoke_iptm[(A,C)]`, `iptm`, `ptm`, `avg_plddt`, `1 - disorder`, `-gpde`,
and `has_clash == 0` as a filter on top of the current rule. **Ten
secondaries**, so the best of them is expected to beat the comparator by
chance alone.

### Pre-registered predictions

| # | prediction | result |
|---|---|---|
| S1 | the primary `chain_pair_iptm[(B,C)]` beats `sample_ranking_score` on the pilot 40 | ✅ **HIT** 20/40 vs 17/40, +3 (McNemar p = 0.2500) |
| S2 | the primary gains **≥ +5 compounds** (≥ +12.5 pp), i.e. half the headroom | ⛔ **MISS** +3. **Primary NOT adopted, per the declared rule** |
| S3 | no selector reaches the 27/40 oracle | ✅ **HIT** best is `chain_ptm[C]` at 21/40 |

⛔ **Declared decision rule.** The primary is adopted for the blinded 400 only
if S1 and S2 both hold. If a *secondary* wins while the primary does not, it is
**not adopted** on this data — ten comparisons on n = 40 is a lottery, and
[[direction-test-passed-by-trivial-ablation]] is what that looks like when it
goes wrong. It would instead be re-tested on the 110-compound stage2 pool as an
independent set.
⛔ And whatever wins, the ceiling is the oracle: [[oracle-ceiling-bounds-selection]].

---

## ⛔⛔ Result, 2026-12-01: the mechanism is falsified by its own secondaries

Random selection has an **exact expectation of 18.8/40 = 47.0 %** on this pool
(oracle 27/40, anti-oracle floor 12/40). Against that:

- the incumbent `sample_ranking_score` scores **17/40 — below random**;
- all eleven rules land in **17–21/40**, i.e. within about one SD of random;
- `avg_plddt` and `iptm`, which are protein-dominated and carry **no** ligand
  information, gain **+3 each — identical to the ligand-specific primary**.

⛔ That last line refutes the mechanism directly: if ligand-specificity were
doing the work, a protein-global metric could not match it. The pre-registered
decision rule already said "not adopted", and the ablation says why.

⚠️ 17 vs 18.8 is 1.8 compounds, so **"below random" is not significant either**.
The defensible claim is flat: **on this engine, confidence in every form it
emits is indistinguishable from random selection.**

⭐ Only **15 of 40** compounds are mixed (12 always succeed, 13 never), so all
selection headroom lives in those 15 and is worth ~8 compounds. The lever is
the deterministic gates (`d_cat ≤ 11.83 Å`, pb22), not confidence.
