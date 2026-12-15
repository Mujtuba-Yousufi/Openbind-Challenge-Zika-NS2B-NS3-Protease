# Pre-registration: OpenBind-0 with paired MSAs, and what this pilot can and cannot show

Written 2026-12-01, **before** running anything. PLAN.md §8g is the context.

## The defect being fixed

`scripts/of3_build_inputs.py` supplies OpenFold3 a **main (unpaired) MSA only**
and sets `use_paired_msas: False`. The cached Boltz MSA CSVs carry a `key`
column that is a **pairing index**: keys `0..124` are the 125 cross-chain paired
rows, `key = -1` marks unpaired rows (143 of 268 for NS2B, 909 of 1034 for NS3).
Verified on disk today. So all 125 paired rows were flattened into the unpaired
pool and the pairing was discarded, for an **obligate heterodimer** where NS2B
wraps around NS3.

OpenFold3 accepts `paired_msa_file_paths` with stem `colabfold_paired`
(`paired_msa_order = ["colabfold_paired"]`, depth cap 8192), and its own test
helper states the requirement: *"every chain gets the same depth, as required."*
Both chains have exactly keys 0..124, so the depths match at 125.

⚠️ **One claim in `CLAUDE.md` does not hold.** It says the duplicate `>seq-1`
headers "collapse" the unpaired rows. They do not: `.a3m` files are read by
`parse_fasta`, which appends positionally on every `>` line and never keys on
the header, so all 268 / 1034 sequences were read. (The `name_to_sequence`
dictionary that *would* collapse them belongs to `parse_stockholm`, which never
sees these files.) Headers are made unique anyway, to retire the question.

## ⛔ What this pilot CANNOT show, declared first

**Neither local benchmark can rank engines.** This is
[[heldout-is-relative-to-a-model]] in its sharpest form:

| set | n | Boltz-2 | of3-ob | why it cannot rank |
|---|---|---|---|---|
| pilot 40 | 40 | 22.5 % argmax | **42.5 % / 67.5 % oracle** | deposited ≥ 2023-06-01, so held out for Boltz-2 (cutoff 2021-09-30) but **inside** of3-ob's 2025-06-30 window |
| clean held-out | 15 | 0/15 argmax, 2/15 oracle | 1/15 | after **both** cutoffs — but both engines floor out, so it measures fragment difficulty (median 11 heavy atoms), not engine quality |

⛔ So of3-ob's 42.5 % is not evidence it is better, and its 1/15 is not evidence
it is worse. **No local number from either set will be quoted as an accuracy
estimate for the blinded 400.**

⭐ The engine question is already answered by a better instrument — the live
board, on the actual 400 with real references and no contamination possible:
`baseline-OpenBind-0` **59.5 %**, `baseline-boltz2` **29.5 %**, ours 22.5 %.

## What this pilot IS for

A **pipeline reproduction check**, in two parts, neither of which is an accuracy
estimate:

1. **Does the fixed pipeline run end-to-end and emit valid structures?**
   `armC` previously exited 0 having written `n_model_pdb=0`. Gate: 5 samples
   per query, every PDB parsing with chains A/B/C and exactly one `LIG`.
2. **One knob: paired MSAs on vs off, on the clean 15.** Comparator is on disk
   at 1/15 argmax, `bench_armCho_samples.csv`. Same queries, same seed, same
   sample count, same construct, same scorer.

### Pre-registered predictions

| # | prediction | result |
|---|---|---|
| P1 | the fixed run emits 5 valid PDBs for all 15 queries (75 total) | ✅ **HIT** 75/75, all chains A/B/C with one LIG |
| P2 | paired-MSA argmax on the clean 15 lands in **1–5 / 15** | ⚠️ **1/15 — in band, so UNINFORMATIVE as declared.** Zero discordance against unpaired, so the effect is exactly 0.0 pp |
| P3 | the paired run's mean lDDT-LP ≥ 0.95 (protein fold unaffected by the MSA fix) | ✅ **HIT** 0.9793 (unpaired 0.9829 — marginally *worse* paired, not better) |

⚠️ **P2 is deliberately a wide band, because n = 15 has no power for anything
narrower.** At n = 15 the detectable jump is roughly 1/15 → 7/15. A result
inside the band is *uninformative about accuracy* and will be reported as such;
only a jump to ≥ 7/15 would be a real signal, and only a drop to 0/15 with
failed structures would be evidence of a regression.
⛔ Declared now: **I will not re-interpret a 2/15 or 3/15 as encouraging.**
See [[sample-size-does-not-buy-resolution]].

## The decision this pilot feeds

The pilot does **not** decide whether to switch engines — the board already
did. It decides only whether *our local build* of of3-ob is sound enough to
generate a 400-compound submission with. If P1 passes, the 400-compound run
proceeds regardless of P2, and **the live board is the measurement**, one slot
of ~32, with the current 22.5 % entry recoverable on the next slot.

⛔ If P1 fails, nothing is submitted and the failure is diagnosed first.
