# local-cofold: open pose prediction for OpenBind Blind Challenge 1 (ZIKV NS2B-NS3 protease)

Everything behind the Hugging Face entry **Muj-Yousufi** (alias *local-cofold*) in the **OpenBind Blind Challenge 1, Structure
Track**: the 400 submitted complexes, the provenance of every pose, the code that produced and checked them, the
pre-registered decision documents, and the method report. Nothing here needs a proprietary dataset, and no model weights are
redistributed.

* **What it is.** Two open co-folding engines (Protenix and OpenFold3 with the OpenBind-0 weights) run locally on one 8 GB
  laptop GPU, merged per compound by a reference-free gate that was fixed in writing before any number was computed, plus a
  small number of constructed poses (stereochemistry repair; corrections guided by public ZIKV protease crystal structures).
* **The final entry (`arb4`).** 146 of the 200 compounds the live leaderboard scores (73.0 %); PoseBusters
  200/200; BiSyRMSD mean 1.6215 Å; rank 16 of 95 when its row was read (2026-12-14 20:20 UTC).
* **The final leaderboard (all 400 compounds, read 2026-12-20).** 296 of 400 (74.0 %); PoseBusters 400/400; BiSyRMSD mean
  1.588 Å; rank 13 of 56 rows, and the most successes among the 20 open-code rows (the next has 295). Details in
  [`docs/FINAL_RESULT.md`](docs/FINAL_RESULT.md).
* **Read the live-half score with its caveats** (spelled out under *Limitations*): it covers a fixed half of the 400
  compounds, and this entry is the best of 19 submissions chosen on that half.

## What is in the repository

| path | what it is |
|---|---|
| [`predictions/openbind_bc1_arb4.zip`](predictions/) | the exact archive that was uploaded (400 PDB complexes; md5 `448440b070115f4c917e6b5b9e129895`) |
| [`predictions/arb4_provenance.csv`](predictions/arb4_provenance.csv) | for each of the 400 poses: which engine and sample (or which construction), and at which stage it entered |
| [`docs/FINAL_RESULT.md`](docs/FINAL_RESULT.md) | the final 400-compound leaderboard row, live half against final board, and context |
| [`docs/METHOD_REPORT.md`](docs/METHOD_REPORT.md) | the method report submitted with the entry (2026-12-04 revision, numbers since superseded; the readable current account is the page linked from `docs/FINAL_RESULT.md`) |
| [`docs/PIPELINE.md`](docs/PIPELINE.md) | the pipeline end to end, in running order, including the later arbitration work |
| [`docs/LEADERBOARD_HISTORY.md`](docs/LEADERBOARD_HISTORY.md) | every submission and its score (19 sends, from 22.5 % to 73.0 %) |
| [`scripts/`](scripts/README.md) | all code: generation drivers, gates, selection, rebuilds, instruments, closed experiments |
| [`data/`](data/README.md) | selection and gate tables per compound and per sample, the pre-registrations, the template-library index |
| [`inputs/`](inputs/README.md) | the MSA files both engines consumed (the one input that cannot be regenerated) |
| [`environment/`](environment/ENGINES.md) | engine versions, checkpoints, invocations, the traps that silently invalidate a run |

## Verify the submitted archive (about 30 seconds, no GPU, standard library only)

```bash
python scripts/verify_archive.py predictions/openbind_bc1_arb4.zip
```

It reads the zip's own bytes and checks: md5 and size against the identity filed at upload; 400 flat members named
`blind_challenge_001.pdb` .. `_400.pdb`; every member a single-model complex with chains A (46 residues), B (168 residues)
and C, exactly one `LIG` residue; per-member md5s against `predictions/arb4_member_md5.txt`; and the **content digest**
`e62ea22c6db2da225ae3fcc1b0043bde` (the identity that survives re-zipping, because the zip itself is not byte-reproducible).

To re-run the one scored gate that needs no reference, install `posebusters` and RDKit (see
`environment/analysis-freeze.txt`) and run `scripts/pb_cofold.py` on an unzipped copy; the recorded result is
`data/cofold_prod/pb_full400_submission_arb4.csv` (pb18 400/400, pb22 400/400). The two reference-based
gates (BiSyRMSD, lDDT-PLI) need the organizers' hidden crystal structures and cannot be re-run by anyone else.

## How the 400 poses were made

| origin of the pose | poses | what it is |
|---|---:|---|
| unmodified Protenix sample | 327 | the engine's own pose, chosen by the gate-then-rank rule |
| unmodified OpenFold3 (OpenBind-0) sample | 47 | the merge's rescues where Protenix had no admissible pose, plus 7 arbitration swaps |
| stereochemistry rebuild | 16 | the engine's pose with the inverted stereocentre rebuilt in place (heavy atoms within 0.1 to 0.5 Å of the engine pose); one of them (373) entered at the arbitration step |
| stereochemistry rebuild, quaternary centre | 1 | compound 186: half the molecule anchored, the rest rebuilt |
| crystal-gated transplant | 7 | re-placed onto a public crystal analogue's core, only where that crystal says the shipped pose is wrong |
| series reconstruction | 2 | re-placed from a congeneric compound within the 400, corroborated by the crystal reading |
| **total** | **400** | **374 unmodified engine poses (93.5 %), 26 constructed** |

The pipeline, in running order (details and every number: [`docs/PIPELINE.md`](docs/PIPELINE.md)):

1. **Inputs.** One receptor construct for all compounds (NS2B 46 aa, NS3 168 aa, from the challenge FASTA), one MSA per
   chain fetched once, the 400 SMILES from the challenge. No ligand information leaves the machine at inference time.
2. **Generation.** OpenFold3 0.5.1 with the OpenBind-0 weights and Protenix 2.0.0, each 10 samples per compound, seed 42,
   templates off: 400 × 10 × 2 = 8,000 candidate poses on an RTX 4060 Laptop GPU.
3. **Gate and select**, per engine and fixed in writing beforehand: the ligand centroid must lie within 11.83 Å of the
   catalytic serine (a proven bound, not a heuristic), then the pose must pass all 22 PoseBusters checks (the 18-check dock
   verdict plus 4 identity checks against a conformer built from the input SMILES); ties broken by the engine's ranking
   score, which is measured to be worth nothing.
4. **Merge.** Take the Protenix pose where it is admissible, else the OpenFold3 pose
   (343 Protenix, 41 OpenFold3 rescues, 16 compounds where neither engine produced an
   admissible pose).
5. **Stereochemistry repair.** An engine commits to a hand for each stereocentre (over the 84 chiral compounds: 44 always
   wrong, 26 always right, 13 mixed), so re-sampling cannot fix it. For the 16 compounds where neither
   engine produced an admissible pose, the engine's pose was rebuilt in place (substituents kept where the engine put
   them, only the hand changed, CIP re-verified after minimisation): 15 of 16 worked at the time, the
   quaternary-centre compound (186) later got an anchored rebuild, and 373 was repaired the same way when the arbitration
   step needed a Protenix pose with the right hand.
6. **Crystal-guided corrections** (the last moves, each pre-registered): nine poses re-placed using public crystal
   structures of congeneric ligands as the reference (seven transplants, two series reconstructions), then a two-engine
   arbitration that routes a compound to the other engine's *existing* pose when a crystal analogue says the shipped
   pose's core is displaced (3 compounds, then 5 more at a looser band). The arbitration itself generates no geometry: it
   selects a pose that already exists (for 373 that pose is the stereochemistry-rebuilt one).

## Reproduction: what can and cannot be re-run from this repository

| you want to | possible here? |
|---|---|
| verify the submitted archive is internally consistent and identical to what was uploaded | **yes**, `scripts/verify_archive.py` |
| see which engine, sample or construction produced each pose | **yes**, `predictions/arb4_provenance.csv`, with the per-sample gate values in `data/cofold_prod/*_dcat.csv` and `*_pb.csv` |
| re-run the selection and construction scripts | **needs the candidate pools**, which are about 12.5 GB and are *not* in the repository; the scripts and the per-compound tables that record their output are |
| regenerate the pools | **yes in principle**: [`environment/ENGINES.md`](environment/ENGINES.md) and `inputs/msa/`; sampling is seed-controlled but bit-for-bit regeneration on other hardware is not promised |
| re-score with the challenge metrics | **only PoseBusters**; BiSyRMSD and lDDT-PLI need hidden references |

Scripts are published **as they were run**: paths that pointed into the authors' machine are replaced by two placeholders,
`<WINHOME>` and `<WSLHOME>`; see [`scripts/README.md`](scripts/README.md).

## What did not work

Each of these was closed by measurement, not opinion; the reasons are in [`docs/PIPELINE.md`](docs/PIPELINE.md) (section 10)
and the pre-registrations in `data/cofold_prod/PREREG_*.md`.

* Engine confidence as a selector (worse than chance), within-pool medoid, a third engine as tie-break, physics rescoring
  (real signal, but it was the clash and site detection the gate already does).
* More samples: 81.5 % of compounds are a single 3.0 Å cluster, so extra samples are not extra candidates.
* Local refinement of a co-folded pose: net −3 hits over 745 real poses, although the usual perturb-and-recover validation
  reports a five-fold better rescue rate.
* Templates for OpenFold3: 9 compounds broke, 0 were fixed (p = 0.0039), through a five-fold collapse in sample variance.
* Pocket conditioning on the production Protenix checkpoint (no constraint weights exist in it) and, later, on the separate
  constraint release (the filed swap rule fired on nothing).
* Transplanting a crystal analogue's pose wholesale: net zero over 18 shipped.

## Limitations (please read)

* **The live-half score was a half-board number.** The live leaderboard scored a fixed ~200 of the 400 compounds; the final
  board scores all 400 (296 of 400, 74.0 %, so 150 of 200 on the other half). Every submission here was judged on the live
  half. The last two increments (+2 compounds, `arb3` to `arb4`) are observations on that half, not estimates of the final
  score, and the final board resolves them no better.
* **This is not a test of generalisation to an unseen target.** Both engines' checkpoints have a structure cut-off of
  2025-06-30; public ZIKV NS2B-NS3 complexes with analogous ligands were released both inside that training window (mostly
  February to April 2025) and after it, and the OpenBind-0 weights were fine-tuned on this target by their authors. Public
  crystal structures of congeneric ligands were also used directly for nine poses and as an analysis instrument. The
  challenge FAQ permits external data and pretrained models (proprietary data must be flagged; none was used).
* **Accuracy cannot be forecast locally.** Every held-out set available to us lies inside the engines' training windows, so
  scores were learned from the leaderboard, not predicted, except where a prediction was filed in advance.
* **54 of the 200 scored compounds miss, and the local instruments cannot see most of those misses**: the crystal
  instrument flags about half of the expected misses over all 400; see `docs/PIPELINE.md` section 9.

## Data, models and licences

* Code in this repository: MIT ([`LICENSE`](LICENSE)). Documents, tables and the predicted structures: CC BY 4.0
  ([`LICENSE-DATA.md`](LICENSE-DATA.md)). See [`NOTICE.md`](NOTICE.md) for what each covers; the challenge's own inputs keep
  their Apache-2.0 licence.
* **No proprietary data.** The entry was submitted with the proprietary-data flag off.
* No third-party weights, structures or databases are redistributed. Engines and checkpoints are obtained from their
  publishers under their own terms; public PDB entries are fetched from the wwPDB by the scripts.

## Authors and assistance

Submitted under the Hugging Face handle `Muj-Yousufi`. The work was done by the repository owner together with Claude
(Anthropic's AI assistant, used through Claude Code) for analysis, code and documentation. The owner decided what to
submit; much of the code and text was written by the assistant. The numbers that matter are in `data/` and `predictions/`,
and most come with the script that computes them.

## Citing

See [`CITATION.cff`](CITATION.cff). If you use the gating bound (`d_cat`), the paired decomposition of a gated leaderboard
score, or the stereochemistry rebuild, the relevant descriptions are in `docs/METHOD_REPORT.md`, sections 3 to 5.
