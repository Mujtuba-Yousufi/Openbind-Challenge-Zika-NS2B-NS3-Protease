# scripts/

Everything here was run as part of the work. It is published **as it was run**, not rewritten for reuse: a few scripts
are one-shot experiments, several were superseded (each says so in its first lines), and the order they ran in is in
[`../docs/PIPELINE.md`](../docs/PIPELINE.md).

## Running anything

* **Analysis side** (Python 3.11, Windows or Linux): `pip install -r requirements.txt`, then run from the repository root,
  for example `python scripts/pb_cofold.py`. The exact environment used is in
  [`../environment/analysis-freeze.txt`](../environment/analysis-freeze.txt).
* **GPU side** (generation): the two engines installed as described in [`../environment/ENGINES.md`](../environment/ENGINES.md);
  the shell drivers are in `scripts/wsl/`.
* **Placeholders.** Paths that pointed into the authors' machines were replaced when this repository was exported:

  | placeholder | meaning |
  |---|---|
  | `<WINHOME>` | the directory that holds the large candidate pools the scripts read: `px_prod/` (Protenix, 400 x 10 poses), `boltz_bench/of3_prod/` (OpenFold3, 400 x 10), `boltz_bench/` and `boltz_prod/` (the Boltz-2 work and the held-out benchmark), `px_constraint_bench/`, ... |
  | `$HOME` / `<WSLHOME>` | the home directory inside WSL/Linux, where `of3_work/` (OpenFold3 inputs, MSAs, runner config) and `px_work/` (Protenix inputs and outputs) live |
  | `$WINHOME_WSL` | `<WINHOME>` as seen from inside WSL (your Windows user profile under the `/mnt/c` mount), used by the copy-out scripts |

  Project-relative paths (`data/...`, `scripts/...`) are relative to the repository root.
* **The pools are not here.** The raw candidate pools are about 12.5 GB (Protenix 2.5 GB, OpenFold3 10 GB), so any script
  that reads a pool has to be pointed at a regenerated copy (`ENGINES.md`). What is here is the *record* of what those
  scripts produced: per-sample gate tables and the per-compound selection tables under `data/cofold_prod/`.
* **Notes the docstrings cite are private.** Docstrings refer to the authors' working notes (`PLAN.md`, finding numbers
  such as `F250`, section numbers such as `section 8bh`, and `[[note-name]]` links). Those notes are not published; the
  decisions that matter are written out in [`../docs/PIPELINE.md`](../docs/PIPELINE.md) and in the pre-registrations
  `../data/cofold_prod/PREREG_*.md`. Treat those references as pointers into a notebook you cannot open.
* **Operations scripts are not published.** The sender with its rate-limit and wake-up handling, the row watchers, the
  submission ledger, the per-upload decode tools and the hand-off checkers operate the authors' submission queue and name
  participants of the leaderboard; they decide nothing about a pose. A few comments and docstrings still mention them
  (`send_slot_safe.py`, `CLAUDE.md`), as they do the private notes.
* **Leaderboard.** Only `upload_submission.py` (the organizers' public Space API, one archive at a time, rate limited by
  the Space) and `board_row.py` (reads the public leaderboard table) are included. The scoring itself happens on the
  organizers' side against hidden structures.

## Index

The opening sentence of each script's own docstring (or leading comment, for shell scripts), grouped by what it is for.
194 files.

### Generation: inputs and GPU drivers

| script | what it does (opening of its own docstring) |
|---|---|
| [`of3_build_inputs.py`](of3_build_inputs.py) | Build OpenFold3 / OpenBind-0 inference inputs for the accuracy benchmark. |
| [`px_build_inputs.py`](px_build_inputs.py) | Build Protenix input JSON for the ZIKV NS2B-NS3 construct plus one ligand. |
| [`px_run_seed.sh`](px_run_seed.sh) | Run the 400 blinded queries through Protenix at ONE model seed. |
| [`px_to_pdb.py`](px_to_pdb.py) | Convert Protenix `*_sample_N.cif` output into the project's PDB convention, then apply the `d_cat` gate — Stage 1 gates S1a and S1b of `data/cofold_prod/PREREG_second_engine.md`. |
| [`tmpl_build_400.py`](tmpl_build_400.py) | Build the templates-ON query shards for the blinded 400. |
| [`tmpl_fetch_raw.py`](tmpl_fetch_raw.py) | Fetch the raw RCSB depositions needed as OpenFold3 templates, and GATE them. |
| [`tmpl_run_400.sh`](tmpl_run_400.sh) | Run of3-ob over the blinded 400 with templates ON, matching the production run's knobs exactly: 10 diffusion samples, seed 42, the same 4 shards. |
| [`wsl/check_raw.sh`](wsl/check_raw.sh) | Did the templates actually REACH the model, or were they silently dropped? of3 exits 0 on skipped work, so EXIT=0 and a correct pose count prove nothing about whether the template features … |
| [`wsl/collect_of3.sh`](wsl/collect_of3.sh) | Copy an OpenFold3 run's PDBs out to a Windows-visible path for scoring. |
| [`wsl/drive400.sh`](wsl/drive400.sh) | Generate all 400 blinded compounds with OpenBind-0, in 4 chunks of 100. |
| [`wsl/gamma0_probe.sh`](wsl/gamma0_probe.sh) | Two Protenix arms over the same 62 compounds, differing ONLY in gamma0. |
| [`wsl/px_constraint_drive.sh`](wsl/px_constraint_drive.sh) | B0 -> B2 -> B1 over all 150 bench queries, one process per arm. |
| [`wsl/px_constraint_run.sh`](wsl/px_constraint_run.sh) | Run one arm of the constraint probe through protenix_base_constraint_v0.5.0. |
| [`wsl/px_run_seed.sh`](wsl/px_run_seed.sh) | Run the 400 blinded queries through Protenix at ONE model seed. |
| [`wsl/px_stage2_drive.sh`](wsl/px_stage2_drive.sh) | Stage 2 of the constraint program (PREREG_px_b2_group_swap.md, section 3). |
| [`wsl/run_of3.sh`](wsl/run_of3.sh) | Run OpenBind-0 inference. |
| [`wsl/tmpl_run_400.sh`](wsl/tmpl_run_400.sh) | Run of3-ob over the blinded 400 with templates ON, matching the production run's knobs exactly: 10 diffusion samples, seed 42, the same 4 shards. |

### Gate, select, merge

| script | what it does (opening of its own docstring) |
|---|---|
| [`apply_offsite_swaps.py`](apply_offsite_swaps.py) | Swap the off-site gate-passing poses for in-site ones. |
| [`assemble_cofold_submission.py`](assemble_cofold_submission.py) | Assemble and validate the 400-complex cofold submission. |
| [`chirality_swap.py`](chirality_swap.py) | Recover the chirality failures by swapping to pb22-passing in-site poses. |
| [`gate_rate.py`](gate_rate.py) | Gate pass rate of an of3 pool: per-sample and per-compound admissibility. |
| [`merge_potentials.py`](merge_potentials.py) | Merge rescued potentials poses into the submission. |
| [`merge_potentials_sited.py`](merge_potentials_sited.py) | Site-aware merge of the potentials poses. |
| [`of3_gate_select.py`](of3_gate_select.py) | Gate and select the OpenBind-0 400 x 10 pool. |
| [`offsite_pocket_apply.py`](offsite_pocket_apply.py) | Repair the 10 off-site poses. |
| [`pb_cofold.py`](pb_cofold.py) | PoseBusters on the cofold submission -- the one scored gate that needs no reference. |
| [`pb_pool.py`](pb_pool.py) | PoseBusters every one of the 5 diffusion samples, not just rank 0. |
| [`pb_potentials.py`](pb_potentials.py) | PoseBusters the potentials rerun of the 32 pb18-stuck compounds. |
| [`pb_severity_stuck.py`](pb_severity_stuck.py) | Measure HOW BADLY the pb18-stuck compounds clash, over all their samples. |
| [`px_multiseed_select.py`](px_multiseed_select.py) | Stereo-gated medoid selection over a MULTI-SEED Protenix pool. |
| [`rebuild_submission_pbfilter.py`](rebuild_submission_pbfilter.py) | Rebuild the submission with PoseBusters-filter then confidence-rank. |
| [`site_audit_all400.py`](site_audit_all400.py) | Is each of the 400 submitted poses in the catalytic site? Two instruments. |
| [`stereo_gate.py`](stereo_gate.py) | Run the project's exact pb18/pb22 gate over an arbitrary directory of complexes. |
| [`stereo_gate3.py`](stereo_gate3.py) | Gate the pass-3 candidates: write each into its source complex, then measure. |

### Constructed poses (rebuilds, corrections, arbitration)

| script | what it does (opening of its own docstring) |
|---|---|
| [`build_arbitration.py`](build_arbitration.py) | Build the crystal-gated 2-ENGINE ARBITRATION archive (PLAN.md §8bc, F244). |
| [`build_arbitration_t2.py`](build_arbitration_t2.py) | Build the T2-BAND ARBITRATION archive `submission_arb4` = arb3 + the compounds the arb3 rule never judged (PREREG_px_b2_group_swap.md, section "Group A"). |
| [`build_clash_relief.py`](build_clash_relief.py) | Assemble the clash-relief archive. |
| [`build_corroborated9.py`](build_corroborated9.py) | Assemble and gate the crystal-corroborated 9. |
| [`build_graft_rescue.py`](build_graft_rescue.py) | Assemble the graft-embed-rescue archive on top of `submission_stratumc`. |
| [`build_lower_trigger.py`](build_lower_trigger.py) | Assemble the sec 8at archives. |
| [`build_pool_agreement.py`](build_pool_agreement.py) | Build the POOL-AGREEMENT archives (Group D of PREREG_px_b2_group_swap.md, section 8). |
| [`build_probe_knockout.py`](build_probe_knockout.py) | Build a KNOCKOUT probe archive from a base archive. |
| [`build_stratum_c.py`](build_stratum_c.py) | Assemble the stratum-C archive on top of `submission_corr9`. |
| [`build_template_library.py`](build_template_library.py) | Stage 0b: put all public holo structures in one frame and index them. |
| [`clash_relief.py`](clash_relief.py) | PREREG_clash_relief.md: continuous sub-Angstrom relief of clash-only failures. |
| [`crystal_gate.py`](crystal_gate.py) | Gate the crystal-gated transplants against the pre-registered criteria. |
| [`crystal_pocket_transplant.py`](crystal_pocket_transplant.py) | Transplant the DONOR CRYSTAL's whole pocket, not one sidechain. |
| [`crystal_transplant.py`](crystal_transplant.py) | Transplant onto the crystal, but ONLY where the crystal says we are wrong. |
| [`graft_embed_rescue.py`](graft_embed_rescue.py) | PREREG_graft_embed_rescue.md: rescue the 5 `graft_embed_failed` transplants. |
| [`induced_fit_blame.py`](induced_fit_blame.py) | Which half of the transplant is to blame for each clash: the CRYSTAL-placed core, or the EMBEDDED periphery? |
| [`induced_fit_gate.py`](induced_fit_gate.py) | Stage 2 of PREREG_induced_fit_periphery.md: the pb22 gate. |
| [`induced_fit_premise.py`](induced_fit_premise.py) | Does the DONOR CRYSTAL's own rotamer accommodate the transplanted pose? |
| [`induced_fit_probe.py`](induced_fit_probe.py) | Are the crystal-transplant clash failures SIDECHAIN clashes (relaxable) or BACKBONE clashes (not)? |
| [`induced_fit_rebuild.py`](induced_fit_rebuild.py) | Stage 1 (+ optional Stage 2) of PREREG_induced_fit_periphery.md. |
| [`induced_fit_receptor.py`](induced_fit_receptor.py) | The receptor-side route of PREREG_induced_fit_periphery.md: substitute the DONOR CRYSTAL's own sidechain rotamer and re-gate. |
| [`lower_trigger_gate.py`](lower_trigger_gate.py) | sec 8at: gate the never-gated transplants (group A) and the lower trigger (group B). |
| [`mcs_pairing.py`](mcs_pairing.py) | Pick the geometrically consistent MCS correspondence, not an arbitrary one. |
| [`pool_agreement_scan.py`](pool_agreement_scan.py) | Pool-wide crystal-core agreement: which condemned compounds have a gated sample ANYWHERE in the existing pools that sits where the crystal analogue's core sits? (zero GPU, zero slots … |
| [`series_gate.py`](series_gate.py) | Gate the series reconstructions against the four pre-registered criteria. |
| [`series_graph.py`](series_graph.py) | Build the within-400 MCS graph: which challenge compounds are congeneric. |
| [`series_reconstruct.py`](series_reconstruct.py) | Series-consensus reconstruction: fix a compound's MCS core onto a congeneric partner's pose from inside the 400, and rebuild the rest. |
| [`stereo_rebuild.py`](stereo_rebuild.py) | Construct a stereochemically correct pose for compounds no pool can gate. |
| [`stereo_rebuild2.py`](stereo_rebuild2.py) | Second pass for the three compounds the first rebuild could not place. |
| [`stereo_rebuild3.py`](stereo_rebuild3.py) | Third pass: rebuild a QUATERNARY stereocentre by anchoring part of the molecule. |
| [`stereo_write_pdb.py`](stereo_write_pdb.py) | Write rebuilt ligand coordinates back into their source complex PDB. |
| [`stratum_c_gate.py`](stratum_c_gate.py) | PREREG_stratum_c_rejudged.md: gate the 8 never-gated stratum-C transplants. |
| [`transplant.py`](transplant.py) | Build a real template transplant, blind, and emit a submission PDB. |
| [`trigger_resolution.py`](trigger_resolution.py) | Group B's resolution gate: is the correction bigger than the method's noise? |

### Instruments and checks

| script | what it does (opening of its own docstring) |
|---|---|
| [`calibrate_gates.py`](calibrate_gates.py) | Which of the three gates binds first, and at what pose error? |
| [`compare_potentials_geometry.py`](compare_potentials_geometry.py) | Did the potentials term fix the clash, or evict the ligand? |
| [`compare_proxy_vs_real.py`](compare_proxy_vs_real.py) | Did the MCS-atom proxy tell the truth about the real gates? |
| [`crystal_core_check.py`](crystal_core_check.py) | How far is each shipped pose's MCS core from its aligned crystal template's? |
| [`dcat_bound_slack.py`](dcat_bound_slack.py) | How much slack does the d_cat bound actually need? Measures it, no assertion. |
| [`diagnose_cfp.py`](diagnose_cfp.py) | Why does the contact-profile score fail within a query? |
| [`diagnose_nan.py`](diagnose_nan.py) | When does the official scorer return NaN, and can we avoid it? |
| [`gate0.py`](gate0.py) | Gate 0: prove the local scorer reproduces the challenge's official metrics. |
| [`measure_ns2b_exposure.py`](measure_ns2b_exposure.py) | Size the NS2B / NaN exposure (PLAN.md §7b Finding 2). |
| [`nan_driver_test.py`](nan_driver_test.py) | Is the chain-mapping NaN driven by OUR model's pose or by the HIDDEN reference's? |
| [`ns2b_clash_exposure.py`](ns2b_clash_exposure.py) | PREREG3 M3: how much could the NS3-only PoseBusters gate be inflated? |
| [`ost_score.py`](ost_score.py) | Run the challenge's official OpenStructure scoring. |
| [`ost_score_permissive.py`](ost_score_permissive.py) | OST scoring that records a chain-mapping mismatch instead of discarding it. |
| [`power_paired_gate.py`](power_paired_gate.py) | Exact power for a PAIRED on/off test of a gated binary outcome. |
| [`project_nan_band.py`](project_nan_band.py) | Project the NaN exposure onto the 400 using the measured distance band. |
| [`ref_dcat.py`](ref_dcat.py) | d_cat on the REFERENCE (crystal) ligands -- the geometric prior, not a fit. |
| [`score_submission.py`](score_submission.py) | Score a submission exactly the way the challenge does: all three gates. |
| [`submission_vs_references.py`](submission_vs_references.py) | Do the submitted 400 poses sit where real ZIKV protease ligands actually sit? |
| [`template_coverage.py`](template_coverage.py) | Quantify how much of the 400-compound blind set is covered by public co-crystallised ZIKV NS2B-NS3 ligands. |
| [`template_pose_consistency.py`](template_pose_consistency.py) | Does chemical similarity predict pose? The transplant lives or dies here. |
| [`verify_submission.py`](verify_submission.py) | Read-only verification of the submission directory. |

### Packaging and the organizers' API

| script | what it does (opening of its own docstring) |
|---|---|
| [`board_row.py`](board_row.py) | Read the OpenBind board through its API and print one entrant's row. |
| [`make_submission_pdb.py`](make_submission_pdb.py) | Convert a crystal mmCIF into an OpenBind-submission-format PDB. |
| [`package_submission.py`](package_submission.py) | Package the 400 poses into the upload .zip, and verify the archive itself. |
| [`strip_to_ns3.py`](strip_to_ns3.py) | Drop NS2B from a submission-format complex, leaving NS3 + LIG. |
| [`upload_submission.py`](upload_submission.py) | Upload the packaged submission to the OpenBind Blind Challenge 1 Space. |
| [`verify_archive.py`](verify_archive.py) | Verify the submitted archive from its own bytes (standard library only). |

### Experiments and closed arms (benchmarks, refinement, templates, constraints, probes)

| script | what it does (opening of its own docstring) |
|---|---|
| [`analogue_size_partition.py`](analogue_size_partition.py) | Where the crystal instrument's disagreement sits: by best-analogue group and by size. |
| [`anchor_bench.py`](anchor_bench.py) | Held-out test of the basic-N / acid anchor on bench150 (references exist). |
| [`anchor_check.py`](anchor_check.py) | Does each shipped pose put its basic nitrogen on the conserved acid anchor? |
| [`anchor_survey.py`](anchor_survey.py) | Survey the PUBLIC ZIKV NS2B-NS3 complexes for a conserved basic-amine anchor. |
| [`anchor_test/anchor_build.py`](anchor_test/anchor_build.py) | Analogue anchoring on the BLINDED 400, routed by MCS to a public co-crystal. |
| [`anchor_test/anchor_pb.py`](anchor_test/anchor_pb.py) | PoseBusters on the anchored poses, through the SAME path as the submission. |
| [`anchor_test/mcs_scan.py`](anchor_test/mcs_scan.py) | How many of the blinded 400 have a LARGE common substructure with a public co-crystal ligand? That number decides whether analogue anchoring can be tested on the board at all: too few … |
| [`anchor_vs_analogue.py`](anchor_vs_analogue.py) | Does the shipped pose's amine anchor match the anchor of its best crystal analogue? (PLAN.md F249) |
| [`b2_group_swap.py`](b2_group_swap.py) | Assemble the Protenix-constraint B2 GROUP-SWAP payload (PREREG_px_b2_group_swap.md). |
| [`bench_build_inputs.py`](bench_build_inputs.py) | Build arm A / arm B inputs for the held-out accuracy benchmark. |
| [`bench_chirality_effect.py`](bench_chirality_effect.py) | Does chirality correctness predict BiSyRMSD? Pre-registered readout. |
| [`bench_chirality_pool.py`](bench_chirality_pool.py) | Per-sample chirality over the held-out bench150 Boltz-2 pool. |
| [`bench_oracle.py`](bench_oracle.py) | Score EVERY diffusion sample, not just the confidence argmax. |
| [`bench_pb_pool.py`](bench_pb_pool.py) | PoseBusters + site distance over every sample of the held-out bench pool. |
| [`bench_score.py`](bench_score.py) | Score a benchmark arm against the real crystal poses, and compare two arms. |
| [`bench_select.py`](bench_select.py) | Define the held-out accuracy benchmark: 150 post-cutoff public holo entries. |
| [`bench_select_rules.py`](bench_select_rules.py) | Replay every blind-implementable selection rule against real BiSyRMSD. |
| [`bench_stage2_readout.py`](bench_stage2_readout.py) | Read the Boltz-1 vs Boltz-2 result against the pre-registered bands. |
| [`boltz2_secondary_site.py`](boltz2_secondary_site.py) | Where is Boltz-2's 'persistent secondary site' relative to the library's ligand sites? (PLAN.md F250) |
| [`ccd_coverage.py`](ccd_coverage.py) | Do the 400 blinded compounds have CCD codes Boltz-2 would recognise? |
| [`chirality_pool.py`](chirality_pool.py) | Per-sample tetrahedral chirality over the 5-sample pool. |
| [`chirality_validate.py`](chirality_validate.py) | Is PoseBusters' tetrahedral_chirality verdict right? Check it with RDKit CIP. |
| [`consensus_site.py`](consensus_site.py) | Where is the consensus ligand site, and which poses sit in it? |
| [`cross_engine_consensus.py`](cross_engine_consensus.py) | Arm A: does CROSS-ENGINE consensus beat a random family pick? |
| [`evaluate_rerank.py`](evaluate_rerank.py) | H3/H4: is ensemble consistency a better SELECTOR than the incumbent rule? |
| [`extend_template_library.py`](extend_template_library.py) | Extend the aligned crystal library with entries that were never attempted. |
| [`extract_template_ligands.py`](extract_template_ligands.py) | Turn each aligned template ligand into a chemically correct 3D molecule. |
| [`forecast_transplant.py`](forecast_transplant.py) | Forecast the transplant's success rate on the actual 400, not on the pool. |
| [`gamma0_control_check.py`](gamma0_control_check.py) | Prereg stop rule: does the CONTROL arm reproduce the production pool? |
| [`gamma0_control_diag.py`](gamma0_control_diag.py) | Diagnosis for the FAILED control stop rule of PREREG_gamma0_displacement.md. |
| [`gamma0_displacement.py`](gamma0_displacement.py) | Primary read for PREREG_gamma0_displacement.md: does `gamma0=0` MOVE poses? |
| [`hedge_bound.py`](hedge_bound.py) | UPPER BOUND on a 'hedge between two modes' pose, on held-out references. |
| [`input_form_scan.py`](input_form_scan.py) | Step 2 of the pre-processing arm: is the SMILES we are given the bound form? |
| [`library_csv_sync.py`](library_csv_sync.py) | Keep library.csv and library.json in step with aligned/. |
| [`make_candidate_poses.py`](make_candidate_poses.py) | Generate K candidate poses per query, so a RERANKER can be benchmarked. |
| [`make_selftest_set.py`](make_selftest_set.py) | Build a self-score test set: crystal complexes used as both prediction and reference, with the ligand SMILES taken from the PDB chemical component. |
| [`mcs_mapping_audit.py`](mcs_mapping_audit.py) | Regression test for the MCS-pairing fix, and the record of what it cost. |
| [`medoid_select.py`](medoid_select.py) | Test the within-pool medoid selector against its oracle and random ablation. |
| [`of3_score.py`](of3_score.py) | Score arm C (OpenFold3 / OpenBind-0) and compare it with arm A (Boltz-2). |
| [`of3_selector_test.py`](of3_selector_test.py) | Test ligand-specific confidence selectors against `sample_ranking_score`. |
| [`offsite_nn_probe.py`](offsite_nn_probe.py) | Do any blinded compounds look like the library's NON-active-site binders? |
| [`offsite_pool_full.py`](offsite_pool_full.py) | Every sample of the 10 stuck off-site queries, with d_cat -- pb18 IGNORED. |
| [`offsite_repair_scope.py`](offsite_repair_scope.py) | How many of the off-site pb18 passers could be fixed from the pools? READ-ONLY. |
| [`perturb_ligand.py`](perturb_ligand.py) | Displace the LIG residue in a submission PDB by a known amount. |
| [`pocket_bench_inputs.py`](pocket_bench_inputs.py) | Build the pocket-conditioned bench arm: arm A plus one constraint, nothing else. |
| [`pocket_build_inputs.py`](pocket_build_inputs.py) | Build pocket-conditioned Boltz-2 inputs for the 10 off-site queries. |
| [`poolD_reread_check.py`](poolD_reread_check.py) | Compare the crystal-core re-read of each ASSEMBLED Group D archive with its base's reading. |
| [`pool_oracle_probe.py`](pool_oracle_probe.py) | Arm B: is there a BETTER pose sitting unused in the pool we already have? |
| [`pose_spread.py`](pose_spread.py) | How much do the 10 of3-ob diffusion samples of one compound actually differ? |
| [`priors_group_swaps.py`](priors_group_swaps.py) | Planning priors for the group swaps (PREREG_px_b2_group_swap.md sections 5 and 8), computed by code so the prereg quotes numbers that came from code. |
| [`px_constraint_blinded_inputs.py`](px_constraint_blinded_inputs.py) | Build Protenix v0.5.0-constraint arm-B2 inputs for the BLINDED Stage 2 group test. |
| [`px_constraint_compare.py`](px_constraint_compare.py) | Paired comparison of Protenix constraint-probe arms (bench150, one scorer). |
| [`px_constraint_inputs.py`](px_constraint_inputs.py) | Build Protenix v0.5.0-constraint inputs for the bench150 conditioning probe. |
| [`px_heldout_compare.py`](px_heldout_compare.py) | Four engines on the SAME 15 held-out compounds, one scorer, one denominator. |
| [`px_pool_diversity.py`](px_pool_diversity.py) | Stage 1 of PREREG_multiseed_protenix.md: did adding a seed break the collapse? |
| [`px_seed_is_a_knob.py`](px_seed_is_a_knob.py) | Why Stage 1 stopped: decompose the merged pool's spread into within- and cross-seed parts. |
| [`px_stage2_wiring.py`](px_stage2_wiring.py) | Wiring check for the Stage 2 constraint run (PREREG_px_b2_group_swap.md, section 3). |
| [`px_stage2_wiring_verdict.py`](px_stage2_wiring_verdict.py) | Apply the wiring decision of PREREG_px_b2_group_swap.md section 7.3 LITERALLY. |
| [`px_template_dates.py`](px_template_dates.py) | Build the PDB release-date cache Protenix's template filter needs. |
| [`px_template_probe.py`](px_template_probe.py) | Does Protenix's template path yield ANY template for this target? No. |
| [`px_verify_independent.py`](px_verify_independent.py) | Corroborate the Stage 1 result with an instrument that shares no code with OpenStructure. |
| [`recompute_proxy_exact.py`](recompute_proxy_exact.py) | Recompute the proxy against the template the transplant ACTUALLY chose. |
| [`refconf_method_diff.py`](refconf_method_diff.py) | Does Protenix's reference conformer differ from the one its own docs specify? |
| [`refconf_stereo_probe.py`](refconf_stereo_probe.py) | Step 4: does Protenix's own reference conformer carry the WRONG handedness? |
| [`refine_test/ablate.py`](refine_test/ablate.py) | The ablation: move each probe the SAME DISTANCE smina moved it, but in a random direction. |
| [`refine_test/cofold_prep.py`](refine_test/cofold_prep.py) | Refinement test on CO-FOLDED receptors -- the case that actually applies. |
| [`refine_test/cofold_prep_D.py`](refine_test/cofold_prep_D.py) | Refinement test on CO-FOLDED receptors -- the case that actually applies. |
| [`refine_test/cofold_score.py`](refine_test/cofold_score.py) | Does refinement help a CO-FOLDED pose in its OWN co-folded pocket? |
| [`refine_test/cofold_validate.py`](refine_test/cofold_validate.py) | Instrument check: does my pocket-superposed, symmetry-corrected RMSD reproduce the OpenStructure BiSyRMSD already stored for arm A? |
| [`refine_test/compare_receptors.py`](refine_test/compare_receptors.py) | Same poses, same refinement, same metric. |
| [`refine_test/confound.py`](refine_test/confound.py) | The confound: our production selection is already GATE-FIRST (pb22, then the d_cat site bound). |
| [`refine_test/net.py`](refine_test/net.py) | Two questions the aggregate hid: 1. |
| [`refine_test/prep.py`](refine_test/prep.py) | Perturb-and-recover test bed: real ZIKV holo pockets, real ligands. |
| [`refine_test/replicate.py`](refine_test/replicate.py) | Pre-registered replication: vinardo in the pose's OWN co-folded pocket, the variant available at inference, judged against a random pick from the same pool. |
| [`refine_test/run_cf.sh`](refine_test/run_cf.sh) | (no docstring) |
| [`refine_test/run_cfx.sh`](refine_test/run_cfx.sh) | (no docstring) |
| [`refine_test/run_smina.sh`](refine_test/run_smina.sh) | Local minimisation of every probe against its own crystal receptor. |
| [`refine_test/score.py`](refine_test/score.py) | Did local minimisation move the probe TOWARD the crystal pose? |
| [`refine_test/score_only.sh`](refine_test/score_only.sh) | (no docstring) |
| [`refine_test/score_only_dir.sh`](refine_test/score_only_dir.sh) | (no docstring) |
| [`refine_test/score_pools.sh`](refine_test/score_pools.sh) | (no docstring) |
| [`refine_test/selector.py`](refine_test/selector.py) | Can a physics score pick the right pose out of a pool? |
| [`refine_test/swap_receptor.py`](refine_test/swap_receptor.py) | One variable: the RECEPTOR. |
| [`rematch_protease_only.py`](rematch_protease_only.py) | Re-match the unreadable compounds against PROTEASE-ONLY templates. |
| [`rerank_consistency.py`](rerank_consistency.py) | Score a candidate pose by its agreement with the aligned crystal ensemble. |
| [`sampling_power_calc.py`](sampling_power_calc.py) | What effect size can the crystal instrument actually resolve on a SAMPLING knob? |
| [`site_chem_table.py`](site_chem_table.py) | Is the binding SITE predictable from chemistry class and size in the public library? |
| [`site_distance_table.py`](site_distance_table.py) | Where are the library's ligand sites relative to the catalytic serine? (PLAN.md F250) |
| [`tmpl_divergence_400.py`](tmpl_divergence_400.py) | Per-compound templates-on vs templates-off pose divergence over the 400. |
| [`tmpl_gate_400.sh`](tmpl_gate_400.sh) | Gate the templates-ON pool with the SAME instrument that gated the templates-OFF pool, under its own tag so the of3_400_* files -- the provenance of the scored 60.0 % entry -- are never … |
| [`tmpl_gate_paired.py`](tmpl_gate_paired.py) | Paired test of the templates-on/off GATE outcome over the same 400 compounds. |
| [`tmpl_make_cifs.py`](tmpl_make_cifs.py) | ⛔⛔ SUPERSEDED 2026-12-04 — DO NOT USE. |
| [`tmpl_pairing_test.py`](tmpl_pairing_test.py) | Is sample i of the ON arm PAIRED with sample i of the OFF arm? |
| [`tmpl_test/ca_vs_crystal.py`](tmpl_test/ca_vs_crystal.py) | Is there a receptor defect for a template to fix? |
| [`tmpl_test/pose_delta.py`](tmpl_test/pose_delta.py) | Compare two of3 runs' poses AFTER superposing the receptor. |
| [`tmpl_test/pose_geom.py`](tmpl_test/pose_geom.py) | Pure geometry helpers for comparing of3 model PDBs. |
| [`tmpl_test/probe_cifmeta.py`](tmpl_test/probe_cifmeta.py) | Reproduce the template-parser failure outside the model run. |
| [`tmpl_within_control.py`](tmpl_within_control.py) | The control that makes the templates-on/off delta readable, per chain. |
| [`validate_field_h1.py`](validate_field_h1.py) | H1/H2: does ensemble consistency rank the TRUE crystal pose above decoys? |

