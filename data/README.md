# data/

Tables, pre-registrations and indices. **No structure files** (PDB/CIF) are stored here other than the submitted archive
in [`../predictions/`](../predictions/): third-party structures are fetched by the scripts, and the raw candidate pools are
too large to host (see [`../scripts/README.md`](../scripts/README.md)). File names are the authors' own.

Paths inside the tables were rewritten on export: `<WINHOME>/...` marks a file in a pool that is not shipped, and a path
through a `submission_*` directory marks an intermediate archive directory that is not shipped (the final one is
`predictions/openbind_bc1_arb4.zip`).

## The tables that decide what was shipped (`data/cofold_prod/`)

| file | one row per | columns |
|---|---|---|
| `px_dcat.csv`, `of3_400_dcat.csv` | compound x sample, per engine (4,000 rows each) | `name, sample, pdb, n_lig, d_cat, d_cat_min, ranking, has_clash, note`: `d_cat` is ligand centroid to the catalytic serine OG in angstrom, located by the `GTSGSP` motif; `ranking` is the engine's own confidence |
| `px_pb.csv`, `of3_400_pb.csv` | compound x sample | `name, sample, pb18, pb22, id_ok, note`: the PoseBusters 18-check dock verdict, the 22-check verdict (18 plus the four identity checks against a conformer built from the input SMILES), and the identity-check flag |
| `px_selected.csv`, `of3_400_selected.csv` | compound | `name, sample, tier, d_cat, ranking, n_gated, n_onsite, n_samples, pdb, note`: the pose each engine would ship after the pre-registered gate-then-rank rule; `tier` = `gated` (a sample passed both gates), `pb22_casualty` (none did) or `of3_validator_repair` |
| `hybrid_selected.csv` | compound | `name, engine, tier, sample, d_cat, ranking, pdb, note`: the merge: Protenix where admissible, else OpenFold3; `tier` = `px_gated`, `of3_rescue` or `neither` |
| `pb_full400_submission_arb4.csv` | compound | `name, pb18, pb22, note` for the 400 poses of the submitted archive |
| `stereo_repair.csv`, `stereo_pass3/`, `arb373_work/` | rebuilt compound | the stereochemistry rebuilds: source engine pose, method, ligand RMSD to the input pose |
| `crystal_transplant.csv`, `crystal_work/`, `series_recon.csv`, `series_work/` | candidate compound | the crystal-guided corrections and series reconstructions, with the gate result of each |
| `crystal_core_submission_arb4_site0.csv` | compound | `name, template, status, mcs_atoms, mcs_frac, tanimoto, n_mcs_measured, frac_measured, d_core, fit_rmsd, n_pairs, pair_identity, pair_method`: the crystal instrument's reading of every shipped pose (`d_core` = distance between the pose's maximum-common-substructure core and the aligned crystal analogue's) |
| `submission_arb4_manifest.csv` | arbitration swap | which compounds changed in `arb4`, donor engine, and md5 before and after |
| [`leaderboard_history.csv`](leaderboard_history.csv) (in `data/`) | upload | every upload of the entry and what the board read, from the ledger kept during the challenge |

Other tables in the same directory are the intermediate and closed-arm measurements (selection rules replayed on a
held-out benchmark `bench*.csv`, sample variance `multiseed_*.csv`, templates `of3tmpl_*.csv`, pool agreement
`pool_agreement_*.csv`, ...). `PREREG_*.md`, `PREDICTION_*.md` and `PLAN_*.md` are the decision documents, written before
the measurement they govern; the date and intent of each are in its first lines.

## Other directories

| path | contents |
|---|---|
| `test_blinded.csv` | the 400 blinded SMILES of the challenge (`Molecule_Name, SMILES`), Apache-2.0 (see [`../NOTICE.md`](../NOTICE.md)) |
| `library/` | index of the public ZIKV NS2B-NS3 holo structures used as the crystal instrument: `library.csv` (entry, ligand code, deposit date, heavy atoms, site, alignment RMSD, pocket residues, SMILES), `library.json`, and the extension and forecast tables. The structures themselves are not included |
| `template_coverage*.csv`, `templates.json`, `zikv_meta.json`, `pool_ids.txt`, `pool_candidates.json` | which public structure is the best analogue of each blinded compound, and metadata of the public entries |
| `anchor/` | the basic-amine / carboxylate anchor survey (closed arm) |
| `calib/`, `gate0/`, `exposure/`, `nan/`, `nan_driver/`, `selftest*/`, `rerank/`, `transplant/`, `px_constraint/`, `construct_test/` | tables and logs of the instrument checks and closed arms described in `docs/PIPELINE.md` section 10 (structure files omitted) |

What was exported, as counted:

| directory | files | size |
|---|---:|---:|
| `data/anchor/` | 10 | 0.27 MB |
| `data/calib/` | 5 | 0.03 MB |
| `data/cofold_prod/` | 229 | 6.38 MB |
| `data/construct_test/` | 2 | 0.00 MB |
| `data/exposure/` | 5 | 0.08 MB |
| `data/gate0/` | 3 | 0.01 MB |
| `data/library/` | 9 | 0.33 MB |
| `data/nan/` | 3 | 0.01 MB |
| `data/nan_driver/` | 3 | 0.00 MB |
| `data/px_constraint/` | 12 | 0.30 MB |
| `data/rerank/` | 76 | 1.00 MB |
| `data/selftest/` | 5 | 0.00 MB |
| `data/selftest_ns3/` | 5 | 0.00 MB |
| `data/transplant/` | 18 | 0.05 MB |
| `data/` (top-level files, this README excluded) | 10 | 0.30 MB |

