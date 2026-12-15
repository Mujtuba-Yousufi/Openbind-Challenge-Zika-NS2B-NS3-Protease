# predictions/

The submission itself and the account of where each pose came from.

| file | what |
|---|---|
| `openbind_bc1_arb4.zip` | the **exact bytes uploaded** to the leaderboard (entry `arb4`): 400 PDB complexes, `blind_challenge_001.pdb` .. `blind_challenge_400.pdb`, chains A (NS2B, 46 aa), B (NS3, 168 aa), C (ligand, residue name `LIG`). zip md5 `448440b070115f4c917e6b5b9e129895`, 13093557 bytes, content digest `e62ea22c6db2da225ae3fcc1b0043bde` |
| `arb4_member_md5.txt` | md5 of each member, in `md5sum` format; the content digest is the md5 over each sorted member name followed by its raw md5 bytes |
| `arb4_provenance.csv` | for each of the 400 poses, where it came from (columns below) |

Verify without trusting anything here: `python scripts/verify_archive.py predictions/openbind_bc1_arb4.zip` (standard
library only).

## `arb4_provenance.csv`

All fields are **computed** by matching bytes: the final pose against the archives it passed through and against the build
outputs, not copied from notes.

| column | meaning |
|---|---|
| `name` | compound, `blind_challenge_NNN` |
| `origin` | `engine_pose`: an unmodified engine sample; `stereo_rebuild`: the engine's pose with the stereocentre(s) rebuilt in place; `stereo_rebuild_quaternary`: same, for a quaternary centre, anchoring half the molecule; `crystal_gated_transplant`: re-placed onto a public crystal analogue's core, only where the crystal said the shipped pose was wrong; `series_reconstruction`: re-placed from a congeneric compound within the 400 |
| `engine` | `protenix` or `openfold3`: for `engine_pose` the engine that made the pose; for constructed poses the engine that made the pose it was built from |
| `sample` | the engine's sample index of that pose (Protenix samples are numbered 0 to 9, OpenFold3 samples 1 to 10) |
| `stage_introduced` | the stage at which these exact bytes entered the archive: `hybrid` (the merged archive), `stereo` (+15 stereochemistry rebuilds), `186` (+1 anchored rebuild), `corr9` (+9 crystal-guided corrections), `arb3` (+3 arbitration swaps), `arb4` (+5 arbitration swaps) |
| `replaces` | what was in the archive for that compound immediately before (empty for `hybrid`) |
| `method`, `build_rmsd_A` | for constructed poses: the build script's own method label and ligand RMSD to the input pose, as recorded when it was built (meaning varies by method; see the script) |
| `final_md5` | md5 of the pose in the zip |

Counts: 374 unmodified engine poses (327 Protenix, 47 OpenFold3) and 26 constructed poses (17 stereochemistry rebuilds, one of them at a quaternary centre; 7 crystal-gated transplants; 2 series reconstructions); entered at stage hybrid 367, stereo 15, 186 1, corr9 9, arb3 3, arb4 5.

One thing to know when reading the table: for compound `blind_challenge_183`, Protenix failed the organizers'
connectivity validator in all ten samples, so the OpenFold3 pose is used in both single-engine archives; the table says
`openfold3`, sample 3, and the byte match against the Protenix archive is deliberately overridden by that record
(`data/cofold_prod/px_selected.csv`, tier `of3_validator_repair`).
