# The two GPU engines: versions, inputs, invocation

Everything that generated a pose ran on one laptop: an **NVIDIA GeForce RTX 4060 Laptop GPU (8 GB; driver 610.74 when this
file was written, 2026-12-15)**, Windows 11 with the two engines inside **WSL2 (Ubuntu)** under micromamba. The analysis
side (RDKit, PoseBusters, gemmi, the scripts in this repository) is a plain Windows Python 3.11.9 environment, pinned in
[analysis-freeze.txt](analysis-freeze.txt).

| | OpenFold3 arm | Protenix arm |
|---|---|---|
| package | `openfold3` **0.5.1** (`pip install openfold3`) | `protenix` **2.0.0** (`pip install protenix`) |
| torch | 2.15.0 | 2.7.1 (+cu126) |
| micromamba env (inside WSL) | `of3` | `px` |
| weights | `of3-ob-2025-06-30-174k.pt` (OpenBind-0, 2,287,872,989 bytes) | `protenix_base_20250630_v1.0.0` |
| structure cut-off of the weights | 2025-06-30 | 2025-06-30 |
| samples per compound | 10 diffusion samples, model seed 42 | 10 samples, seed 42 |
| templates | off | off (Protenix returns zero templates for this target: its anti-leakage duplicate guard) |
| MSA | the four a3m files in [../inputs/msa](../inputs/msa) | the same four files |
| GPU memory | peak 2.7 GB of the 8 GB card (measured) | ran to completion on the same 8 GB card |

The weights are third-party artefacts and are **not** redistributed here. Obtain them from their publishers (the OpenFold3
parameter bucket and the Protenix checkpoint host) and read their licences there; this repository grants no rights to them.

## Inputs

* **Receptor.** One construct for all 400 compounds, verbatim from the challenge FASTA: NS2B 46 aa (chain A) and NS3 168 aa
  (chain B). The two sequences are literals in `scripts/of3_build_inputs.py` (`CHAIN_A`, `CHAIN_B`);
  `scripts/px_build_inputs.py` imports them rather than retyping them.
* **MSA.** `inputs/msa/{A,B}/colabfold_main.a3m` and `colabfold_paired.a3m` (md5 sums in `inputs/msa/MD5SUMS`). They were
  computed once, from the protein sequences only (no ligand information), and referenced by every query, so inference needs
  no network and no blinded SMILES leaves the machine. OpenFold3 picks MSAs by **file stem**, hence the file names.
  `colabfold_paired.a3m` carries the cross-chain paired rows (see the MSA-key note in
  [../docs/METHOD_REPORT.md](../docs/METHOD_REPORT.md), section 2).
* **Ligands.** `data/test_blinded.csv` (columns `Molecule_Name,SMILES`; the challenge's own file, Apache-2.0, see
  [../NOTICE.md](../NOTICE.md)). The scripts read it from that path.
* **Query files** are generated, not stored: `python scripts/of3_build_inputs.py --blinded` and
  `python scripts/px_build_inputs.py --blinded` (both emit absolute paths into the WSL home; set the `<WSLHOME>`
  placeholder, see `scripts/README.md`).

## Invocation (as run)

OpenFold3, four chunks of 100 compounds (a failure then costs one chunk; each chunk took about 95 to 100 minutes on the 4060):

```bash
# scripts/wsl/drive400.sh calls scripts/wsl/run_of3.sh once per chunk:
run_openfold predict \
  --query-json queries_blinded00.json \
  --inference-ckpt-path ckpt/of3-ob-2025-06-30-174k.pt \
  --num-diffusion-samples 10 \
  --runner-yaml runner.yml \
  --output-dir of3_blinded00 \
  --use-msa-server false
```

with [of3_runner.yml](of3_runner.yml) as `runner.yml` (`predict` + `low_mem` presets, PDB output). Protenix, one process per
chunk of 100 (`scripts/wsl/px_run_seed.sh`):

```bash
protenix pred -i px_blinded00.json -o out400 -e 10 -s 42 --model_name protenix_base_20250630_v1.0.0
```

Protenix `*_sample_N.cif` outputs are converted to the project's PDB convention (chains A/B/C, ligand residue `LIG`) by
`scripts/px_to_pdb.py`; OpenFold3 writes PDB directly and `scripts/wsl/collect_of3.sh` copies the runs out of WSL.

## Traps that silently invalidate a run (each cost real time)

1. **Exit code 0 means nothing.** OpenFold3, Protenix and Boltz skip failing queries and still exit 0. Count the output
   directories and sample files (`run_of3.sh` and `px_run_seed.sh` assert 400 / 4000 / the seed).
2. **OpenFold3 selects MSAs by file stem.** A wrong stem exits 0 having written nothing (zero structures in 19 s). The stem
   must be one of its known `aln_order` names; the files here use `colabfold_main` and `colabfold_paired`, separated per
   chain by **directory**.
3. **`--num-model-seeds` draws random seeds** while `experiment_config.json` still records `seeds: [42]`. Omit the flag, and
   assert on the `seed_*` directory name, which is the only honest witness of the seed used.
4. **Pass `--inference-ckpt-path` explicitly.** The OpenFold3 documentation contradicts itself about the default checkpoint
   (the deprecated preview weights); verify `inference_ckpt_path` in the output's `experiment_config.json`.
5. **Protenix's fused LayerNorm has no fallback** and JIT-compiles a CUDA kernel on first import. On WSL2 this needed
   `cuda-nvcc=12.6`, `gxx_linux-64=13`, `CPATH=$PREFIX/targets/x86_64-linux/include`,
   `LIBRARY_PATH=$PREFIX/targets/x86_64-linux/lib` and `TORCH_CUDA_ARCH_LIST=8.9` (Ada). A failed build leaves
   `build.ninja`, `*.o` and a lock file in the package directory and the next attempt reports only a missing `.so`: delete
   them (and `~/.cache/torch_extensions`) before reading any error.
6. **Check the MSA was consumed.** Protenix logs `do not need to update msa result, so return itself` when it accepts
   precomputed paths and prints `use_msa=True`. Without that it searched fresh and you are no longer comparing engines.
7. **Quote SMILES in YAML inputs**: a leading `[` parses as a flow sequence and the query is dropped with zero reported
   failures.

## Reproducibility, stated plainly

Sampling is seed-controlled (seed 42 for both engines), but **bit-for-bit regeneration of the pools on other hardware or
driver versions is not promised**, and the pools themselves (400 compounds x 10 samples x 2 engines, about 12.5 GB) are not
in this repository. What *is* exact and re-checkable here: the selection tables (which sample of which engine became each
pose: `data/cofold_prod/px_selected.csv`, `of3_400_selected.csv`, `hybrid_selected.csv`), every gate value per sample
(`px_dcat.csv`, `of3_400_dcat.csv`, `px_pb.csv`, `of3_400_pb.csv`), the build logs of each later change, and the final 400
poses with their per-pose provenance (`predictions/`).
