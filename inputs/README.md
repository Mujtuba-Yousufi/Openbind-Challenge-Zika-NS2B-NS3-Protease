# inputs/

The one input of the pipeline that cannot be regenerated from the challenge files alone.

## `msa/`

Both engines were given the **same precomputed alignments**, one set per protein chain, so that they differ only in the
engine (the comparison in `docs/METHOD_REPORT.md` section 3 depends on it).

| file | chain | what |
|---|---|---|
| `A/colabfold_main.a3m`, `A/colabfold_paired.a3m` | A: NS2B, 46 residues | unpaired and cross-chain-paired alignments |
| `B/colabfold_main.a3m`, `B/colabfold_paired.a3m` | B: NS3, 168 residues | same |

They were computed once from the two protein sequences (no ligand information), with the ColabFold MMseqs2 server, and
converted to a3m. **They are referenced from every query, so inference needs no network and no blinded SMILES leaves the
machine.** The file *names* are meaningful to OpenFold3, which selects alignments by file stem (see
[`../environment/ENGINES.md`](../environment/ENGINES.md)); `MD5SUMS` lists their checksums. Please cite ColabFold if you
reuse them (Mirdita et al., *Nature Methods* 19, 679-682, 2022).

The two chain sequences are literals in [`../scripts/of3_build_inputs.py`](../scripts/of3_build_inputs.py) (`CHAIN_A`,
`CHAIN_B`) and equal the first lines of each `.a3m` (the `>query` entry).

## Where the ligands come from

`../data/test_blinded.csv`, the challenge's own file.
