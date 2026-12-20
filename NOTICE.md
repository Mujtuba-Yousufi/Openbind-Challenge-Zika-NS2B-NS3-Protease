# Notices, licences and third-party material

## Licences of what is in this repository

| material | licence |
|---|---|
| Code: everything under `scripts/` (including `scripts/verify_archive.py`), `environment/of3_runner.yml` | MIT, see [LICENSE](LICENSE) |
| Documents, tables and the predicted structures: `README.md`, `docs/`, `predictions/`, and the result tables and pre-registrations under `data/` (everything except the challenge inputs named below) | [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), see [LICENSE-DATA.md](LICENSE-DATA.md); credit "local-cofold (Muj-Yousufi), OpenBind Blind Challenge 1" and link to this repository |
| `data/test_blinded.csv` | the OpenBind Blind Challenge 1 test set (400 blinded SMILES), published by OpenADMET / OpenBind at `huggingface.co/datasets/openadmet/openbind-blind-challenge-1` under **Apache-2.0** (licence field of the dataset card, read 2026-12-15; the dataset is not gated). Redistributed unchanged, for reproducibility, with attribution |
| `inputs/msa/*` | multiple sequence alignments for the two challenge protein chains (NS2B, NS3), computed with the ColabFold MMseqs2 server from the protein sequences only. Please cite ColabFold (Mirdita et al., *Nature Methods* 19, 679-682, 2022) |

## Used but not redistributed

This repository contains **no third-party model weights, no third-party source code, and no structure files from the
Protein Data Bank**. Where the work used them, they are referenced and must be obtained from their publishers, whose own
licence terms apply (read them before reuse; licence terms of model releases have changed between versions, and one
version of one of the engines used here is under a different licence from the one used).

| component | role | where it comes from |
|---|---|---|
| Protenix 2.0.0 and the weights `protenix_base_20250630_v1.0.0` | one of the two co-folding engines | ByteDance's Protenix project (open release) |
| OpenFold3 0.5.1 and the OpenBind-0 weights `of3-ob-2025-06-30-174k` | the other engine | OpenFold consortium; OpenBind weights from the OpenBind programme |
| RDKit, PoseBusters, gemmi, OpenStructure, smina, NumPy, pandas | analysis, gating, scoring | each under its own open-source licence |
| public ZIKV NS2B-NS3 protease structures | reference instrument for nine poses and for the analysis (the scripts fetch them from the wwPDB; none are included here) | the Protein Data Bank (wwPDB); entries are in the public domain under the wwPDB's terms, but verify the terms of each |

## Disclaimer

Scores on the OpenBind leaderboard are measured by the organizers on hidden reference structures, and nothing in this
repository can reproduce them; see the README for exactly what can and cannot be re-run here.
